/**
 * @file emulator_offline_driver.cpp
 * @brief Runs one emulator through the Harness with CPL7-style external
 *        buffers, outside E3SM.
 *
 * Every input of the emulator is bound to a buffer read from
 * `DATA_DIR/in_<name>.bin` (float64, one value per column) and held for the
 * whole run; every output is written to `DATA_DIR/out_<name>.bin` after the
 * last step. Each base step gives the process the model time at its start,
 * advancing from START by DT seconds in the noleap calendar, the way the CPL7
 * cap does with the driver's clock.
 *
 * Usage: emulator_offline_driver CONFIG PLAN DATA_DIR NSTEPS START_YMD
 *                                START_TOD DT
 */

#include <emulator_config.hpp>
#include <grid_types.hpp>
#include <harness.hpp>

#include <mpi.h>

#include <array>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using namespace e3sm::emulator;

namespace {

std::vector<double> read_raw(const std::filesystem::path& path) {
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  if (!in) {
    throw std::runtime_error("cannot read " + path.string());
  }
  const auto bytes = static_cast<std::size_t>(in.tellg());
  std::vector<double> values(bytes / sizeof(double));
  in.seekg(0);
  in.read(reinterpret_cast<char*>(values.data()),
          static_cast<std::streamsize>(values.size() * sizeof(double)));
  return values;
}

void write_raw(const std::filesystem::path& path, std::span<const double> v) {
  std::ofstream out(path, std::ios::binary);
  out.write(reinterpret_cast<const char*>(v.data()),
            static_cast<std::streamsize>(v.size() * sizeof(double)));
}

/// Advances (ymd, tod) by dt seconds in the noleap calendar.
void advance_noleap(int& ymd, int& tod, int dt) {
  static constexpr std::array<int, 12> days{31, 28, 31, 30, 31, 30,
                                            31, 31, 30, 31, 30, 31};
  int y = ymd / 10000, m = (ymd / 100) % 100, d = ymd % 100;
  tod += dt;
  while (tod >= 86400) {
    tod -= 86400;
    if (++d > days[m - 1]) {
      d = 1;
      if (++m > 12) {
        m = 1;
        ++y;
      }
    }
  }
  ymd = y * 10000 + m * 100 + d;
}

} // namespace

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  int status = 0;
  try {
    if (argc != 8) {
      throw std::runtime_error(
          "usage: emulator_offline_driver CONFIG PLAN DATA_DIR NSTEPS "
          "START_YMD START_TOD DT");
    }
    const std::filesystem::path config_path = argv[1], plan = argv[2],
                                dir = argv[3];
    const int nsteps = std::atoi(argv[4]);
    int ymd = std::atoi(argv[5]), tod = std::atoi(argv[6]);
    const int dt = std::atoi(argv[7]);

    EmulatorConfig config = read_emulator_config(config_path);

    // Buffers: inputs from files, outputs zeroed, all one value per column
    std::vector<std::vector<double>> in_data, out_data;
    std::size_t ncol = 0;
    for (const auto& field : config.inputs) {
      in_data.push_back(read_raw(dir / ("in_" + field.name + ".bin")));
      if (ncol == 0) {
        ncol = in_data.back().size();
      } else if (in_data.back().size() != ncol) {
        throw std::runtime_error("in_" + field.name + ".bin has " +
                                 std::to_string(in_data.back().size()) +
                                 " values, expected " + std::to_string(ncol));
      }
    }
    for (std::size_t i = 0; i < config.outputs.size(); ++i) {
      out_data.emplace_back(ncol, 0.0);
    }

    ExternalBindings bindings;
    for (std::size_t i = 0; i < config.inputs.size(); ++i) {
      bindings.from_external.push_back({config.inputs[i].name, in_data[i]});
    }
    for (std::size_t i = 0; i < config.outputs.size(); ++i) {
      bindings.to_external.push_back({config.outputs[i].name, out_data[i]});
    }

    GridDesc grid{.grid_type = 0,
                  .nx = static_cast<int>(ncol),
                  .ny = 1,
                  .num_global_columns = static_cast<int>(ncol),
                  .num_local_columns = static_cast<int>(ncol),
                  .comm = MPI_COMM_WORLD,
                  .id = 1,
                  .dimensions = {{.name = "column",
                                  .local_extent = ncol,
                                  .global_extent = ncol}}};
    for (std::size_t i = 0; i < ncol; ++i) {
      grid.col_gids.push_back(static_cast<int>(i) + 1);
    }

    const std::string name = config.name;
    Harness harness;
    harness.add_bindings(std::move(bindings));
    harness.add_process(
        ProcessDescriptor{.run_opts = ProcessRunOpts{.dt = static_cast<float>(dt),
                                                     .coupling_interval = 1},
                          .grid = grid,
                          .emulator_config = std::move(config)});
    auto coupled_fields = read_coupling_fields_from_yaml(plan);
    harness.initialize(coupled_fields);

    for (int step = 0; step < nsteps; ++step) {
      harness.import_fields_from_external_process();
      harness.run_process(name, ymd, tod);
      harness.export_fields_to_external_process();
      advance_noleap(ymd, tod, dt);
    }

    const EmulatorConfig written = read_emulator_config(config_path);
    for (std::size_t i = 0; i < written.outputs.size(); ++i) {
      write_raw(dir / ("out_" + written.outputs[i].name + ".bin"), out_data[i]);
    }
    std::cout << "emulator_offline_driver: " << nsteps << " steps of '" << name
              << "' on " << ncol << " columns; outputs in " << dir << '\n';
  } catch (const std::exception& e) {
    std::cerr << "emulator_offline_driver: " << e.what() << '\n';
    status = 1;
  }
  MPI_Finalize();
  return status;
}
