#include "field_types.hpp"
#define CATCH_CONFIG_MAIN
#include <catch2/catch.hpp>

#include <coupler.hpp>
#include <coupler_driver.hpp>
#include <emulator.hpp>
#include <emulator_config.hpp>
#include <harness.hpp>
#include <hook.hpp>
#include <process.hpp>

#include <algorithm>
#include <array>
#include <filesystem>
#include <numeric>
#include <sstream>
#include <string_view>

enum class Layout {
  Strided,
  Contiguous,
};
using namespace e3sm::emulator;

static constexpr double sentinel = -999;
static constexpr std::size_t ncols = 2;
static constexpr std::size_t nlevels = 3;
static constexpr std::size_t nfields = 3;
static constexpr int nsteps = 3;

constexpr auto col_ids = [] {
  std::array<std::int32_t, ncols> ids{};
  std::iota(ids.begin(), ids.end(), 0);
  return ids;
}();

inline GridDesc make_test_grid() {
  return GridDesc{
      .grid_type = 0,
      .nx = 4,
      .ny = 1,
      .dimensions =
          {
              {
                  .name = "column",
                  .local_extent = ncols,
                  .global_extent = ncols,
              },
              {
                  .name = "soil_levels",
                  .local_extent = nlevels,
                  .global_extent = nlevels,
              },
          },
      .col_gids = {col_ids.begin(), col_ids.end()},
      .lat = {10.0, 20.0},
      .lon = {-100.0, -99.0},
      .area = {1.0, 1.0},
  };
}

struct FieldIndex {
  std::size_t offset;
  std::size_t extent;
};
using FieldDim = std::vector<std::size_t>;
struct FakeExt {
  FakeExt(Layout layout, FieldDim x2l_dims, FieldDim l2x_dims)
      : layout(layout) {
    std::size_t offset = 0;

    indices.reserve(nfields);
    for (std::size_t d : x2l_dims) {
      indices.push_back({offset, d});
      offset += d;
    }
    x2l.resize(offset);

    offset = 0;
    for (std::size_t d : l2x_dims) {
      indices.push_back({offset, d});
      offset += d;
    }
    l2x.resize(offset);
  };

  void set_forcing(std::span<const double> temperature,
                   std::span<const double> moisture);

  void run(std::string_view);

  std::span<double> surface_flux();
  std::span<double> temperature();
  std::span<double> moisture();

  Hook make_hook(ProcessDescriptor);
  Layout layout;
  std::vector<double> x2l;
  std::vector<double> l2x;
  std::vector<FieldIndex> indices;
  Harness harness;

  FieldIndex temperature_index() const { return indices[0]; }
  FieldIndex moisture_index() const { return indices[1]; }
  FieldIndex flux_index() const { return indices[2]; }
};
void FakeExt::run(std::string_view name) { harness.run_process(name); }

void FakeExt::set_forcing(std::span<const double> temperatures,
                          std::span<const double> moistures) {
  auto temperature_view = temperature();
  auto moisture_view = moisture();

  if (temperatures.size() != temperature_view.size() ||
      moistures.size() != moisture_view.size()) {
    throw std::invalid_argument("Incorrect forcing sizes");
  }
  std::ranges::copy(temperatures, temperature_view.begin());
  std::ranges::copy(moistures, moisture_view.begin());
}

std::span<double> FakeExt::temperature() {
  return std::span<double>{x2l.data() + indices[0].offset, indices[0].extent};
}
std::span<double> FakeExt::moisture() {
  return std::span<double>{x2l.data() + indices[1].offset, indices[1].extent};
}
std::span<double> FakeExt::surface_flux() {
  return std::span<double>{l2x.data() + indices[2].offset, indices[2].extent};
}

Hook FakeExt::make_hook(ProcessDescriptor desc) {

  Hook hook{
      .name = desc.emulator_config.name,
      .process_desc = std::move(desc),
      .fields = {},
  };

  // Roles are relative to the emulator.
  hook.add_field({"temperature", FieldRole::Import}, temperature());
  hook.add_field({"soil_moisture", FieldRole::Import}, moisture());
  hook.add_field({"surface_flux", FieldRole::Export}, surface_flux());
  return hook;
}

TEST_CASE("Harness reports misuse clearly", "[harness]") {
  using Catch::Contains;
  Harness harness;

  REQUIRE_THROWS_WITH(harness.run_process("lnd-emulator"),
                      Contains("'lnd-emulator'") &&
                          Contains("before initialize()"));

  std::ostringstream out;
  REQUIRE_THROWS_WITH(harness.print_bindings(out), Contains("add_bindings()"));

  // harness.add_bindings(ExternalBindings{});
  // REQUIRE_THROWS_WITH(harness.add_bindings(ExternalBindings{}),
  //                     Contains("already set"));
}

TEST_CASE("Harness carries a prognostic field through shared storage",
          "[harness]") {
  using Catch::Contains;
  auto config =
      read_emulator_config(TEST_DATA_DIR "/prognostic_emulator_config.yaml");
  std::vector<double> state{10.0, 20.0};

  Harness harness;
  harness.add_bindings(ExternalBindings{
      .to_external = {{"state", state}},
      .from_external = {{"state", state}},
  });
  harness.add_process(ProcessDescriptor{
      .run_opts = ProcessRunOpts{.dt = 1., .coupling_interval = 1},
      .grid = make_test_grid(),
      .emulator_config = config,
  });
  auto coupled_fields = read_coupling_fields_from_yaml(
      TEST_DATA_DIR "/test_prognostic_plan.yaml");
  harness.initialize(coupled_fields);

  auto& emulator = harness.get_process<Emulator>(std::string_view(config.name));

  const auto step = [&] {
    harness.import_fields_from_external_process();
    harness.run_process(config.name);
    harness.export_fields_to_external_process();
  };
  const auto values = [](ConstFieldView view) {
    std::span<const double> vals = view.as<double>();
    return std::vector<double>(vals.begin(), vals.end());
  };
  using Doubles = std::vector<double>;

  // The stub backend leaves outputs unchanged,
  // so set what the model would write
  FieldView output_state = emulator.get_field("state", ModelFieldRole::Output);
  std::ranges::copy(Doubles{11.0, 21.0}, output_state.as<double>().begin());

  step();

  REQUIRE(values(emulator.get_field<double>("state", ModelFieldRole::Input)) ==
          Doubles{10.0, 20.0});

  REQUIRE(values(emulator.get_field<double>("state", ModelFieldRole::Output)) ==
          Doubles{11.0, 21.0});

  REQUIRE(state == Doubles{11.0, 21.0});

  // The next step reads back the previous output
  std::ranges::copy(Doubles{12.0, 22.0}, output_state.as<double>().begin());
  step();
  REQUIRE(values(emulator.get_field<double>("state", ModelFieldRole::Input)) ==
          Doubles{11.0, 21.0});
  REQUIRE(state == Doubles{12.0, 22.0});
}

TEST_CASE("Harness runs a process every coupling_interval calls", "[harness]") {
  using Catch::Contains;
  using Doubles = std::vector<double>;
  auto config =
      read_emulator_config(TEST_DATA_DIR "/prognostic_emulator_config.yaml");
  Doubles state{10.0, 20.0};
  const auto bindings = [&state] {
    return ExternalBindings{
        .to_external = {{"state", state}},
        .from_external = {{"state", state}},
    };
  };
  const auto descriptor = [&config](float dt, int interval) {
    return ProcessDescriptor{
        .run_opts = ProcessRunOpts{.dt = dt, .coupling_interval = interval},
        .grid = make_test_grid(),
        .emulator_config = config,
    };
  };
  const auto plan = TEST_DATA_DIR "/test_prognostic_plan.yaml";
  auto coupled_fields = read_coupling_fields_from_yaml(plan);

  SECTION("runs on every third call") {
    Harness harness;
    harness.add_bindings(bindings());
    harness.add_process(descriptor(3.f, 3));
    harness.initialize(coupled_fields);
    auto& emulator =
        harness.get_process<Emulator>(std::string_view(config.name));

    const auto input = [&emulator] {
      const auto span =
          emulator.get_field<double>("state", ModelFieldRole::Input);
      return Doubles(span.begin(), span.end());
    };

    harness.import_fields_from_external_process();
    REQUIRE_FALSE(harness.run_process(config.name));
    REQUIRE_FALSE(harness.run_process(config.name));
    REQUIRE(input() == Doubles{0.0, 0.0}); // hasn't imported yet
    REQUIRE(harness.run_process(config.name));
    REQUIRE(input() == Doubles{10.0, 20.0});
    REQUIRE_FALSE(harness.run_process(config.name));
  }

  SECTION("rejects an interval below 1") {
    Harness harness;
    harness.add_bindings(bindings());
    harness.add_process(descriptor(1.f, 0));
    REQUIRE_THROWS_WITH(harness.initialize(coupled_fields),
                        Contains("coupling_interval") &&
                            Contains("at least 1"));
  }

  SECTION("rejects processes with different base steps") {
    Harness harness;
    harness.add_bindings(bindings());
    harness.add_process(descriptor(6.f, 1));
    config.name = "other-emulator";
    harness.add_process(descriptor(120.f, 10));
    REQUIRE_THROWS_WITH(harness.initialize(coupled_fields),
                        Contains("dt / coupling_interval") &&
                            Contains("other-emulator"));
  }
}

TEST_CASE("Harness prints its external bindings on request", "[harness]") {
  using Catch::Contains;
  std::vector<double> to_external{1.5, 2.5};
  std::vector<double> from_external{3.5};

  Harness harness;
  harness.add_bindings(ExternalBindings{
      .to_external = {{"surface_flux", to_external}},
      .from_external = {{"temperature", from_external}},
  });

  std::ostringstream out;
  harness.print_bindings(out);

  REQUIRE_THAT(out.str(), Contains("to_external") && Contains("surface_flux") &&
                              Contains("1.5") && Contains("2.5") &&
                              Contains("from_external") &&
                              Contains("temperature") && Contains("3.5"));
}

TEST_CASE("Harness preserves results across external buffer layouts",
          "[harness][libtorch]") {

  auto land_config =
      read_emulator_config(TEST_DATA_DIR "/land_emulator_config.yaml");
  auto plan = TEST_DATA_DIR "/test_harness_plan.yaml";
  auto coupled_fields = read_coupling_fields_from_yaml(plan);

  auto p_name = land_config.name;
  FieldDim x2l_dims{ncols, ncols * nlevels};
  FieldDim l2x_dims{ncols};
  FakeExt direct{Layout::Contiguous, x2l_dims, l2x_dims};

  REQUIRE(direct.x2l.size() == ncols * (1 + nlevels));
  REQUIRE(direct.l2x.size() == ncols);

  std::vector<double> temperature;
  std::vector<double> moisture;
  temperature.resize(ncols);
  moisture.resize(ncols * nlevels);
  for (std::size_t i = 0; i < ncols; ++i) {
    temperature[i] = 280.0 + i;
    for (std::size_t l = 0; l < nlevels; ++l) {
      moisture[i * nlevels + l] = 0.10 * (i + 1) + l;
    }
  }

  direct.harness.add_hook(direct.make_hook(ProcessDescriptor{
      .run_opts = ProcessRunOpts{.dt = 1., .coupling_interval = 1},
      .grid = make_test_grid(),
      .emulator_config = land_config,
  }));
  direct.harness.initialize(coupled_fields);

  Emulator& land_emu =
      direct.harness.get_process<Emulator>(std::string_view(p_name));

  std::span<std::int32_t> active_cols =
      land_emu.get_field<std::int32_t>("filter_columns", ModelFieldRole::Input);

  std::ranges::copy(col_ids, active_cols.begin());

  std::vector<double> eflux;
  eflux.resize(ncols);

  for (int step = 0; step < nsteps; ++step) {
    CAPTURE(step);

    direct.set_forcing(temperature, moisture);
    direct.harness.import_fields_from_external_process();
    direct.run(p_name);
    direct.harness.export_fields_to_external_process();

    const auto direct_flux = direct.surface_flux();

    REQUIRE(direct_flux.size() == ncols);

    auto land_flux =
        land_emu.get_field<double>("surface_flux", ModelFieldRole::Output);

    // NOTE: This should relfect what the libtorch model actually calculates!!
    //      return 2.0 * temperature + 100.0 * soil_moisture.mean(dim=1)
    for (std::size_t column = 0; column < ncols; ++column) {
      double mean = 0.0;
      for (std::size_t level = 0; level < nlevels; ++level) {
        mean += moisture[column * nlevels + level];
      }
      mean /= static_cast<double>(nlevels);

      eflux[column] = 2.0 * temperature[column] + 100.0 * mean;
      REQUIRE(eflux[column] == land_flux[column]);
      REQUIRE(direct_flux[column] == eflux[column]);
    }
    // feeback for next step
    for (std::size_t column = 0; column < ncols; ++column) {
      temperature[column] += 0.001 * direct_flux[column];
    }
  }
}
