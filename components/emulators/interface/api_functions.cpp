#include "api_functions.hpp"
#include "harness.hpp"

#include <coupler.hpp>
#include <field_types.hpp>

#include <sstream>
#include <string>
#include <vector>

namespace e3sm::emulator {

namespace {
std::vector<std::string> split_string(const std::string& original,
                                      const char delimiter) {
  std::vector<std::string> pieces;
  std::stringstream ss(original);
  std::string item;
  while (std::getline(ss, item, delimiter)) {
    pieces.push_back(item);
  }
  return pieces;
}

ScalarType dtype_from_fortran(int code) {
  switch (code) {
  case 0:
    return ScalarType::Real64;
  case 1:
    return ScalarType::Int32;
  }
}

} // namespace

extern "C" {
void* harness_create() {
  try {
    return new Harness{};
  } catch (...) {
    return nullptr;
  }
}

void harness_destroy(void* handle) { delete static_cast<Harness*>(handle); }

void harness_initialize(void *handle, const char *coupling_plan_path) {
  Harness* harness = static_cast<Harness*>(handle);
  auto coupled_field_entries = read_coupling_fields_from_yaml(coupling_plan_path);
  harness->initialize(coupled_field_entries);
}

bool harness_run_process(void* handle, const char *name, int ymd, int tod) {
  Harness* harness = static_cast<Harness*>(handle);
  if (!harness->run_process(name, ymd, tod)) {
    return false;
  }
  return true;
}

void harness_add_process(void* handle, ProcessDescriptor_Ctype desc) {
  Harness* harness = static_cast<Harness*>(handle);
  ProcessRunOpts run_opts = {
    desc.run_opts.dt,
    desc.run_opts.coupling_interval,
    desc.run_opts.ymd,
    desc.run_opts.tod,
  };
  MPI_Comm comm = MPI_Comm_f2c(desc.grid.mpi_comm);
  std::vector<DimensionDesc> dims(desc.grid.num_dimensions);
  for (size_t d = 0; d < dims.size(); ++d) {
    dims[d] = DimensionDesc{
      std::string(desc.grid.dimensions[d].name),
      size_t(desc.grid.dimensions[d].local_extent),
      size_t(desc.grid.dimensions[d].global_extent),
    };
  }
  GridDesc grid = {
      desc.grid.grid_type,
      desc.grid.use_moab,
      desc.grid.nx,
      desc.grid.ny,
      desc.grid.num_global_columns,
      desc.grid.num_local_columns,
      comm,
      desc.grid.id,
      dims,
      std::vector<int>(desc.grid.col_gids, desc.grid.col_gids + desc.grid.num_local_columns),
  };
  ProcessDescriptor descxx = {
    run_opts,
    grid,
    read_emulator_config(desc.emulator_config_path),
  };
  harness->add_process(descxx);
}

void harness_import_to_external(void *handle) {
  Harness* harness = static_cast<Harness*>(handle);
  harness->import_to_external();
}

void harness_export_from_external(void *handle) {
  Harness* harness = static_cast<Harness*>(handle);
  harness->export_from_external();
}

void harness_register_field(void* handle, const char* name, int extent,
                            int dtype, void* data) {
  Harness* harness = static_cast<Harness*>(handle);
  FieldView view =
      FieldView{make_field_view(dtype_from_fortran(dtype), extent, data)};
  harness->register_field(std::string{name}, view);
}

} // extern "c"
} // namespace e3sm::emulator
