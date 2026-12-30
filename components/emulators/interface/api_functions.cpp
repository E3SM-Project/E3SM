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
  // FIXME: need a precondition here that code is 0 or 1
  switch (code) {
  case 0:
    return ScalarType::Real64;
  case 1:
    return ScalarType::Int32;
  }
}

void extract_external_fields(ExternalField_Ctype* c_external_fields, int num_fields,
                             std::vector<ExternalField> &external_fields) {
  for (int f = 0; f < num_fields; ++f) {
    ScalarType dtype = dtype_from_fortran(c_external_fields[f].scalar_type);
    external_fields.push_back(ExternalField{
      .name = c_external_fields[f].label,
      .data = FieldView(make_field_view(dtype, c_external_fields[f].extent,
                        c_external_fields[f].data)),
    });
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

void harness_add_bindings(void *handle, ExternalBindings_Ctype bindings) {
  Harness* harness = static_cast<Harness*>(handle);
  ExternalField_Ctype *to_external = static_cast<ExternalField_Ctype*>(bindings.to_external);
  ExternalField_Ctype *from_external = static_cast<ExternalField_Ctype*>(bindings.from_external);
  ExternalBindings ext_bindings = {};
  extract_external_fields(to_external, bindings.to_size, ext_bindings.to_external);
  extract_external_fields(from_external, bindings.from_size, ext_bindings.from_external);
  harness->add_bindings(ext_bindings);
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

void harness_import_fields_to_external_process(void *handle) {
  Harness* harness = static_cast<Harness*>(handle);
  harness->import_fields_from_external_process();
}

void harness_export_fields_to_external_process(void *handle) {
  Harness* harness = static_cast<Harness*>(handle);
  harness->export_fields_to_external_process();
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
