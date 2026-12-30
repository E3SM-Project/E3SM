#ifndef E3SM_EMULATOR_CAPI_TYPES_HPP
#define E3SM_EMULATOR_CAPI_TYPES_HPP

extern "C" {

struct DimensionDesc_Ctype {
  const char *name;
  int local_extent;
  int global_extent;
};

struct GridDesc_Ctype {
  int grid_type;
  bool use_moab;
  int nx;
  int ny;
  int num_global_columns;
  int num_local_columns;
  int mpi_comm;
  int id;

  int num_dimensions;
  DimensionDesc_Ctype *dimensions;
  int* col_gids;
  double* lat;
  double* lon;
  double* area;
};

struct ExternalField_Ctype {
  const char* label;
  void       *data;
  int         scalar_type; // 0 = Real64, 1 = Int32 (see field_types.hpp)
  int         extent;
};

struct ExternalBindings_Ctype {
  int to_size, from_size;
  void *to_external;
  void *from_external;
};

struct ProcessRunOpts_Ctype {
  float dt;
  int coupling_interval;
  int ymd;
  int tod;
};

struct ProcessDescriptor_Ctype {
  ProcessRunOpts_Ctype run_opts;
  GridDesc_Ctype grid;
  const char *emulator_config_path;
};

void* harness_create();
void  harness_destroy(void* handle);
void  harness_initialize(void *handle, const char *coupling_plan_path);
void  harness_add_bindings(void *handle, ExternalBindings_Ctype bindings);
bool  harness_run_process(void* handle, const char *name, int ymd, int tod);
void  harness_add_process(void* handle, ProcessDescriptor_Ctype desc);
void  harness_import_to_external(void *handle);
void  harness_export_from_external(void *handle);
void  harness_register_field(void* handle, const char* name, int extent,
                             int dtype, void* data);
// NOTE: no hook support at the Fortran level!

}
#endif
