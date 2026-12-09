#ifndef E3SM_EMULATOR_CAPI_TYPES_HPP
#define E3SM_EMULATOR_CAPI_TYPES_HPP

extern "C" {

// Allows the creation of a harness given data from a CPL7 Fortran "shim".
struct CPL7HarnessDescriptor {
  int    f_comm; // Fortran MPI communicator -- recover C comm with MPI_Comm_f2c
  char*  config_path;
  char*  plan_path;
  char*  x2c_fields;
  char*  c2x_fields;
  double coupling_dt;
};

struct GridDesc_Ctype {
  int grid_type;
  int nx;
  int ny;
  int mpi_comm;
  int* col_gids;
  double* lat;
  double* lon;
  double* area;
};

struct ExternalField_Ctype {
  const char* label;
  int extent;
};

struct HarnessResult {
  bool  ok;
  char *error_message;
};

void*         harness_create_from_cpl7(CPL7HarnessDescriptor descriptor);
void          harness_destroy(void* handle);
HarnessResult harness_run_process(void* handle, const char *name, int ymd, int tod);
void          harness_register_field(void* handle, const char* name, int extent,
                                     int dtype, void* data);

}
#endif
