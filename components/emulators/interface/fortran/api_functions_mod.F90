! This API allows an external process implemented in Fortran to create a harness to attach
! to a CouplerDriver. See api_functions.hpp for the C interface.
module api_functions_mod
   use iso_c_binding, only: c_bool, c_char, c_double, c_float, c_int, c_loc, c_null_char, c_ptr
   implicit none
   public

   type, bind(C) :: dimension_desc_c
      type(c_ptr)    :: name
      integer(c_int) :: local_extent
      integer(c_int) :: global_extent
   end type

   type, bind(C) :: grid_desc_c 
      integer(c_int)  :: grid_type
      logical(c_bool) :: use_moab
      integer(c_int)  :: nx
      integer(c_int)  :: ny
      integer(c_int)  :: num_global_columns
      integer(c_int)  :: num_local_columns
      integer(c_int)  :: mpi_comm
      integer(c_int)  :: id

      integer(c_int)  :: num_dimensions
      type(c_ptr)     :: dimensions
      type(c_ptr)     :: col_gids
      type(c_ptr)     :: lat
      type(c_ptr)     :: lon
      type(c_ptr)     :: area
   end type

   type, bind(C) :: process_run_opts_c
      real(c_float)  :: dt
      integer(c_int) :: coupling_interval
      integer(c_int) :: ymd
      integer(c_int) :: tod
   end type

   type, bind(C) :: process_descriptor_c
      type(process_run_opts_c) :: run_opts
      type(grid_desc_c)        :: grid
      type(c_ptr)              :: emulator_config_path
   end type

   type, bind(C) :: external_field_c
      type(c_ptr)    :: label
      type(c_ptr)    :: data
      integer(c_int) :: scalar_type ! 0 = Real64, 1 = Int32 (see field_types.hpp)
      integer(c_int) :: extent
   end type

   type, bind(C) :: external_bindings_c
      integer(c_int) :: to_size, from_size
      type(c_ptr)    :: to_external
      type(c_ptr)    :: from_external
   end type

   interface
      function c_harness_create() result(handle) bind(C, name="harness_create")
         import      :: c_ptr
         type(c_ptr) :: handle
      end function

      subroutine c_harness_destroy(handle) bind(C, name="harness_destroy")
         import :: c_ptr
         type(c_ptr), value :: handle
      end subroutine

      subroutine c_harness_initialize(handle, config_coupling_path) bind(C, name="harness_initialize")
         import :: c_char, c_ptr
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: config_coupling_path(*)
      end subroutine

      subroutine c_harness_add_bindings(handle, bindings) bind(C, name="harness_add_bindings")
         import :: c_ptr, external_bindings_c
         type(c_ptr), value :: handle
         type(external_bindings_c), value :: bindings
      end subroutine

      subroutine c_harness_add_process(handle, desc) bind(C, name="harness_add_process")
         import :: c_ptr, process_descriptor_c
         type(c_ptr), value :: handle
         type(process_descriptor_c), value :: desc
      end subroutine

      subroutine c_harness_import_to_external(handle) bind(C, name="harness_import_to_external")
         import :: c_ptr
         type(c_ptr), value :: handle
      end subroutine

      subroutine c_harness_export_from_external(handle) bind(C, name="harness_export_from_external")
         import :: c_ptr
         type(c_ptr), value :: handle
      end subroutine

      subroutine c_harness_register_field(handle, name, extent, dtype, ptr) &
         bind(C, name="harness_register_field")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: handle, ptr
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), value :: extent, dtype
      end subroutine

      subroutine c_harness_run_process(handle, name, ymd, tod) bind(C, name="harness_run_process")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), value :: ymd, tod
      end subroutine

   end interface
contains

   subroutine to_c_string(str, cstr)
      character(len=*), intent(in) :: str
      character(kind=c_char), allocatable, target, intent(out) :: cstr(:)

      integer :: i, n

      n = len_trim(str)
      allocate (cstr(n + 1))

      do i = 1, n
         cstr(i) = str(i:i)
      end do
      cstr(n + 1) = c_null_char
   end subroutine to_c_string

end module api_functions_mod
