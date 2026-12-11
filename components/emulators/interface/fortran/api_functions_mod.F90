! This API allows an external process implemented in Fortran to create a harness to attach
! to a CouplerDriver. See api_functions.hpp for the C interface.
module api_functions_mod
   use iso_c_binding, only: c_ptr, c_int, c_bool, c_char, c_float, c_double, c_null_char
   implicit none
   public

   type :: harness
     type(c_ptr) :: handle
   end type harness

   type :: grid_descriptor
     ! FIXME:
   end type grid_descriptor

   type :: process_run_options
     ! FIXME:
   end type process_run_options

   type, bind(C) :: dimension_desc_c
      type(c_ptr)    :: name
      integer(c_int) :: local_extent
      integer(c_int) :: global_extent
   end type dimension_desc_c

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
   end type grid_desc_c

   type, bind(C) :: process_run_opts_c
      real(c_float)  :: dt
      integer(c_int) :: coupling_interval
      integer(c_int) :: ymd
      integer(c_int) :: tod
   end type process_run_opts_c

   type, bind(C) :: process_descriptor_c
      type(process_run_opts_c) :: run_opts
      type(grid_desc_c)        :: grid
      type(c_ptr)              :: emulator_config_path
   end type process_descriptor_c

   interface
      function c_harness_create() result(handle) bind(C, name="harness_create")
         import      :: c_ptr
         type(c_ptr) :: handle
      end function

      subroutine c_harness_destroy(handle) bind(C, name="harness_destroy")
         import :: c_ptr
         type(c_ptr), value :: handle
      end subroutine

      subroutine c_harness_run_process(handle, name, ymd, tod) bind(C, name="harness_run_process")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), value :: ymd, tod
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

   function harness_create() result(h)
      type(harness) :: h
      h%handle = c_harness_create()
   end function harness_create

   subroutine harness_destroy(h)
      type(harness), intent(inout) :: h
      call c_harness_destroy(h%handle)
   end subroutine harness_destroy

   subroutine harness_run_process(h, name, ymd, tod)
      type(harness), intent(inout) :: h
      character, intent(in)        :: name(*)
      integer, intent(in)          :: ymd, tod
      call c_harness_run_process(h%handle, name, ymd, tod)
   end subroutine harness_run_process

   subroutine harness_add_process(h, run_opts, grid, emulator_config_path)
      type(harness), intent(inout)          :: h
      type(process_run_options), intent(in) :: run_opts
      type(grid_descriptor), intent(in)     :: grid
      character, intent(in)                 :: emulator_config_path(*)

      type(process_descriptor_c) :: desc_c
      ! FIXME: 

      call c_harness_add_process(h%handle, desc_c)
   end subroutine harness_add_process

   subroutine harness_import_to_external(h)
      type(harness), intent(inout) :: h
      call c_harness_import_to_external(h%handle)
   end subroutine harness_import_to_external

   subroutine harness_export_from_external(h)
      type(harness), intent(inout) :: h
      call c_harness_import_to_external(h%handle)
   end subroutine harness_export_from_external

   subroutine harness_register_field(h, name, extent, dtype, data)
      type(harness), intent(inout) :: h
      character, intent(in)        :: name(*)
      integer, intent(in)          :: extent
      integer, intent(in)          :: dtype
      type(c_ptr), value           :: data
   end subroutine harness_register_field

end module api_functions_mod
