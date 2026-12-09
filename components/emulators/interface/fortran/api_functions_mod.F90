module api_functions_mod
   use iso_c_binding, only: c_ptr, c_char, c_double
   implicit none
   public

   type :: CPL7Emulator
     type(c_ptr) :: handle = c_null_ptr
   end type

contains
   type :: CPL7HarnessDescriptor
     integer            :: f_comm
     character(len=255) :: config_path, plan_path
     character(len=512) :: x2c_fields, c2x_fields
     real(c_double)     :: coupling_dt
   end type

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

   subroutine cpl7_emulator_init(emu, comm, config_path, plan_path, gids, gsize, coupling_dt, &
                                 x2c_fields, x2c, c2x_fields, c2x, summary, error_msg, rc)
      type(CPL7Emulator),     intent(inout) :: emu
      integer,                intent(in)    :: comm, gsize, coupling_dt
      character(len=*),       intent(in)    :: config_path, plan_path, x2c_fields, c2x_fields
      integer,                intent(in)    :: gids(:)
      real(c_double), target, intent(inout) :: x2c(:,:), c2x(:,:)
      character(len=*),       intent(out)   :: summary, errmsg
      integer,                intent(out)   :: rc

      ! FIXME: extract stuff from emulator_cpl7_init in emulator_cpl7_mod.F90 here!

   end subroutine cpl7_emulator_init

   !> One coupling interval that starts at (ymd, tod).
   subroutine cpl7_emulator_step(emu, ymd, tod, errmsg, rc)
      type(emulator_cpl7_type), intent(inout) :: emu
      integer, intent(in) :: ymd, tod
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: rc
      character(kind=c_char) :: cerr(errlen)
      rc = c_run(emu%handle, int(ymd, c_int), int(tod, c_int), cerr, int(errlen, c_int))
      errmsg = ''
      if (rc /= 0) errmsg = fstr(cerr)
   end subroutine cpl7_emulator_step

   !> Saves the emulator's state, for an exact restart.
   subroutine cpl7_emulator_write_restart(emu, path, errmsg, rc)
      type(emulator_cpl7_type), intent(inout) :: emu
      character(len=*), intent(in) :: path
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: rc
      character(kind=c_char) :: cerr(errlen)
      rc = c_restart(emu%handle, cstr(path), cerr, int(errlen, c_int))
      errmsg = ''
      if (rc /= 0) errmsg = fstr(cerr)
   end subroutine emulator_cpl7_write_restart

   !> Restores what emulator_cpl7_write_restart saved.
   subroutine emulator_cpl7_read_restart(emu, path, errmsg, rc)
      type(emulator_cpl7_type), intent(inout) :: emu
      character(len=*), intent(in) :: path
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: rc
      character(kind=c_char) :: cerr(errlen)
      rc = c_read_restart(emu%handle, cstr(path), cerr, int(errlen, c_int))
      errmsg = ''
      if (rc /= 0) errmsg = fstr(cerr)
   end subroutine emulator_cpl7_read_restart

   subroutine emulator_cpl7_final(emu)
      type(emulator_cpl7_type), intent(inout) :: emu
      if (c_associated(emu%handle)) call c_finalize(emu%handle)
      emu%handle = c_null_ptr
   end subroutine emulator_cpl7_final

   interface
      function c_harness_create(descriptor) result(handle) bind(C, name="harness_create")
         import                      :: c_ptr
         type(CPL7HarnessDescriptor) :: descriptor
         type(c_ptr)                 :: handle
      end function

      subroutine c_harness_destroy(handle) bind(C, name="harness_destroy")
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

end module api_functions_mod
