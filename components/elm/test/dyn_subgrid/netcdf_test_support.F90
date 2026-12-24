module netcdf_test_support
  use netcdf
  use, intrinsic :: ieee_exceptions
  implicit none
contains
  subroutine initialize_netcdf_for_tests()
    ! HDF5 probes floating-point representations during its first initialization.
    ! Warm up that external library with traps masked; restore the test's traps
    ! before executing any production routine or checking numerical behavior.
    logical :: invalid_mode, zero_mode, overflow_mode
    integer :: ncid, status, close_status
    call ieee_get_halting_mode(ieee_invalid, invalid_mode)
    call ieee_get_halting_mode(ieee_divide_by_zero, zero_mode)
    call ieee_get_halting_mode(ieee_overflow, overflow_mode)
    call ieee_set_halting_mode(ieee_invalid, .false.)
    call ieee_set_halting_mode(ieee_divide_by_zero, .false.)
    call ieee_set_halting_mode(ieee_overflow, .false.)
    status = nf90_create('netcdf-library-init.nc', ior(nf90_clobber,nf90_netcdf4), ncid)
    if (status == nf90_noerr) then
      close_status = nf90_close(ncid)
      if (close_status /= nf90_noerr) status = close_status
    end if
    call ieee_set_flag(ieee_invalid, .false.)
    call ieee_set_flag(ieee_divide_by_zero, .false.)
    call ieee_set_flag(ieee_overflow, .false.)
    call ieee_set_halting_mode(ieee_invalid, invalid_mode)
    call ieee_set_halting_mode(ieee_divide_by_zero, zero_mode)
    call ieee_set_halting_mode(ieee_overflow, overflow_mode)
    if (status /= nf90_noerr) error stop 'NetCDF test-library initialization failed'
  end subroutine initialize_netcdf_for_tests
end module netcdf_test_support
