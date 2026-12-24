program test_dynamic_fractions
  use netcdf_test_support, only : initialize_netcdf_for_tests
  use netcdf
  use ieee_arithmetic
  use shr_kind_mod, only : r8=>shr_kind_r8
  use ncdio_pio
  use dynFileMod, only : dyn_file_type
  use dynVarTimeUninterpMod, only : dyn_var_time_uninterp_type
  use dynTimeInfoMod, only : YEAR_POSITION_END_OF_TIMESTEP,model_year
  use decompMod, only : proc_bounds
  use GridcellType, only : grc_pp
  implicit none
  type(dyn_file_type), target :: file
  type(dyn_var_time_uninterp_type) :: variable
  real(r8) :: data(5,12,3,2),local(7:9,12,3),nan
  integer :: counts(5),ncid,dims(4),varid,g,t,year
  character(32) :: mode
  call initialize_netcdf_for_tests()
  call get_command_argument(1,mode)
  nan=ieee_value(0._r8,ieee_quiet_nan)
  counts=[1,0,1,2,12];global_points=[4,2,5]
  proc_bounds%begg=7;proc_bounds%endg=9
  allocate(grc_pp%ntopounits(7:9));grc_pp%ntopounits=counts(global_points)
  data=9.969209968386869e36_r8
  data(4,3:,:,:)=nan
  do year=1,2
     do g=1,5
        do t=1,counts(g)
           data(g,t,:,year)=[10._r8*year,20._r8*year,100._r8-30._r8*year]
        end do
     end do
  end do
  if (trim(mode)=='nan') data(5,12,2,1)=nan
  if (trim(mode)=='fill') data(5,12,2,1)=9.969209968386869e36_r8
  call nc_check(nf90_create('fractions.nc',nf90_clobber,ncid))
  call nc_check(nf90_def_dim(ncid,'gridcell',5,dims(1)))
  call nc_check(nf90_def_dim(ncid,'topounit',12,dims(2)))
  call nc_check(nf90_def_dim(ncid,'natpft',3,dims(3)))
  call nc_check(nf90_def_dim(ncid,'time',2,dims(4)))
  call nc_check(nf90_def_var(ncid,'PCT_NAT_PFT',nf90_double,dims,varid))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid,varid,data))
  call nc_check(nf90_close(ncid))
  file=dyn_file_type('fractions.nc',YEAR_POSITION_END_OF_TIMESTEP)
  variable=dyn_var_time_uninterp_type(dyn_file=file,varname='PCT_NAT_PFT',dim1name='gridcell', &
       conversion_factor=100._r8,do_check_sums_equal_1=.true.,data_shape=[3,12,3])
  do year=1,2
     model_year=year
     call variable%get_current_data(local)
     do g=7,9
        if (any(local(g,grc_pp%ntopounits(g)+1:,:)/=0._r8)) error stop 'Inactive dynamic fractions not zero'
        do t=1,grc_pp%ntopounits(g)
           if (any(abs(local(g,t,:)-[.1_r8*year,.2_r8*year,1._r8-.3_r8*year])>1.e-14_r8)) &
                error stop 'Active dynamic fractions changed'
        end do
     end do
  end do
  print *,'PASS: generated dynVar reads changing years, scattered points, nonunit bounds and fill/NaN padding'
end program
