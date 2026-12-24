#define SHR_ASSERT_ALL(condition, message) call check(all(condition), message)
module decompMod
  implicit none
  type bounds_type
     integer :: begg=7, endg=7, begt=13, endt=15, begc=21, endc=25, begl=31, endl=33
  end type
end module
module elm_varcon
  use iso_fortran_env, only : real64
  implicit none
  integer, parameter :: r8=real64
  real(r8), parameter :: spval=1.e36_r8
end module
module elm_varpar
  integer, parameter :: nlevgrnd=1, nlevsoi=1, nlevurb=1
end module
module column_varcon
  integer, parameter :: icol_roof=1, icol_sunwall=2, icol_shadewall=3
  integer, parameter :: icol_road_perv=4, icol_road_imperv=5
end module
module elm_time_manager
  implicit none
  integer :: nstep=1, day_prev=1, sec_prev=0, day_curr=2, sec_curr=0
contains
  subroutine get_prev_date(year, month, day, sec)
    integer, intent(out) :: year, month, day, sec
    year=1
    month=1
    day=day_prev
    sec=sec_prev
  end subroutine
  subroutine get_curr_date(year, month, day, sec)
    integer, intent(out) :: year, month, day, sec
    year=1
    month=2
    day=day_curr
    sec=sec_curr
  end subroutine
  integer function get_nstep()
    get_nstep=nstep
  end function
end module
module test_support
  use elm_varcon
  use decompMod
  use netcdf
  implicit none
  integer, parameter :: iulog=6, ncd_double=nf90_double
  integer, parameter :: nsrStartup=0
  integer :: nsrest=0
  character(*), parameter :: namet='topounit'
  logical :: strict_restart=.true.
  type file_desc_t
     integer :: id
  end type
contains
  subroutine check(condition, msg)
    logical, intent(in) :: condition
    character(*), intent(in) :: msg
    if (.not. condition) then
       print *, msg
       error stop 1
    end if
  end subroutine
  subroutine nc_check(status)
    integer, intent(in) :: status
    call check(status==nf90_noerr, nf90_strerror(status))
  end subroutine
  subroutine endrun(msg, decomp_index, elmlevel)
    character(*), intent(in) :: msg
    integer, optional, intent(in) :: decomp_index
    character(*), optional, intent(in) :: elmlevel
    print *, msg
    error stop 1
  end subroutine
  function errMsg(file, line) result(msg)
    character(*), intent(in) :: file
    integer, intent(in) :: line
    character(512) :: msg
    write(msg,'(a,a,i0)') file, ':', line
  end function
  subroutine restartvar(ncid, flag, varname, xtype, dim1name, long_name, units, interpinic_flag, readvar, data)
    type(file_desc_t), intent(inout) :: ncid
    character(*), intent(in) :: flag, varname, dim1name, long_name, units, interpinic_flag
    integer, intent(in) :: xtype
    logical, intent(out) :: readvar
    real(r8), pointer :: data(:)
    integer :: varid, dimid, status, length
    readvar=.false.
    if (flag=='define') then
       call nc_check(nf90_inq_dimid(ncid%id, dim1name, dimid))
       call nc_check(nf90_inquire_dimension(ncid%id, dimid, len=length))
       call check(length==size(data), 'Wrong restart dimension')
       call nc_check(nf90_def_var(ncid%id, varname, xtype, [dimid], varid))
       call nc_check(nf90_put_att(ncid%id, varid, 'units', units))
    else
       status=nf90_inq_varid(ncid%id, varname, varid)
       if (status==nf90_enotvar .and. flag=='read') then
          if (strict_restart) call endrun('Missing required restart field '//varname)
          return
       end if
       call nc_check(status)
       if (flag=='write') then
          call nc_check(nf90_put_var(ncid%id, varid, data))
       else
          call nc_check(nf90_get_var(ncid%id, varid, data))
          readvar=.true.
       end if
    end if
  end subroutine
end module
! INSERT_STATE_MODULES
module ColumnDataType
  use elm_varcon
  implicit none
  type column_carbon_state
     real(r8), pointer :: begcb(:), endcb(:)
  end type
end module
module subgridAveMod
  use test_support
  implicit none
  type column_properties
     logical :: active(21:25)=[.true.,.true.,.true.,.true.,.false.]
     real(r8) :: wttopounit(21:25)=[.25_r8,.75_r8,.6_r8,.4_r8,0._r8]
     integer :: landunit(21:25)=[31,31,32,32,33], topounit(21:25)=[13,13,14,14,15]
  end type
  type(column_properties) :: col_pp
  interface c2t
     module procedure c2t_1d
  end interface
contains
  subroutine build_scale_l2t(bounds, kind, scale)
    type(bounds_type), intent(in) :: bounds
    character(*), intent(in) :: kind
    real(r8), intent(out) :: scale(:)
    call check(kind=='unity', 'Unexpected scale')
    scale=1._r8
  end subroutine
  subroutine create_scale_c2l(bounds, kind, scale)
    type(bounds_type), intent(in) :: bounds
    character(*), intent(in) :: kind
    real(r8), intent(out) :: scale(:)
    call check(kind=='unity', 'Unexpected scale')
    scale=1._r8
  end subroutine
  subroutine p2c()
  end subroutine
  subroutine c2g(bounds, carr, garr, c2l_scale_type, l2g_scale_type)
    type(bounds_type), intent(in) :: bounds
    real(r8), intent(in) :: carr(bounds%begc:)
    real(r8), intent(out) :: garr(bounds%begg:)
    character(*), intent(in) :: c2l_scale_type, l2g_scale_type
    real(r8) :: top(bounds%begt:bounds%endt)
    call c2t(bounds, carr, top, c2l_scale_type, l2g_scale_type)
    garr(7)=.2_r8*top(13)+.8_r8*top(14)
  end subroutine
  ! INSERT_C2T
end module
module monthly_under_test
  use test_support
  implicit none
contains
  ! INSERT_MONTHLY_ROUTINES
end module
program test_bgc_restart
  use netcdf_test_support, only : initialize_netcdf_for_tests
  use test_support
  use TopounitDataType
  use GridcellDataType
  use ColumnDataType
  use monthly_under_test
  use elm_time_manager
  implicit none
  type(bounds_type) :: bounds
  type(file_desc_t) :: file
  type(topounit_carbon_state) :: top(3)
  type(gridcell_carbon_state) :: grc(3)
  type(topounit_nitrogen_state) :: tn
  type(topounit_phosphorus_state) :: tp
  type(gridcell_nitrogen_state) :: gn
  type(gridcell_phosphorus_state) :: gp
  type(column_carbon_state) :: col
  character(3), parameter :: species(3)=['c12','c13','c14']
  character(16) :: arg
  integer :: i, dimid, nvars
  call initialize_netcdf_for_tests()
  call get_command_argument(1,arg)
  if (trim(arg)=='branch') then
     nsrest=2
     strict_restart=.false.
  end if
  do i=1,3
     allocate(top(i)%seedc(13:15),top(i)%tcs_month_beg(13:15),top(i)%tcs_month_end(13:15))
     allocate(grc(i)%seedc(7:7),grc(i)%tcs_month_beg(7:7),grc(i)%tcs_month_end(7:7))
     top(i)%seedc=[-1._r8,-2._r8,0._r8]*i
     grc(i)%seedc=-1.8_r8*i
     top(i)%tcs_month_beg=spval
     top(i)%tcs_month_end=spval
     grc(i)%tcs_month_beg=spval
     grc(i)%tcs_month_end=spval
  end do
  allocate(tn%seedn(13:15),tp%seedp(13:15),gn%seedn(7:7),gp%seedp(7:7))
  tn%seedn=[-4._r8,-5._r8,0._r8]
  tp%seedp=[-6._r8,-7._r8,0._r8]
  gn%seedn=-4.8_r8
  gp%seedp=-6.8_r8
  allocate(col%begcb(21:25),col%endcb(21:25))
  col%begcb=[10._r8,30._r8,100._r8,200._r8,spval]
  col%endcb=2*col%begcb
  call CBudget_SetBeginningMonthlyStates(bounds,col,grc(1),top(1))
  call check(all(abs(top(1)%tcs_month_beg(13:14)-[25._r8,140._r8])<1.e-12_r8),'Wrong monthly beginning')
  call check(top(1)%tcs_month_beg(15)==spval,'Inactive topounit must stay missing')
  call check(abs(grc(1)%tcs_month_beg(7)-117._r8)<1.e-12_r8,'Wrong gridcell monthly beginning')
  nstep=20
  call CBudget_SetBeginningMonthlyStates(bounds,col,grc(1),top(1))
  call check(top(1)%tcs_month_beg(13)==25._r8,'Beginning state overwritten midmonth')
  day_curr=1
  call CBudget_SetEndingMonthlyStates(bounds,col,grc(1),top(1))
  call check(all(abs(top(1)%tcs_month_end(13:14)-[50._r8,280._r8])<1.e-12_r8),'Wrong monthly ending')

  call nc_check(nf90_create('restart.nc',nf90_clobber,file%id))
  call nc_check(nf90_def_dim(file%id,'topounit',3,dimid))
  call nc_check(nf90_def_dim(file%id,'gridcell',1,dimid))
  if (len_trim(arg)==0) call restart_all('define')
  call nc_check(nf90_enddef(file%id))
  if (len_trim(arg)==0) call restart_all('write')
  call nc_check(nf90_close(file%id))
  do i=1,3
     top(i)%seedc=99._r8
     grc(i)%seedc=99._r8
  end do
  top(1)%tcs_month_beg=99._r8
  top(1)%tcs_month_end=99._r8
  tn%seedn=99._r8
  tp%seedp=99._r8
  gn%seedn=99._r8
  gp%seedp=99._r8
  call nc_check(nf90_open('restart.nc',nf90_nowrite,file%id))
  call restart_all('read')
  call nc_check(nf90_inquire(file%id,nVariables=nvars))
  call check(nvars==14,'Wrong restart variable count or duplicate isotope diagnostics')
  call nc_check(nf90_close(file%id))
  do i=1,3
     call check(all(top(i)%seedc==[-1._r8,-2._r8,0._r8]*i),'Topounit isotope/C pool lost')
     call check(all(grc(i)%seedc==-1.8_r8*i),'Gridcell isotope/C pool lost')
  end do
  call check(all(tn%seedn==[-4._r8,-5._r8,0._r8]),'N pool lost')
  call check(all(tp%seedp==[-6._r8,-7._r8,0._r8]),'P pool lost')
  call check(all(gn%seedn==-4.8_r8).and.all(gp%seedp==-6.8_r8),'Gridcell nutrient pools lost')
  call check(top(1)%tcs_month_beg(13)==25._r8,'Beginning monthly state lost on restart')
  call check(top(1)%tcs_month_end(14)==280._r8,'Ending monthly state lost on restart')
  call check(top(1)%tcs_month_beg(15)==spval.and.top(1)%tcs_month_end(15)==spval, &
       'Inactive topounit monthly state lost on restart')
  call check(grc(1)%tcs_month_beg(7)==117._r8.and.grc(1)%tcs_month_end(7)==234._r8, &
       'Gridcell monthly state lost on restart')
  day_curr=2
  call CBudget_SetEndingMonthlyStates(bounds,col,grc(1),top(1))
  call check(all(top(1)%tcs_month_end==spval),'Non-boundary end must be missing')
  print *, 'PASS: actual monthly routines, unequal areas, inactive topounit, nonunit bounds and NetCDF BGC round trip'

  call nc_check(nf90_create('initial.nc',nf90_clobber,file%id))
  call nc_check(nf90_enddef(file%id))
  call nc_check(nf90_close(file%id))
  call nc_check(nf90_open('initial.nc',nf90_nowrite,file%id))
  strict_restart=.false.
  call restart_all('read')
  do i=1,3
     call check(all(top(i)%seedc==0._r8).and.all(grc(i)%seedc==0._r8),'IC carbon/isotope defaults wrong')
  end do
  call check(all(tn%seedn==0._r8).and.all(tp%seedp==0._r8).and. &
       all(gn%seedn==0._r8).and.all(gp%seedp==0._r8),'IC nutrient defaults wrong')
  call check(all(top(1)%tcs_month_beg==spval).and.all(top(1)%tcs_month_end==spval).and. &
       all(grc(1)%tcs_month_beg==spval).and.all(grc(1)%tcs_month_end==spval), &
       'Missing initial monthly diagnostics must not invent data')
  call nc_check(nf90_close(file%id))
  print *, 'PASS: missing initial-condition states use logged defaults'
contains
  subroutine restart_all(flag)
    character(*), intent(in) :: flag
    integer :: i
    do i=1,3
       call top(i)%Restart(bounds,file,flag,species(i))
       call grc(i)%Restart(bounds,file,flag,species(i))
    end do
    call tn%Restart(bounds,file,flag)
    call tp%Restart(bounds,file,flag)
    call gn%Restart(bounds,file,flag)
    call gp%Restart(bounds,file,flag)
  end subroutine
end program
