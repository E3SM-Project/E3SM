module shr_kind_mod
  use iso_fortran_env, only : real64
  integer, parameter :: shr_kind_r8=real64
end module
module elm_varctl
  integer, parameter :: iulog=6
  character(1) :: fsurdat=''
  logical :: use_IM2_hillslope_hydrology=.false.
end module
module elm_varcon
  use shr_kind_mod, only : r8=>shr_kind_r8
  real(r8), parameter :: spval=1.e36_r8
  integer, parameter :: ispval=-9999
  character(*), parameter :: grlnd='gridcell'
end module
module spmdMod
  logical, parameter :: masterproc=.true.
end module
module shr_log_mod
contains
  function shr_log_errMsg(file,line) result(msg)
    character(*), intent(in) :: file
    integer, intent(in) :: line
    character(1) :: msg
    msg=''
  end function
end module
module abortutils
contains
  subroutine endrun(msg)
    character(*), intent(in) :: msg
    print *, trim(msg)
    stop 1
  end subroutine
end module
module shr_sys_mod
contains
  subroutine shr_sys_abort(msg)
    character(*), intent(in) :: msg
    print *, trim(msg)
    stop 1
  end subroutine
end module
module fileutils
contains
  subroutine getfil(name,local,mode)
    character(*), intent(in) :: name
    character(*), intent(out) :: local
    integer, intent(in) :: mode
    local=name
  end subroutine
end module
module domainMod
  type domain_type
     integer, pointer :: num_tunits_per_grd(:),mask(:)
  end type
end module
module ncdio_pio
  use netcdf
  use shr_kind_mod, only : r8=>shr_kind_r8
  implicit none
  type file_desc_t
     integer :: id
  end type
  type var_desc_t
     integer :: id
  end type
  interface ncd_io
     module procedure io_r1,io_r2,io_i1,io_i2
  end interface
contains
  subroutine nc_check(status)
    integer, intent(in) :: status
    if (status/=nf90_noerr) then
       print *, nf90_strerror(status)
       stop 2
    end if
  end subroutine
  subroutine ncd_pio_openfile(ncid,name,mode)
    type(file_desc_t), intent(out) :: ncid
    character(*), intent(in) :: name
    integer, intent(in) :: mode
    call nc_check(nf90_open(name,nf90_nowrite,ncid%id))
  end subroutine
  subroutine ncd_pio_closefile(ncid)
    type(file_desc_t), intent(inout) :: ncid
    call nc_check(nf90_close(ncid%id))
  end subroutine
  subroutine check_var(ncid,varname,vardesc,readvar)
    type(file_desc_t), intent(inout) :: ncid
    character(*), intent(in) :: varname
    type(var_desc_t), intent(out) :: vardesc
    logical, intent(out) :: readvar
    readvar=nf90_inq_varid(ncid%id,varname,vardesc%id)==nf90_noerr
  end subroutine
  subroutine check_att(ncid,varid,attrib,att_found)
    type(file_desc_t), intent(inout) :: ncid
    integer, intent(in) :: varid
    character(*), intent(in) :: attrib
    logical, intent(out) :: att_found
    att_found=nf90_inquire_attribute(ncid%id,varid,attrib)==nf90_noerr
  end subroutine
  subroutine ncd_inqdid(ncid,name,dimid,dimexist)
    type(file_desc_t), intent(inout) :: ncid
    character(*), intent(in) :: name
    integer, intent(out) :: dimid
    logical, intent(out) :: dimexist
    dimexist=nf90_inq_dimid(ncid%id,name,dimid)==nf90_noerr
  end subroutine
  subroutine ncd_inqdlen(ncid,dimid,length)
    type(file_desc_t), intent(inout) :: ncid
    integer, intent(in) :: dimid
    integer, intent(out) :: length
    call nc_check(nf90_inquire_dimension(ncid%id,dimid,len=length))
  end subroutine
  subroutine ncd_inqfdims()
  end subroutine
  subroutine check_dim()
  end subroutine
  ! INSERT_IO
end module
module pio
  use ncdio_pio, only : file_desc_t
  use netcdf, only : nf90_inq_varid,nf90_get_att,nf90_noerr
  use shr_kind_mod, only : r8=>shr_kind_r8
  integer, parameter :: pio_noerr=nf90_noerr
contains
  integer function pio_inq_varid(ncid,name,varid) result(status)
    type(file_desc_t), intent(in) :: ncid
    character(*), intent(in) :: name
    integer, intent(out) :: varid
    status=nf90_inq_varid(ncid%id,name,varid)
  end function
  integer function pio_get_att(ncid,varid,name,value) result(status)
    type(file_desc_t), intent(in) :: ncid
    integer, intent(in) :: varid
    character(*), intent(in) :: name
    real(r8), intent(out) :: value
    status=nf90_get_att(ncid%id,varid,name,value)
  end function
end module
! INSERT_CONSTANTS
module elm_varsur
  use shr_kind_mod, only : r8=>shr_kind_r8
  real(r8), pointer :: wt_tunit(:,:),elv_tunit(:,:),slp_tunit(:,:)
  integer, pointer :: asp_tunit(:,:),num_tunit_per_grd(:)
end module
module GridcellType
  use shr_kind_mod, only : r8=>shr_kind_r8
  type grid_properties
     real(r8), pointer :: MaxElevation(:),elevation(:),tgu_wtgcell(:,:)
     integer, pointer :: ntopounits(:)
  end type
  type(grid_properties) :: grc_pp
end module
module topounit_fixture
  use shr_kind_mod, only : r8=>shr_kind_r8
  type top_properties
     real(r8) :: grc_latdeg(21:40),grc_londeg(21:40),wtgcell(21:40),elevation(21:40),slope(21:40)
     integer :: gridcell(21:40),aspect(21:40),topo_grc_ind(21:40),downhill_ti(21:40)
     logical :: active(21:40)
  end type
  type(top_properties) :: top_pp
contains
  ! INSERT_ADD
  ! INSERT_SET
end module
module reader_under_test
  use shr_kind_mod, only : r8=>shr_kind_r8
  use elm_varctl, only : iulog
  use elm_varcon, only : grlnd
  use abortutils
  use pio
  use spmdMod
contains
  ! INSERT_READER
end module
program test_topounit_surface
  use netcdf_test_support, only : initialize_netcdf_for_tests
  use netcdf
  use ieee_arithmetic
  use ncdio_pio, only : nc_check
  use topounit_varcon
  use domainMod
  use elm_varsur
  use GridcellType
  use topounit_fixture
  use reader_under_test
  implicit none
  type(domain_type) :: domain
  character(32) :: mode
  character(24), parameter :: names(8)=[character(24) :: 'topoPerGrid','TopounitFracArea', &
       'TopounitAveElv','MaxTopounitElv','TOPO2','TopounitSlope','TopounitAspect','TOPO']
  integer :: file,gdim,tdim,ids(8),k,n,t,nt,ti
  integer :: counts(3),aspects(3,4)
  real(r8) :: weights(3,4),elevations(3,4),slopes(3,4),grid(3),maxel(3)
  real(r8), parameter :: fallback(3)=[11._r8,22._r8,33._r8]
  logical :: grid_mode,angles(2)
  call initialize_netcdf_for_tests()
  call get_command_argument(1,mode)
  grid_mode=trim(mode)=='grid'.or.trim(mode)=='grid_fallback'
  nt=4
  if (trim(mode)=='single'.or.grid_mode) nt=1
  counts=[2,1,3]
  weights=-999._r8
  weights(1,1:2)=[.2_r8,.8_r8]
  weights(2,1)=1._r8
  weights(3,1:3)=[.25_r8,.75_r8,0._r8]
  if (nt==1) then
     counts=1
     weights(:,1)=1._r8
  end if
  elevations=100._r8
  elevations(1,1)=-100._r8
  elevations(3,3)=-999._r8
  slopes=.25_r8
  aspects=2
  grid=[50._r8,100._r8,150._r8]
  maxel=500._r8
  angles=[trim(mode)/='defaults'.and.trim(mode)/='aspect_only', &
          trim(mode)/='defaults'.and.trim(mode)/='slope_only']
  select case(trim(mode))
  case('bad_count')
     counts(1)=5
  case('zero_count')
     counts(1)=0
  case('negative_weight')
     weights(1,1)=-.2_r8
  case('bad_sum')
     weights(1,1)=.3_r8
  case('sum_roundoff')
     weights(1,1)=.2_r8+5.e-13_r8
  case('sum_outside_tolerance')
     weights(1,1)=.2_r8+2.e-12_r8
  case('max_count')
     counts(3)=4
     weights(3,:)=.25_r8
     elevations(3,3)=100._r8
  case('fill_elevation')
     elevations(1,1)=-999._r8
  case('nan_elevation')
     elevations(1,1)=ieee_value(0._r8,ieee_quiet_nan)
  case('nan_grid')
     grid(1)=ieee_value(0._r8,ieee_quiet_nan)
  case('nan_max')
     maxel(1)=ieee_value(0._r8,ieee_quiet_nan)
  case('negative_slope')
     slopes(1,1)=-.1_r8
  case('nan_slope')
     slopes(1,1)=ieee_value(0._r8,ieee_quiet_nan)
  case('missing_slope')
     slopes(1,1)=-888._r8
  case('bad_aspect')
     aspects(1,1)=-999
  end select
  call nc_check(nf90_create('surface.nc',nf90_clobber,file))
  call nc_check(nf90_def_dim(file,'gridcell',3,gdim))
  if (.not.grid_mode) call nc_check(nf90_def_dim(file,'topounit',nt,tdim))
  ids=-1
  do k=1,8
     if (trim(mode)==trim(names(k))) cycle
     if (grid_mode.and.k/=8) cycle
     if (trim(mode)=='grid_fallback'.and.k==8) cycle
     if (k==6.and..not.angles(1)) cycle
     if (k==7.and..not.angles(2)) cycle
     select case(k)
     case(1)
        call nc_check(nf90_def_var(file,trim(names(k)),nf90_int,[gdim],ids(k)))
     case(7)
        call nc_check(nf90_def_var(file,trim(names(k)),nf90_int,[gdim,tdim],ids(k)))
        call nc_check(nf90_put_att(file,ids(k),'_FillValue',-999))
     case(2,3,6)
        call nc_check(nf90_def_var(file,trim(names(k)),nf90_double,[gdim,tdim],ids(k)))
        call nc_check(nf90_put_att(file,ids(k),'_FillValue',-999._r8))
        if (k==6) call nc_check(nf90_put_att(file,ids(k),'missing_value',-888._r8))
     case default
        call nc_check(nf90_def_var(file,trim(names(k)),nf90_double,[gdim],ids(k)))
     end select
  end do
  call nc_check(nf90_enddef(file))
  if (ids(1)>0) call nc_check(nf90_put_var(file,ids(1),counts))
  if (ids(2)>0) call nc_check(nf90_put_var(file,ids(2),weights(:,1:nt)))
  if (ids(3)>0) call nc_check(nf90_put_var(file,ids(3),elevations(:,1:nt)))
  if (ids(4)>0) call nc_check(nf90_put_var(file,ids(4),maxel))
  if (ids(5)>0) call nc_check(nf90_put_var(file,ids(5),grid))
  if (ids(6)>0) call nc_check(nf90_put_var(file,ids(6),slopes(:,1:nt)))
  if (ids(7)>0) call nc_check(nf90_put_var(file,ids(7),aspects(:,1:nt)))
  if (ids(8)>0) call nc_check(nf90_put_var(file,ids(8),grid))
  call nc_check(nf90_close(file))
  allocate(domain%num_tunits_per_grd(7:9),domain%mask(7:9))
  domain%num_tunits_per_grd=-9999
  domain%mask=1
  call topounit_varcon_init(7,9,'surface.nc',domain)
  call check(max_topounits==nt,'Wrong topounit dimension')
  allocate(wt_tunit(7:9,nt),elv_tunit(7:9,nt),slp_tunit(7:9,nt),asp_tunit(7:9,nt),num_tunit_per_grd(7:9))
  allocate(grc_pp%MaxElevation(7:9),grc_pp%elevation(7:9),grc_pp%ntopounits(7:9),grc_pp%tgu_wtgcell(nt,7:9))
  wt_tunit=-777._r8
  elv_tunit=-777._r8
  slp_tunit=-777._r8
  asp_tunit=-777
  num_tunit_per_grd=-777
  call surfrd_topounit_data(7,9,'surface.nc',fallback)
  call check(all(domain%num_tunits_per_grd==counts),'Decomposition count differs')
  call check(all(num_tunit_per_grd==counts),'Wrong initialized count')
  call check(all(grc_pp%ntopounits==counts),'Gridcell counts differ')
  call check(all(grc_pp%tgu_wtgcell==transpose(wt_tunit)),'Gridcell weights differ')
  if (trim(mode)=='grid_fallback') grid=fallback
  call check(all(grc_pp%elevation==grid),'Wrong grid elevations')
  if (grid_mode) maxel=grid
  call check(all(grc_pp%MaxElevation==maxel),'Wrong maximum elevations')
  ti=20
  do n=7,9
     call check(abs(sum(wt_tunit(n,:))-1._r8)<1.e-12_r8,'Weights not normalized')
     call set_topounit(n,ti,counts(n-6),40._r8,-120._r8)
  end do
  do t=21,ti
     n=top_pp%gridcell(t)
     k=top_pp%topo_grc_ind(t)
     call check(top_pp%elevation(t)==elv_tunit(n,k),'Elevation not transferred')
     call check(top_pp%slope(t)==slp_tunit(n,k),'Slope not transferred')
     call check(top_pp%aspect(t)==asp_tunit(n,k),'Aspect not transferred')
  end do
  do n=7,9
     do t=1,nt
        call check(ieee_is_finite(elv_tunit(n,t)).and.ieee_is_finite(slp_tunit(n,t)),'Undefined property')
        if (t>counts(n-6)) then
           call check(wt_tunit(n,t)==0._r8,'Unused slot has nonzero weight')
        end if
        if (t>counts(n-6).or.wt_tunit(n,t)==0._r8.or.grid_mode) then
           call check(elv_tunit(n,t)==grid(n-6),'Unused/grid slot elevation not initialized')
           call check(slp_tunit(n,t)==0._r8.and.asp_tunit(n,t)==0,'Unused/grid slot angles not initialized')
        else
           call check(elv_tunit(n,t)==elevations(n-6,t),'Supplied elevation lost')
           if (angles(1)) then
              call check(slp_tunit(n,t)==.25_r8,'Supplied slope lost')
           else
              call check(slp_tunit(n,t)==0._r8,'Missing slope not flat')
           end if
           if (angles(2)) then
              call check(asp_tunit(n,t)==2,'Supplied aspect lost')
           else
              call check(asp_tunit(n,t)==0,'Missing aspect not initialized')
           end if
        end if
     end do
  end do
  print *, 'PASS: ',trim(mode),' surface data, nonunit bounds and actual hierarchy initialization'
contains
  subroutine check(condition,message)
    logical, intent(in) :: condition
    character(*), intent(in) :: message
    if (.not.condition) then
       print *, 'FAIL: ',message
       stop 3
    end if
  end subroutine
end program
