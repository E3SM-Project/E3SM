module test_support
  use iso_fortran_env, only : r8=>real64
  use netcdf
  implicit none
  integer, parameter :: iulog=6
  character(*), parameter :: grlnd='gridcell',nameg='gridcell',varname='PCT_NAT_PFT'
  integer :: max_topounits=12
  logical :: enabled=.true.
  integer :: reads=0
  type bounds_type
     integer :: begg=7,endg=9
  end type
  type grid_properties
     integer :: ntopounits(7:9)=[2,1,12]
  end type
  type(grid_properties) :: grc_pp
  type file_type
     integer :: id
  end type
  type(file_type) :: dynpft_file
contains
  subroutine check(condition,message)
    logical, intent(in) :: condition
    character(*), intent(in) :: message
    if (.not.condition) then
       print *, 'FAIL: ',message
       stop 2
    end if
  end subroutine
  subroutine nc_check(status)
    integer, intent(in) :: status
    if (status/=nf90_noerr) then
       print *,nf90_strerror(status)
       stop 3
    end if
  end subroutine
  subroutine endrun(msg,decomp_index,elmlevel)
    character(*), intent(in) :: msg
    integer, optional, intent(in) :: decomp_index
    character(*), optional, intent(in) :: elmlevel
    print *,trim(msg)
    stop 1
  end subroutine
  function errMsg(file,line) result(msg)
    character(*), intent(in) :: file
    integer, intent(in) :: line
    character(32) :: msg
    msg='Consistency check failed'
  end function
end module
module elm_varsur
  use test_support, only : r8
  real(r8), allocatable :: wt_nat_patch(:,:,:)
end module
module elm_varpar
  integer, parameter :: natpft_size=3
end module
module ncdio_pio
  use test_support
contains
  subroutine ncd_io(ncid,varname,flag,data,dim1name,nt,readvar)
    type(file_type), intent(in) :: ncid
    character(*), intent(in) :: varname,flag,dim1name
    real(r8), pointer :: data(:,:,:)
    integer, intent(in) :: nt
    logical, intent(out) :: readvar
    integer :: varid,status
    reads=reads+1
    call check(nt==1,'Check must read first time slice')
    status=nf90_inq_varid(ncid%id,varname,varid)
    readvar=status==nf90_noerr
    if (.not.readvar) return
    call nc_check(nf90_get_var(ncid%id,varid,data,start=[1,1,1,nt], &
         count=[size(data,1),size(data,2),size(data,3),1]))
  end subroutine
end module
module check_under_test
  use test_support
contains
  subroutine dynpft_read_consistency_nl(check_dynpft_consistency)
    logical, intent(out) :: check_dynpft_consistency
    check_dynpft_consistency=enabled
  end subroutine
  ! INSERT_CHECK
end module
program test_dynpft_consistency
  use netcdf_test_support, only : initialize_netcdf_for_tests
  use ieee_arithmetic
  use test_support
  use elm_varsur
  use elm_varpar
  use check_under_test
  implicit none
  type(bounds_type) :: bounds
  character(32) :: mode
  integer :: dims(4),varid,g,t,m,k
  real(r8), allocatable :: data(:,:,:,:)
  real(r8), parameter :: pfts(0:2)=[.125_r8,.375_r8,.5_r8]
  call initialize_netcdf_for_tests()
  call get_command_argument(1,mode)
  if (trim(mode)=='single') then
     max_topounits=1
     grc_pp%ntopounits=1
  end if
  allocate(wt_nat_patch(7:9,max_topounits,0:2),data(3,max_topounits,3,2))
  ! Padding deliberately differs and contains NaNs: it is not a configured slot.
  wt_nat_patch=-999._r8
  data=ieee_value(0._r8,ieee_quiet_nan)
  do g=7,9
     do t=1,grc_pp%ntopounits(g)
        do m=0,2
           wt_nat_patch(g,t,m)=pfts(mod(m+t+g,3))
           data(g-6,t,m+1,1)=100._r8*wt_nat_patch(g,t,m)
        end do
     end do
  end do
  ! Deliberately incompatible later data must not be used by the initial check.
  data(:,:,:,2)=0._r8
  select case(trim(mode))
  case('slot1')
     data(1,1,1,1)=data(1,1,1,1)+1._r8
  case('slot2','disabled')
     data(1,2,1,1)=data(1,2,1,1)+1._r8
  case('slot12')
     data(3,12,1,1)=data(3,12,1,1)+1._r8
  case('other_grid')
     data(3,2,1,1)=data(3,2,1,1)+1._r8
  case('within_tolerance')
     data(1,2,1,1)=data(1,2,1,1)+5.e-12_r8
  case('outside_tolerance')
     data(1,2,1,1)=data(1,2,1,1)+2.e-11_r8
  case('nan_dynamic')
     data(1,2,1,1)=ieee_value(0._r8,ieee_quiet_nan)
  case('nan_surface')
     wt_nat_patch(7,2,0)=ieee_value(0._r8,ieee_quiet_nan)
  case('bad_count')
     grc_pp%ntopounits(7)=max_topounits+1
  case('zero_count')
     grc_pp%ntopounits(7)=0
  end select
  if (trim(mode)=='disabled') enabled=.false.
  call nc_check(nf90_create('dynpft.nc',nf90_clobber,dynpft_file%id))
  call nc_check(nf90_def_dim(dynpft_file%id,'gridcell',3,dims(1)))
  call nc_check(nf90_def_dim(dynpft_file%id,'topounit',max_topounits,dims(2)))
  call nc_check(nf90_def_dim(dynpft_file%id,'natpft',3,dims(3)))
  call nc_check(nf90_def_dim(dynpft_file%id,'time',2,dims(4)))
  if (trim(mode)/='missing_variable') &
       call nc_check(nf90_def_var(dynpft_file%id,varname,nf90_double,dims,varid))
  call nc_check(nf90_enddef(dynpft_file%id))
  if (trim(mode)/='missing_variable') call nc_check(nf90_put_var(dynpft_file%id,varid,data))
  call nc_check(nf90_close(dynpft_file%id))
  call nc_check(nf90_open('dynpft.nc',nf90_nowrite,dynpft_file%id))
  call dynpft_check_consistency(bounds)
  call nc_check(nf90_close(dynpft_file%id))
  if (enabled) then
     call check(reads==1,'Consistency check must read once')
  else
     call check(reads==0,'Disabled consistency check read data')
  end if
  print *, 'PASS: ',trim(mode),' with nonunit grid/PFT bounds and configured-slot checking'
end program
