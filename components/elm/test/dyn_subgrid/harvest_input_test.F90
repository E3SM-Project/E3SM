module shr_kind_mod
  use iso_fortran_env, only : shr_kind_r8 => real64
end module

module abortutils
  implicit none
contains
  subroutine endrun(msg)
    character(len=*), intent(in) :: msg
    write(*,*) trim(msg)
    error stop 1
  end subroutine
end module

module shr_log_mod
  implicit none
contains
  function shr_log_errMsg(file, line) result(msg)
    character(len=*), intent(in) :: file
    integer, intent(in) :: line
    character(len=512) :: msg
    write(msg, '(a,a,a,i0)') ' at ', file, ':', line
  end function
end module

module shr_assert_mod
  implicit none
  interface shr_assert_all
     module procedure shr_assert, shr_assert_all_1d
  end interface
contains
  subroutine shr_assert(condition, msg)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: msg
    if (.not. condition) then
       write(*,*) msg
       error stop 1
    end if
  end subroutine
  subroutine shr_assert_all_1d(condition, msg)
    logical, intent(in) :: condition(:)
    character(len=*), intent(in) :: msg
    call shr_assert(all(condition), msg)
  end subroutine
end module

module elm_varctl
  implicit none
  integer, parameter :: iulog = 6
  logical :: use_cn = .true., use_fates = .false.
end module

module elm_varcon
  implicit none
  character(len=8), parameter :: grlnd = 'gridcell'
end module

module topounit_varcon
  implicit none
  integer :: max_topounits
  logical :: has_topounit = .true.
end module

module decompMod
  implicit none
  integer, parameter :: BOUNDS_LEVEL_PROC = 1
  type bounds_type
     integer :: level = BOUNDS_LEVEL_PROC, begg, endg
  end type
  type(bounds_type) :: proc_bounds
contains
  subroutine get_proc_bounds(bounds)
    type(bounds_type), intent(out) :: bounds
    bounds=proc_bounds
  end subroutine
end module

module GridcellType
  implicit none
  type gridcell_properties
     integer, allocatable :: ntopounits(:)
  end type
  type(gridcell_properties) :: grc_pp
end module

module spmdMod
  implicit none
  logical, parameter :: masterproc = .true.
end module

module surfrdUtilsMod
  use shr_kind_mod, only : r8 => shr_kind_r8
  implicit none
contains
  subroutine check_sums_equal_1_2d(data, dim, varname, subname)
    real(r8), intent(in) :: data(:,:)
    integer, intent(in) :: dim
    character(len=*), intent(in) :: varname, subname
    error stop 'Harvest must not request fraction-sum checking'
  end subroutine
  subroutine check_sums_equal_1_3d(data, dim, varname, subname, ntpu)
    real(r8), intent(in) :: data(:,:,:)
    integer, intent(in) :: dim
    character(len=*), intent(in) :: varname, subname
    integer, optional, intent(in) :: ntpu(:)
    error stop 'Harvest must not request fraction-sum checking'
  end subroutine
  subroutine zero_inactive_topounits(data,lb,ntpu)
    real(r8), intent(inout) :: data(:,:,:)
    integer, intent(in) :: lb,ntpu(:)
    error stop 'Harvest must not request fraction sanitizing'
  end subroutine
end module

module ncdio_pio
  use netcdf
  use shr_kind_mod, only : r8 => shr_kind_r8
  implicit none
  type file_desc_t
     integer :: id
  end type
  type var_desc_t
     integer :: id
  end type
  integer, allocatable :: global_points(:)
  integer :: reads = 0
  interface ncd_io
     module procedure read_1d, read_2d, read_3d
  end interface
contains
  subroutine nc_check(status)
    integer, intent(in) :: status
    if (status /= nf90_noerr) then
       write(*,*) trim(nf90_strerror(status))
       error stop 1
    end if
  end subroutine

  subroutine ncd_inqvid(ncid, varname, varid, vardesc)
    class(file_desc_t), intent(in) :: ncid
    character(len=*), intent(in) :: varname
    integer, intent(out) :: varid
    type(var_desc_t), intent(out) :: vardesc
    call nc_check(nf90_inq_varid(ncid%id, varname, varid))
    vardesc%id = varid
  end subroutine

  subroutine ncd_getatt(ncid, varid, attname, attvalue)
    class(file_desc_t), intent(in) :: ncid
    integer, intent(in) :: varid
    character(len=*), intent(in) :: attname
    character(len=*), intent(out) :: attvalue
    call nc_check(nf90_get_att(ncid%id, varid, attname, attvalue))
  end subroutine

  subroutine read_2d(ncid, varname, flag, data, dim1name, nt, readvar)
    class(file_desc_t), intent(inout) :: ncid
    character(len=*), intent(in) :: varname, flag, dim1name
    integer, intent(in) :: nt
    real(r8), intent(out) :: data(:,:)
    logical, intent(out) :: readvar
    integer :: varid, dimids(3), nspace, ntop, i
    real(r8), allocatable :: full_data(:,:)
    if (flag /= 'read' .or. dim1name /= 'gridcell') error stop 'Unexpected I/O request'
    call nc_check(nf90_inq_varid(ncid%id, varname, varid))
    call nc_check(nf90_inquire_variable(ncid%id, varid, dimids=dimids))
    call nc_check(nf90_inquire_dimension(ncid%id, dimids(1), len=nspace))
    call nc_check(nf90_inquire_dimension(ncid%id, dimids(2), len=ntop))
    ! Match the spatial-first, unswitched distributed PIO contract.
    if (size(data,1) /= size(global_points) .or. size(data,2) /= ntop) then
       write(*,*) 'Wrong spatial/topounit shape:', shape(data), 'expected', size(global_points), ntop
       error stop 1
    end if
    allocate(full_data(nspace,ntop))
    call nc_check(nf90_get_var(ncid%id, varid, full_data, start=[1,1,nt], count=[nspace,ntop,1]))
    do i = 1, size(global_points)
       data(i,:) = full_data(global_points(i),:)
    end do
    reads = reads + 1
    readvar = .true.
  end subroutine

  subroutine read_1d(ncid, varname, flag, data, dim1name, nt, readvar)
    class(file_desc_t), intent(inout) :: ncid
    character(len=*), intent(in) :: varname, flag, dim1name
    integer, intent(in) :: nt
    real(r8), intent(out) :: data(:)
    logical, intent(out) :: readvar
    integer :: varid, dimids(2), nspace, i
    real(r8), allocatable :: full_data(:)
    call nc_check(nf90_inq_varid(ncid%id,varname,varid))
    call nc_check(nf90_inquire_variable(ncid%id,varid,dimids=dimids))
    call nc_check(nf90_inquire_dimension(ncid%id,dimids(1),len=nspace))
    allocate(full_data(nspace))
    call nc_check(nf90_get_var(ncid%id,varid,full_data,start=[1,nt],count=[nspace,1]))
    do i=1,size(global_points)
       data(i)=full_data(global_points(i))
    end do
    reads=reads+1
    readvar=.true.
  end subroutine

  subroutine read_3d(ncid, varname, flag, data, dim1name, nt, readvar)
    class(file_desc_t), intent(inout) :: ncid
    character(len=*), intent(in) :: varname, flag, dim1name
    integer, intent(in) :: nt
    real(r8), intent(out) :: data(:,:,:)
    logical, intent(out) :: readvar
    integer :: varid,dimids(4),nspace,ntopo,ncat,i
    real(r8), allocatable :: full_data(:,:,:)
    call nc_check(nf90_inq_varid(ncid%id,varname,varid))
    call nc_check(nf90_inquire_variable(ncid%id,varid,dimids=dimids))
    call nc_check(nf90_inquire_dimension(ncid%id,dimids(1),len=nspace))
    call nc_check(nf90_inquire_dimension(ncid%id,dimids(2),len=ntopo))
    call nc_check(nf90_inquire_dimension(ncid%id,dimids(3),len=ncat))
    allocate(full_data(nspace,ntopo,ncat))
    call nc_check(nf90_get_var(ncid%id,varid,full_data,start=[1,1,1,nt],count=[nspace,ntopo,ncat,1]))
    do i=1,size(global_points)
       data(i,:,:)=full_data(global_points(i),:,:)
    end do
    reads=reads+1
    readvar=.true.
  end subroutine
end module

module dynTimeInfoMod
  implicit none
  integer, parameter :: YEAR_POSITION_START_OF_TIMESTEP = 1, YEAR_POSITION_END_OF_TIMESTEP = 2
  integer :: model_year = 1
  type time_info_type
   contains
     procedure :: set_current_year_get_year
     procedure :: is_before_time_series
     procedure :: get_time_index_lower
     procedure :: get_year
  end type
contains
  subroutine set_current_year_get_year(this, offset)
    class(time_info_type), intent(inout) :: this
    integer, intent(in) :: offset
    if (offset /= 1) error stop 'Harvest year offset changed'
  end subroutine
  logical function is_before_time_series(this)
    class(time_info_type), intent(in) :: this
    is_before_time_series = model_year < 1
  end function
  integer function get_time_index_lower(this)
    class(time_info_type), intent(in) :: this
    get_time_index_lower = min(2, max(1, model_year))
  end function
  integer function get_year(this, nt)
    class(time_info_type), intent(in) :: this
    integer, intent(in) :: nt
    get_year = nt
  end function
end module

module dynFileMod
  use dynTimeInfoMod, only : time_info_type, YEAR_POSITION_END_OF_TIMESTEP
  use ncdio_pio, only : file_desc_t, nc_check
  use netcdf
  implicit none
  type, extends(file_desc_t) :: dyn_file_type
     type(time_info_type) :: time_info
  end type
  interface dyn_file_type
     module procedure constructor
  end interface
contains
  function constructor(filename, year_position) result(this)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: year_position
    type(dyn_file_type) :: this
    if (year_position /= YEAR_POSITION_END_OF_TIMESTEP) error stop 'Harvest time convention changed'
    call nc_check(nf90_open(filename, nf90_nowrite, this%id))
  end function
end module

! INSERT_HARVEST_MODULE

program test_harvest_input
  use netcdf_test_support, only : initialize_netcdf_for_tests
  use harvest_under_test
  use decompMod
  use ncdio_pio
  use netcdf
  use dynTimeInfoMod, only : model_year
  use elm_varctl, only : use_cn, use_fates
  implicit none
  type(bounds_type) :: bounds
  character(len=32) :: arg
  integer :: npoints, ncid, dims(3), ids(num_harvest_vars), h, t, g, year
  real(r8), allocatable :: data(:,:,:)

  call initialize_netcdf_for_tests()
  call get_command_argument(1, arg)
  read(arg,*) npoints
  call get_command_argument(2, arg)
  read(arg,*) max_topounits
  call get_command_argument(3,arg)
  has_topounit=trim(arg)/="legacy"
  bounds%begg = 7
  bounds%endg = bounds%begg + npoints - 1
  global_points = [4,2,5]
  global_points = global_points(:npoints)

  allocate(data(5,max_topounits,2))
  call nc_check(nf90_create('harvest.nc', nf90_clobber, ncid))
  call nc_check(nf90_def_dim(ncid, 'gridcell', 5, dims(1)))
  if (has_topounit) call nc_check(nf90_def_dim(ncid, 'topounit', max_topounits, dims(2)))
  call nc_check(nf90_def_dim(ncid, 'time', 2, dims(3)))
  do h = 1, num_harvest_vars
     if (has_topounit) then
        call nc_check(nf90_def_var(ncid,trim(harvest_varnames(h)),nf90_double,dims,ids(h)))
     else
        call nc_check(nf90_def_var(ncid,trim(harvest_varnames(h)),nf90_double,dims([1,3]),ids(h)))
     end if
  end do
  call nc_check(nf90_enddef(ncid))
  do h = 1, num_harvest_vars
     do year = 1, 2
        do t = 1, max_topounits
           do g = 1, 5
              data(g,t,year) = expected(h,t,g,year)
           end do
        end do
     end do
     if (has_topounit) then
        call nc_check(nf90_put_var(ncid,ids(h),data))
     else
        call nc_check(nf90_put_var(ncid,ids(h),data(:,1,:)))
     end if
  end do
  call nc_check(nf90_close(ncid))

  call dynHarvest_init(bounds, 'harvest.nc')
  if (any(harvest_rates /= 0._r8)) error stop 'Rates not initialized to zero'
  if (any(lbound(harvest_rates) /= [1,1,bounds%begg])) error stop 'Public lower bounds changed'
  do h = 1, num_harvest_vars
     if (has_topounit) then
        if (any(harvest_vars(h)%get_data_shape()/=[npoints,max_topounits])) &
             error stop 'Harvest reader metadata is not spatial-first'
     else
        if (any(harvest_vars(h)%get_data_shape()/=[npoints])) error stop 'Legacy harvest rank changed'
     end if
  end do
  model_year = 0
  call dynHarvest_interp_harvest_types(bounds)
  if (do_cn_harvest .or. any(harvest_rates /= 0._r8)) error stop 'Before-series harvest enabled'
  model_year = 1
  call dynHarvest_interp_harvest_types(bounds)
  call check_rates(1)
  call dynHarvest_interp_harvest_types(bounds)
  call check_rates(1)
  if (reads /= num_harvest_vars) error stop 'Unnecessary within-year reads'
  model_year = 2
  call dynHarvest_interp_harvest_types(bounds)
  call check_rates(2)
  if (reads /= 2*num_harvest_vars) error stop 'Missing new-year reads'
  model_year = 3
  call dynHarvest_interp_harvest_types(bounds)
  call check_rates(2)
  if (reads /= 2*num_harvest_vars) error stop 'Unexpected past-series reads'
  use_cn = .false.
  use_fates = .true.
  call dynHarvest_interp_harvest_types(bounds)
  if (do_cn_harvest) error stop 'FATES CN-harvest flag enabled'
  do_cn_harvest = .true.
  call check_rates(2)
  call nc_check(nf90_close(dynHarvest_file%id))
  write(*,'(a,i0,a,i0,a)') 'PASS: ', npoints, ' gridcells x ', max_topounits, &
       ' topounits; five categories, nonunit bounds, permuted points, annual updates and FATES flag'
contains
  real(r8) function expected(h, t, g, year)
    integer, intent(in) :: h, t, g, year
    expected = real(10000*year + 1000*h + 10*t + g, r8) / 100000._r8
  end function

  subroutine check_rates(year)
    integer, intent(in) :: year
    integer :: h, t, g, local_point
    if (.not. do_cn_harvest) error stop 'CN harvest unexpectedly disabled'
    do g = bounds%begg, bounds%endg
       local_point = g - bounds%begg + 1
       do t = 1, max_topounits
          do h = 1, num_harvest_vars
             if (harvest_rates(h,t,g) /= expected(h,t,global_points(local_point),year)) then
                write(*,*) 'Wrong rate at category/topounit/gridcell:', h, t, g
                error stop 1
             end if
          end do
       end do
    end do
  end subroutine
end program
