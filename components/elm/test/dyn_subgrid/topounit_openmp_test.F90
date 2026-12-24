module fixture
  use omp_lib
  implicit none
  integer, parameter :: istsoil=1, istcrop=2, isturb_tbd=3, isturb_hd=4, isturb_md=5
  integer, parameter :: istdlak=6, istwet=7, istice=8, istice_mec=9
  type bounds_type
     integer :: begt, endt
  end type
  type topounit_type
     integer, allocatable :: topo_grc_ind(:), gridcell(:)
  end type
  type domain_type
     integer, allocatable :: glcmask(:)
  end type
  type(topounit_type) :: top_pp
  type(domain_type) :: ldomain
  logical :: create_glacier_mec_landunit = .true.
  integer, allocatable :: surface_values(:,:,:), observed(:,:), calls(:,:)
  interface set_landunit_veg_compete
     module procedure record_surface_value
  end interface
  interface set_landunit_crop_noncompete
     module procedure record_surface_value
  end interface
  interface set_landunit_urban
     module procedure record_surface_value
  end interface
  interface set_landunit_wet_ice_lake
     module procedure record_surface_value
  end interface
contains
  subroutine record_surface_value(ltype, gi, ti, topo_ind, li, ci, pi, setdata, glcmask)
    integer, intent(in) :: ltype, gi, ti
    integer, intent(inout) :: topo_ind, li, ci, pi
    logical, intent(in) :: setdata
    integer, optional, intent(in) :: glcmask
    observed(ltype,ti) = surface_values(gi,topo_ind,ltype)
    calls(ltype,ti) = calls(ltype,ti) + 1
    li = li + 1
    ci = ci + 1
    pi = pi + 1
  end subroutine

  subroutine get_clump_bounds(nc, bounds)
    integer, intent(in) :: nc
    type(bounds_type), intent(out) :: bounds
    ! One selected topounit per clump, with differing surface slots in the
    ! multi-topounit case. The full model's allocation/builders are not used.
    bounds%begt = nc
    bounds%endt = nc
  end subroutine

  subroutine run_landunit_loops(nclumps)
    integer, intent(in) :: nclumps
    integer :: nc, ti, li, ci, pi, gdc, topounit, topo_ind
    type(bounds_type) :: bounds_clump
    ! INSERT_PARALLEL_DIRECTIVE
       if (omp_get_num_threads() /= nclumps) error stop 'Test requires one clump per thread'
       nc = omp_get_thread_num() + 1
       call get_clump_bounds(nc, bounds_clump)
       ti = bounds_clump%begt - 1
       li = 0
       ci = 0
       pi = 0
       ! INSERT_LANDUNIT_LOOPS
    !$omp end parallel
  end subroutine
end module

program test_topounit_openmp
  use fixture
  implicit none
  integer :: nthreads, actual_threads, g, t, ltype, mode, i
  nthreads = omp_get_max_threads()
  actual_threads = 0
  !$omp parallel
  !$omp single
  actual_threads = omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  if (actual_threads /= nthreads) error stop 'Requested thread team unavailable'
  allocate(top_pp%topo_grc_ind(nthreads), top_pp%gridcell(nthreads), ldomain%glcmask(nthreads))
  allocate(surface_values(nthreads,nthreads,9), observed(9,nthreads), calls(9,nthreads))
  top_pp%gridcell = [(i, i=1,nthreads)]
  ldomain%glcmask = 1
  do ltype = 1, 9
     do t = 1, nthreads
        do g = 1, nthreads
           surface_values(g,t,ltype) = 10000*g + 100*t + ltype
        end do
     end do
  end do
  do mode = 1, 2
     top_pp%topo_grc_ind = 1
     if (mode == 2) top_pp%topo_grc_ind = [(i, i=1,nthreads)]
     observed = -1
     calls = 0
     call run_landunit_loops(nthreads)
     if (any(calls /= 1)) error stop 'Not all nine landunit call sites tested'
     do t = 1, nthreads
        do ltype = 1, 9
           if (observed(ltype,t) /= surface_values(t,top_pp%topo_grc_ind(t),ltype)) then
              write(*,*) 'FAIL: surface slot overwritten; threads, mode, landunit, topounit:', &
                   nthreads, mode, ltype, t
              error stop 1
           end if
        end do
     end do
  end do
  write(*,'(a,i0,a)') 'PASS: ', nthreads, ' OpenMP threads; single/multiple surface slots, all nine landunit calls'
end program
