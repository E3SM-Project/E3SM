module seeding_fixture
  use iso_fortran_env, only : real64
  implicit none
  integer, parameter :: r8=real64, npatches=6
  integer, parameter :: num_soilp_with_inactive=npatches
  character(*), parameter :: namet='topounit'
  type flux_type
     real(r8) :: dwt_seedc_to_leaf(7:36)=0._r8, dwt_seedc_to_deadstem(7:36)=0._r8
     real(r8) :: dwt_seedn_to_leaf(7:36)=0._r8, dwt_seedn_to_deadstem(7:36)=0._r8
     real(r8) :: dwt_seedn_to_npool(7:36)=0._r8
     real(r8) :: dwt_seedp_to_leaf(7:36)=0._r8, dwt_seedp_to_deadstem(7:36)=0._r8
     real(r8) :: dwt_seedp_to_ppool(7:36)=0._r8
  end type
  type(flux_type) :: veg_cf, grc_cf, top_cf, veg_nf, grc_nf, top_nf, veg_pf, grc_pf, top_pf
  type(flux_type) :: c13_veg_cf, c13_grc_cf, c13_top_cf, c14_veg_cf, c14_grc_cf, c14_top_cf
  type patch_properties
     integer :: gridcell(31:36), topounit(31:36)
  end type
  type topounit_properties
     real(r8) :: wtgcell(13:16)
  end type
  type patch_state_updater_type
     real(r8) :: dwt(31:36), growing_old_fraction(31:36), growing_new_fraction(31:36)
     real(r8) :: cwtgcell_old(1)
  end type
  type(patch_properties) :: veg_pp
  type(topounit_properties) :: top_pp
  type(patch_state_updater_type) :: updater
  integer :: filter_soilp_with_inactive(npatches)=[32,35,31,36,33,34]
  logical :: use_c13, use_c14
  real(r8), parameter :: dt=1800._r8, tol=1.e-13_r8
  ! INSERT_DECLARATIONS
contains
  subroutine endrun(message, decomp_index, elmlevel, msg)
    character(*), optional, intent(in) :: message, elmlevel, msg
    integer, optional, intent(in) :: decomp_index
    if (present(message)) print *, message
    if (present(msg)) print *, msg
    if (present(decomp_index)) print *, elmlevel, decomp_index
    error stop 1
  end subroutine

  function errMsg(file, line) result(msg)
    character(*), intent(in) :: file
    integer, intent(in) :: line
    character(512) :: msg
    write(msg,'(a,a,i0)') file, ':', line
  end function

  ! INSERT_PATCH_UPDATER

  subroutine accumulate()
    integer :: fp, p, g, t
    real(r8) :: seed_area_scale
    logical :: has_seeding
    ! INSERT_SEEDING_LOOP
  end subroutine

  subroutine run_case(single_topounits, isotope13, isotope14, bad_case)
    logical, intent(in) :: single_topounits, isotope13, isotope14
    character(*), intent(in) :: bad_case
    integer :: fp, p
    real(r8) :: state
    use_c13=isotope13
    use_c14=isotope14
    top_pp%wtgcell=[.2_r8,.8_r8,1._r8,0._r8]
    veg_pp%gridcell=[7,7,7,7,8,7]
    veg_pp%topounit=[13,13,14,14,15,16]
    if (single_topounits) then
       top_pp%wtgcell=[1._r8,0._r8,1._r8,0._r8]
       veg_pp%topounit(31:34)=13
    end if
    updater%dwt=[.02_r8,.03_r8,.08_r8,-.01_r8,.1_r8,0._r8]
    updater%growing_old_fraction=0._r8
    updater%growing_new_fraction=1._r8
    updater%cwtgcell_old=1._r8
    ! INSERT_INITIALIZATION
    if (bad_case == 'zero-area-seeding') dwt_leafc_seed(4)=1._r8
    if (bad_case == 'zero-area-isotope-seeding') then
       dwt_leafc_seed=0._r8
       dwt_deadstemc_seed=0._r8
       dwt_leafn_seed=0._r8
       dwt_deadstemn_seed=0._r8
       dwt_npool_seed=0._r8
       dwt_leafp_seed=0._r8
       dwt_deadstemp_seed=0._r8
       dwt_ppool_seed=0._r8
       dwt_leafc13_seed(4)=1._r8
    end if
    call accumulate()
    if (len_trim(bad_case) > 0) error stop 'Invalid seeding unexpectedly accepted'
    ! INSERT_CHECKS
  end subroutine

  subroutine check_flux(veg, grc, top, seed, label)
    real(r8), intent(in) :: veg(7:36), grc(7:36), top(7:36), seed(npatches)
    character(*), intent(in) :: label
    real(r8) :: expected_top(13:16), expected_grc(7:8), density, top_seed_pool, grc_seed_pool
    integer :: fp, p, t, g
    expected_top=0._r8
    expected_grc=0._r8
    do fp=1,npatches
       p=filter_soilp_with_inactive(fp)
       t=veg_pp%topounit(p)
       g=veg_pp%gridcell(p)
       density=seed(fp)/dt
       call close(veg(p),density,label//' patch')
       expected_grc(g)=expected_grc(g)+density
       if (top_pp%wtgcell(t) > 0._r8) expected_top(t)=expected_top(t)+density/top_pp%wtgcell(t)
    end do
    do t=13,16
       call close(top(t),expected_top(t),label//' topounit')
    end do
    do g=7,8
       call close(grc(g),expected_grc(g),label//' gridcell')
    end do
    call close(sum(top(13:14)*top_pp%wtgcell(13:14)),grc(7),label//' weighted aggregation')
    call close(top(15),grc(8),label//' single-topounit equivalence')
    ! Seed pools are debited by flux * dt in the state-update routines.
    top_seed_pool=-sum(top(13:14)*dt*top_pp%wtgcell(13:14))
    grc_seed_pool=-grc(7)*dt
    call close(top_seed_pool,grc_seed_pool,label//' integrated pool debit')
  end subroutine

  subroutine close(actual, expected, label)
    real(r8), intent(in) :: actual, expected
    character(*), intent(in) :: label
    if (abs(actual-expected)>tol*max(1._r8,abs(expected))) then
       print *, 'FAIL: ',label,' actual/expected:',actual,expected
       error stop 1
    end if
  end subroutine
end module

program test_seeding
  use seeding_fixture
  implicit none
  character(64) :: arg
  call get_command_argument(1,arg)
  if (len_trim(arg)>0) then
     call run_case(.false.,.true.,.true.,trim(arg))
  else
     call run_case(.false.,.false.,.false.,'')
     print *, 'PASS: unequal-area topounits; C/N/P, zero area, inactive/shrinking patches'
     call run_case(.true.,.false.,.false.,'')
     print *, 'PASS: grid-based seeding bookkeeping'
     call run_case(.false.,.true.,.false.,'')
     call run_case(.false.,.false.,.true.,'')
     call run_case(.false.,.true.,.true.,'')
     print *, 'PASS: distinct C13/C14 and nutrient sources, isotope flags, weighted mass and seed-pool debit'
  end if
end program
