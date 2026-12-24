module elm_varcon
  character(*), parameter :: nameg='gridcell'
end module
module test_support
  use iso_fortran_env, only : r8=>real64
  implicit none
  character(4) :: precip_downscaling_method='FNM'
  integer, parameter :: iulog=6
  type grid_properties
     integer :: topi(7:7)=21,topf(7:7)=22
  end type
  type top_properties
     real(r8) :: wtgcell(21:24),elevation(21:24)
  end type
  type top_fluxes
     real(r8) :: rain(21:24),snow(21:24)
  end type
  type top_state
     real(r8) :: tbot(21:24)
  end type
  type(grid_properties) :: grc_pp
  type(top_properties) :: top_pp
  type(top_fluxes) :: top_af
  type(top_state) :: top_as
contains
  subroutine endrun(msg,decomp_index,elmlevel)
    character(*), intent(in) :: msg,elmlevel
    integer, intent(in) :: decomp_index
    print *,trim(msg),' gridcell=',decomp_index
    stop 1
  end subroutine
  subroutine check(condition,message)
    logical, intent(in) :: condition
    character(*), intent(in) :: message
    if (.not.condition) then
       print *, 'FAIL: ',message
       stop 2
    end if
  end subroutine
  subroutine check_conservation(g,rain,snow,separate)
    integer, intent(in) :: g
    real(r8), intent(in) :: rain,snow
    logical, intent(in) :: separate
    integer :: b,e
    real(r8) :: total,rt,st,tol
    b=grc_pp%topi(g)
    e=grc_pp%topf(g)
    total=sum(top_pp%wtgcell(b:e))
    rt=sum(top_pp%wtgcell(b:e)*top_af%rain(b:e))/total
    st=sum(top_pp%wtgcell(b:e)*top_af%snow(b:e))/total
    tol=64*epsilon(1._r8)*max(rain+snow,tiny(1._r8))
    if (separate) then
       call check(abs(rt-rain)<=tol,'Area-weighted rain not conserved')
       call check(abs(st-snow)<=tol,'Area-weighted snow not conserved')
    else
       call check(abs(rt+st-rain-snow)<=tol,'Total precipitation not conserved after partitioning')
    end if
    call check(all(top_af%rain(b:e)>=0._r8).and.all(top_af%snow(b:e)>=0._r8), &
         'Negative precipitation in supported test case')
  end subroutine
end module
! INSERT_MODULES
program test_fnm_precipitation
  use ieee_arithmetic
  use test_support
  use active_under_test
  use legacy_under_test, only : test_downscale_grd_to_topounit
  implicit none
  character(32) :: mode
  real(r8) :: dr(4),ds(4),mx,grdel,rain,snow,u,old_mean
  integer :: path,scenario,n,method
  call get_command_argument(1,mode)
  top_pp%wtgcell=[.2_r8,.8_r8,0._r8,0._r8]
  dr=[-.8_r8,.2_r8,0._r8,0._r8]
  ds=dr/2
  if (len_trim(mode)>0) then
     select case(trim(mode))
     case('negative_weight')
        top_pp%wtgcell(21)=-.2_r8
     case('zero_weights')
        top_pp%wtgcell=0._r8
     case('bad_sum')
        top_pp%wtgcell(21)=.3_r8
     case('nan_weight')
        top_pp%wtgcell(21)=ieee_value(0._r8,ieee_quiet_nan)
     case('nan_increment')
        dr(1)=ieee_value(0._r8,ieee_quiet_nan)
     case('bad_size')
        call conserve_fnm_precipitation(7,1._r8,.5_r8,dr,ds)
        stop 2
     case('ermm_negative_weight')
        top_pp%wtgcell(21)=-.2_r8
        top_af%rain(21:22)=[.5_r8,1.5_r8]
        top_af%snow(21:22)=[.2_r8,.8_r8]
        call conserve_ermm_precipitation(7,1._r8,.5_r8)
        stop 2
     case('ermm_bad_sum')
        top_pp%wtgcell(21)=.3_r8
        top_af%rain(21:22)=[.5_r8,1.5_r8]
        top_af%snow(21:22)=[.2_r8,.8_r8]
        call conserve_ermm_precipitation(7,1._r8,.5_r8)
        stop 2
     case('ermm_nan_weight')
        top_pp%wtgcell(21)=ieee_value(0._r8,ieee_quiet_nan)
        top_af%rain(21:22)=[.5_r8,1.5_r8]
        top_af%snow(21:22)=[.2_r8,.8_r8]
        call conserve_ermm_precipitation(7,1._r8,.5_r8)
        stop 2
     case('ermm_nan_flux')
        top_af%rain(21)=ieee_value(0._r8,ieee_quiet_nan)
        top_af%rain(22)=1._r8
        top_af%snow(21:22)=[.2_r8,.8_r8]
        call conserve_ermm_precipitation(7,1._r8,.5_r8)
        stop 2
     case('ermm_nan_grid')
        top_af%rain(21:22)=[.5_r8,1.5_r8]
        top_af%snow(21:22)=[.2_r8,.8_r8]
        call conserve_ermm_precipitation(7,ieee_value(0._r8,ieee_quiet_nan),.5_r8)
        stop 2
     end select
     call conserve_fnm_precipitation(7,1._r8,.5_r8,dr(1:2),ds(1:2))
     stop 2
  end if
  ! Original arithmetic correction: rain=[.5,1.5], weighted mean=1.3, not 1.
  old_mean=.2_r8*.5_r8+.8_r8*1.5_r8
  call check(abs(old_mean-1.3_r8)<1.e-14_r8,'Old-error reproducer wrong')
  call conserve_fnm_precipitation(7,1._r8,.5_r8,dr(1:2),ds(1:2))
  call check(abs(top_af%rain(21)-.2_r8)<1.e-14_r8.and.abs(top_af%rain(22)-1.2_r8)<1.e-14_r8, &
       'Wrong unequal-area correction')
  call check_conservation(7,1._r8,.5_r8,.true.)
  print *, 'PASS: original 30 percent rain excess corrected for 20/80 percent topounits'

  top_pp%wtgcell(21:22)=[.2_r8,.8_r8]
  dr(1:2)=[-5._r8,5._r8]
  ds(1:2)=[-2.5_r8,2.5_r8]
  call conserve_fnm_precipitation(7,.1_r8,.05_r8,dr(1:2),ds(1:2))
  call check_conservation(7,.1_r8,.05_r8,.true.)
  call check(all(top_af%rain(21:22)>=0._r8).and.all(top_af%snow(21:22)>=0._r8), &
       'FNM positivity limiter allowed negative precipitation')
  call check(abs(top_af%rain(21)-0._r8)<1.e-14_r8.and. &
       abs(top_af%rain(22)-.125_r8)<1.e-14_r8,'FNM rain anomaly was not minimally limited')
  call check(abs(top_af%snow(21)-0._r8)<1.e-14_r8.and. &
       abs(top_af%snow(22)-.0625_r8)<1.e-14_r8,'FNM snow anomaly was not minimally limited')
  print *, 'PASS: FNM conservation with minimal nonnegative limiting'

  top_pp%wtgcell=[.2_r8,.8_r8,0._r8,0._r8]
  top_af%rain=[.6_r8,1.3_r8,99._r8,99._r8]
  top_af%snow=[.1_r8,.3_r8,99._r8,99._r8]
  grc_pp%topf(7)=23
  call conserve_ermm_precipitation(7,1._r8,.2_r8)
  call check_conservation(7,1._r8,.2_r8,.true.)
  call check(abs(top_af%rain(21)-.44_r8)<1.e-14_r8.and.abs(top_af%rain(22)-1.14_r8)<1.e-14_r8, &
       'Wrong unequal-area ERMM rain correction')
  call check(abs(top_af%snow(21)-.04_r8)<1.e-14_r8.and.abs(top_af%snow(22)-.24_r8)<1.e-14_r8, &
       'Wrong unequal-area ERMM snow correction')
  call check(top_af%rain(23)==1._r8.and.top_af%snow(23)==.2_r8,'ERMM zero-area slot not initialized')

  top_pp%wtgcell(21:22)=.5_r8
  top_af%rain(21:22)=[0._r8,2._r8]
  top_af%snow(21:22)=[.1_r8,.3_r8]
  call conserve_ermm_precipitation(7,.1_r8,.2_r8)
  call check_conservation(7,.1_r8,.2_r8,.true.)
  call check(all(top_af%rain(21:22)>=0._r8),'ERMM positivity limiter allowed negative rain')
  print *, 'PASS: ERMM unequal-area conservation and nonnegative limiting'

  do method=1,2
     if (method==1) then
        precip_downscaling_method='FNM'
     else
        precip_downscaling_method='ERMM'
     end if
     do path=1,3
        do scenario=1,12
        grc_pp%topf(7)=22
        top_pp%wtgcell=[.2_r8,.8_r8,0._r8,0._r8]
        top_pp%elevation=[0._r8,1000._r8,800._r8,400._r8]
        mx=1000._r8
        grdel=800._r8
        rain=1.e-4_r8
        snow=2.e-4_r8
        u=-1._r8
        top_as%tbot=[273._r8,274._r8,275.4_r8,280._r8]
        select case(scenario)
        case(2)
           top_pp%wtgcell(21:22)=.5_r8
           grdel=500._r8
        case(3)
           grc_pp%topf(7)=21
           top_pp%wtgcell(21)=1._r8
        case(4)
           grc_pp%topf(7)=24
           top_pp%wtgcell=[.1_r8,.6_r8,0._r8,.3_r8]
        case(5)
           mx=0._r8
        case(6)
           rain=0._r8
        case(7)
           snow=0._r8
        case(8)
           rain=0._r8
           snow=0._r8
        case(9)
           u=100._r8
        case(10)
           mx=-1000._r8
           grdel=-1400._r8
           top_pp%elevation=[-1800._r8,-1000._r8,-1200._r8,-1300._r8]
        case(11)
           top_pp%wtgcell(21:22)=.5_r8
           grdel=500._r8
           u=100._r8
        case(12)
           mx=100._r8
           grdel=500._r8
        end select
        select case(path)
        case(1)
           call test_downscale_atm_forcing_to_topounit(7,mx,u,grdel,rain,snow)
        case(2)
           call test_downscale_atm_forcing_to_topounit_cpl_bypass(7,mx,u,grdel,rain,snow)
        case(3)
           call test_downscale_grd_to_topounit(7,mx,u,grdel,rain,snow)
        end select
        print *, 'PASS: method=',trim(precip_downscaling_method),' path=',path,' scenario=',scenario
        end do
     end do
  end do
  ! A zero-area slot must not contaminate the correction with its missing increment.
  grc_pp%topf(7)=23
  top_pp%wtgcell=[.2_r8,.8_r8,0._r8,0._r8]
  dr(3)=ieee_value(0._r8,ieee_quiet_nan)
  ds(3)=dr(3)
  call conserve_fnm_precipitation(7,1._r8,.5_r8,dr(1:3),ds(1:3))
  call check_conservation(7,1._r8,.5_r8,.true.)
  call check(top_af%rain(23)==1._r8.and.top_af%snow(23)==.5_r8,'Zero-area slot not initialized')
  print *, 'PASS: zero-area missing increments excluded'
end program
