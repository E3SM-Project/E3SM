module PhenologyMod
  !-----------------------------------------------------------------------
  ! !MODULE: PhenologyMod.F90
  !
  ! !DESCRIPTION:
  ! Module holding routines used in phenology model for coupled carbon
  ! nitrogen code.

  !!Adding phosphorus -X.YANG
  !
  ! !USES:
  use shr_kind_mod        , only : r8 => shr_kind_r8
  use shr_log_mod         , only : errMsg => shr_log_errMsg
  use shr_sys_mod         , only : shr_sys_flush
  use decompMod           , only : bounds_type
  use elm_varpar          , only : numpft
  use elm_varctl          , only : iulog
  use elm_varcon          , only : tfrz
  use elm_varcon          , only : secspday
  use abortutils          , only : endrun
  use CanopyStateType     , only : canopystate_type
  use CNStateType         , only : cnstate_type
  use CropType            , only : crop_type
  use VegetationPropertiesType      , only : veg_vp
  use SoilStateType       , only : soilstate_type
  use atm2lndType         , only : atm2lnd_type
  use elm_varctl          , only : nu_com
  use elm_varctl          , only : use_cropman
  use ColumnType          , only : col_pp
  use ColumnDataType      , only : col_es, col_ws, col_cf, col_nf, col_pf
  use TopounitDataType    , only : top_af, top_as
  use GridcellType        , only : grc_pp
  use VegetationType      , only : veg_pp
  use VegetationDataType  , only : veg_es, veg_ef, veg_cs, veg_cf, veg_ns, veg_nf
  use VegetationDataType  , only : veg_ps, veg_pf
  use CNCarbonStateType   , only : carbonstate_type
  use CNCarbonFluxType    , only : carbonflux_type
  use CNNitrogenStateType , only : nitrogenstate_type
  use CNNitrogenFluxType  , only : nitrogenflux_type
  use PhosphorusStateType , only : phosphorusstate_type
  use PhosphorusFluxType  , only : phosphorusflux_type
  use SolarAbsorbedType   , only : solarabs_type
  !!!Added for gpu timing info
  use timeinfoMod

  !
  implicit none
  save
  private
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: PhenologyInit      ! Initialization
  public :: Phenology          ! Update
  public :: readPhenolParams   !
  public :: CNLitterToColumn
  !
  ! !PRIVATE DATA MEMBERS:
  type, private :: PnenolParamsType
     real(r8), pointer :: crit_dayl        => null() ! critical day length for senescence
                                                     ! from Biome-BGC, v4.1.2
     real(r8), pointer :: crit_dayl_stress => null() ! critical day length for senescence (stress)
     real(r8), pointer :: cumprec_onset    => null() ! 10-day cumulative precipitation threshold for onset
     real(r8), pointer :: ndays_on         => null() ! number of days to complete leaf onset
     real(r8), pointer :: ndays_off        => null() ! number of days to complete leaf offset
     real(r8), pointer :: fstor2tran       => null() ! fraction of storage to move to transfer for each onset
     real(r8), pointer :: crit_onset_fdd   => null() ! critical number of freezing days to set gdd counter
     real(r8), pointer :: crit_onset_swi   => null() ! critical number of days > soilpsi_on for onset
     real(r8), pointer :: soilpsi_on       => null() ! critical soil water potential for leaf onset
     real(r8), pointer :: crit_offset_fdd  => null() ! critical number of freezing days to initiate offset
     real(r8), pointer :: crit_offset_swi  => null() ! critical number of water stress days to initiate offset
     real(r8), pointer :: soilpsi_off      => null() ! critical soil water potential for leaf offset
     real(r8), pointer :: lwtop            => null() ! live wood turnover proportion (annual fraction)
  end type PnenolParamsType

  ! PhenolParamsInst is populated in readPhenolParams
  type(PnenolParamsType), public ::  PhenolParamsInst
  !$acc declare create(PhenolParamsInst)

  !real(r8) :: dt                            ! radiation time step delta t (seconds)
  real(r8) :: fracday                       ! dtime as a fraction of day
  real(r8) :: crit_onset_fdd                ! critical number of freezing days
  real(r8) :: crit_onset_swi                ! water stress days for offset trigger
  real(r8) :: soilpsi_on                    ! water potential for onset trigger (MPa)
  real(r8) :: crit_offset_fdd               ! critical number of freezing degree days to trigger offset
  real(r8) :: crit_offset_swi               ! water stress days for offset trigger
  real(r8) :: soilpsi_off                   ! water potential for offset trigger (MPa)
  real(r8) :: lwtop                         ! live wood turnover proportion (annual fraction)
  !$acc declare create(fracday         )
  !$acc declare create(crit_dayl       )
  !$acc declare create(crit_dayl_stress)
  !$acc declare create(cumprec_onset   )
  !$acc declare create(ndays_on        )
  !$acc declare create(ndays_off       )
  !$acc declare create(fstor2tran      )
  !$acc declare create(crit_onset_fdd  )
  !$acc declare create(crit_onset_swi  )
  !$acc declare create(soilpsi_on      )
  !$acc declare create(crit_offset_fdd )
  !$acc declare create(crit_offset_swi )
  !$acc declare create(soilpsi_off     )
  !$acc declare create(lwtop           )
  ! CropPhenology variables and constants
  real(r8) :: p1d, p1v                      ! photoperiod factor constants for crop vernalization
  real(r8) :: hti                           ! cold hardening index threshold for vernalization
  real(r8) :: tbase                         ! base temperature for vernalization
  !$acc declare create(p1d, p1v)
  !$acc declare create(hti     )
  !$acc declare create(tbase   )
  integer, parameter :: NOT_Planted   = 999 ! If not planted   yet in year
  integer, parameter :: NOT_Harvested = 999 ! If not harvested yet in year
  integer, parameter :: NOT_Tilled    = 999 ! If not tilled yet in year
  integer, parameter :: inNH          = 1      ! Northern Hemisphere
  integer, parameter :: inSH          = 2      ! Southern Hemisphere
  !$acc declare copyin(NOT_Planted  )
  !$acc declare copyin(NOT_Harvested)
  !$acc declare copyin(inNH         )
  !$acc declare copyin(inSH         )
  integer, pointer     :: inhemi(:)           ! Hemisphere that pft is in
  integer, allocatable :: minplantjday(:,:) ! minimum planting julian day
  integer, allocatable :: maxplantjday(:,:) ! maximum planting julian day
  integer              :: jdayyrstart(inSH) ! julian day of start of year

  real(r8),parameter :: secspqtrday = secspday / 4._r8  ! seconds per quarter day
  !$acc declare create(inhemi        )
  !$acc declare create(minplantjday)
  !$acc declare create(maxplantjday)
  !$acc declare create(jdayyrstart)
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  subroutine readPhenolParams ( ncid )
    !
    ! !DESCRIPTION:
    !
    ! !USES:
    use ncdio_pio    , only: file_desc_t,ncd_io
    use elm_varcon   , only: secspday

    ! !ARGUMENTS:
    implicit none
    type(file_desc_t),intent(inout) :: ncid   ! pio netCDF file id
    !
    ! !LOCAL VARIABLES:
    character(len=32)  :: subname = 'CNPhenolParamsType'
    character(len=100) :: errCode = '-Error reading in parameters file:'
    logical            :: readv ! has variable been read in or not
    real(r8)           :: tempr ! temporary to read in parameter
    character(len=100) :: tString ! temp. var for reading
    !-----------------------------------------------------------------------

     allocate(PhenolParamsInst%crit_dayl       )
     allocate(PhenolParamsInst%crit_dayl_stress)
     allocate(PhenolParamsInst%cumprec_onset   )
     allocate(PhenolParamsInst%ndays_on        )
     allocate(PhenolParamsInst%ndays_off       )
     allocate(PhenolParamsInst%fstor2tran      )
     allocate(PhenolParamsInst%crit_onset_fdd  )
     allocate(PhenolParamsInst%crit_onset_swi  )
     allocate(PhenolParamsInst%soilpsi_on      )
     allocate(PhenolParamsInst%crit_offset_fdd )
     allocate(PhenolParamsInst%crit_offset_swi )
     allocate(PhenolParamsInst%soilpsi_off     )
     allocate(PhenolParamsInst%lwtop           )
    !
    ! read in parameters
    !
    tString='crit_dayl'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%crit_dayl=tempr


    if (nu_com .ne. 'RD') then
       PhenolParamsInst%crit_dayl_stress = secspqtrday    !needed for BFB test
    else
       tString='crit_dayl_stress'
       call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
       if ( .not. readv ) then
          PhenolParamsInst%crit_dayl_stress = secspqtrday
       else
          PhenolParamsInst%crit_dayl_stress = tempr
       end if
    end if

    tString='cumprec_onset'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) then
       PhenolParamsInst%cumprec_onset = 0._r8 !call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    else
       PhenolParamsInst%cumprec_onset=tempr
    end if

    tString='ndays_on'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%ndays_on=tempr

    tString='ndays_off'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%ndays_off=tempr

    tString='fstor2tran'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%fstor2tran=tempr

    tString='crit_onset_fdd'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%crit_onset_fdd=tempr

    tString='crit_onset_swi'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%crit_onset_swi=tempr

    tString='soilpsi_on'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%soilpsi_on=tempr

    tString='crit_offset_fdd'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%crit_offset_fdd=tempr

    tString='crit_offset_swi'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%crit_offset_swi=tempr

    tString='soilpsi_off'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%soilpsi_off=tempr

    tString='lwtop_ann'
    call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
    if ( .not. readv ) call endrun( msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
    PhenolParamsInst%lwtop=tempr

     !!!!========== Update to device ========= !!!
     !$acc update device(PhenolParamsInst%crit_dayl, &
     !$acc PhenolParamsInst%crit_dayl_stress, &
     !$acc PhenolParamsInst%cumprec_onset   , &
     !$acc PhenolParamsInst%ndays_on        , &
     !$acc PhenolParamsInst%ndays_off       , &
     !$acc PhenolParamsInst%fstor2tran      , &
     !$acc PhenolParamsInst%crit_onset_fdd  , &
     !$acc PhenolParamsInst%crit_onset_swi  , &
     !$acc PhenolParamsInst%soilpsi_on      , &
     !$acc PhenolParamsInst%crit_offset_fdd , &
     !$acc PhenolParamsInst%crit_offset_swi , &
     !$acc PhenolParamsInst%soilpsi_off     , &
     !$acc PhenolParamsInst%lwtop           )

  end subroutine readPhenolParams

  !-----------------------------------------------------------------------
  subroutine Phenology (num_soilc, filter_soilc, num_soilp, filter_soilp, &
       num_pcropp, filter_pcropp, num_ppercropp, filter_ppercropp, doalb, atm2lnd_vars, &
       crop_vars, canopystate_vars, soilstate_vars, &
       cnstate_vars, solarabs_vars)
    !
    ! !DESCRIPTION:
    ! Dynamic phenology routine for coupled carbon-nitrogen code (CN)
    ! 1. grass phenology
    !
    ! !ARGUMENTS:
      !$acc routine seq
    integer                  , intent(in)    :: num_soilc       ! number of soil columns in filter
    integer                  , intent(in)    :: filter_soilc(:) ! filter for soil columns
    integer                  , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                  , intent(in)    :: filter_soilp(:) ! filter for soil patches
    integer                  , intent(in)    :: num_pcropp      ! number of prog. crop patches in filter
    integer                  , intent(in)    :: filter_pcropp(:)! filter for prognostic crop patches
    integer                  , intent(in)    :: num_ppercropp   ! number of prog perennial crop patches in filter
    integer                  , intent(in)    :: filter_ppercropp(:) ! filter for prognostic perennial crop patches
    logical                  , intent(in)    :: doalb           ! true if time for sfc albedo calc
    type(atm2lnd_type)       , intent(in)    :: atm2lnd_vars
    type(crop_type)          , intent(inout) :: crop_vars
    type(canopystate_type)   , intent(in)    :: canopystate_vars
    type(soilstate_type)     , intent(in)    :: soilstate_vars
    type(cnstate_type)       , intent(inout) :: cnstate_vars
    type(solarabs_type)      , intent(in)    :: solarabs_vars
    !-----------------------------------------------------------------------

    ! each of the following phenology type routines includes a filter
    ! to operate only on the relevant patches

    call PhenologyClimate(num_soilp, filter_soilp, num_pcropp, filter_pcropp, &
         cnstate_vars, crop_vars)

    call CNEvergreenPhenology(num_soilp, filter_soilp, &
         cnstate_vars)

    call CNSeasonDecidPhenology(num_soilp, filter_soilp, cnstate_vars)

    call CNStressDecidPhenology(num_soilp, filter_soilp,   &
         soilstate_vars, atm2lnd_vars, cnstate_vars &
         )

   if (num_pcropp > 0 ) then
       call CropPlantDate(num_soilp, filter_soilp, num_pcropp, filter_pcropp,&
            cnstate_vars, crop_vars, solarabs_vars)
   end if

    if (doalb .and. num_pcropp > 0 ) then
       call CropPhenology(num_pcropp, filter_pcropp, &
            crop_vars, canopystate_vars, cnstate_vars &
            )
    end if

    if (doalb .and. num_ppercropp > 0 ) then
       call PerennialCropPhenology(num_ppercropp, filter_ppercropp, &
            crop_vars, cnstate_vars)
    end if

    ! the same onset and offset routines are called regardless of
    ! phenology type - they depend only on onset_flag, offset_flag, bglfr, and bgtr

    call CNOnsetGrowth(num_soilp, filter_soilp, &
         cnstate_vars)

   if (num_pcropp > 0 ) then
      call CNCropHarvest(num_pcropp, filter_pcropp, &
           num_soilc, filter_soilc, crop_vars, &
           cnstate_vars)
   end if

   if (num_ppercropp > 0 ) then
      call CNPerennialCropHarvest(num_ppercropp, filter_ppercropp, &
           num_soilc, filter_soilc, crop_vars, cnstate_vars)
   end if

    if (num_pcropp > 0 .or. num_ppercropp > 0) then
      call CNCropHarvestPftToColumn(num_soilc, filter_soilc,cnstate_vars)
    end if

    call CNOffsetLitterfall(num_soilp, filter_soilp, &
         cnstate_vars)

    call CNBackgroundLitterfall(num_soilp, filter_soilp, &
         cnstate_vars)

    call CNLivewoodTurnover(num_soilp, filter_soilp)

    ! gather all patch-level litterfall fluxes to the column for litter C and N inputs

  end subroutine Phenology

  !-----------------------------------------------------------------------
  subroutine PhenologyInit(bounds)
    !
    ! !DESCRIPTION:
    ! Initialization of Phenology. Must be called after time-manager is
    ! initialized, and after ecophyscon file is read in.
    !
    ! !USES:
    use elm_time_manager, only: get_step_size
    use elm_varpar      , only: crop_prog
    use elm_varcon      , only: secspday
    !
    ! !ARGUMENTS:
    implicit none
    type(bounds_type), intent(in) :: bounds
    real(r8) :: dt
    !------------------------------------------------------------------------

    !
    ! Get time-step and what fraction of a day it is
    !
    dt      = real( get_step_size(), r8 )
    fracday = dt/secspday

    ! -----------------------------------------
    ! Constants for CNStressDecidPhenology
    ! -----------------------------------------

    ! critical onset gdd now being calculated as a function of annual
    ! average 2m temp.
    ! crit_onset_gdd = 150.0 ! c3 grass value
    ! crit_onset_gdd = 1000.0   ! c4 grass value
    crit_onset_fdd=PhenolParamsInst%crit_onset_fdd
    crit_onset_swi=PhenolParamsInst%crit_onset_swi
    soilpsi_on=PhenolParamsInst%soilpsi_on
    crit_onset_fdd=PhenolParamsInst%crit_onset_fdd

    ! offset parameters
    crit_offset_fdd=PhenolParamsInst%crit_offset_fdd
    crit_offset_swi=PhenolParamsInst%crit_offset_swi
    soilpsi_off=PhenolParamsInst%soilpsi_off

    ! -----------------------------------------
    ! Constants for CNLivewoodTurnover
    ! -----------------------------------------

    ! set the global parameter for livewood turnover rate
    ! define as an annual fraction (0.7), and convert to fraction per second
    lwtop=PhenolParamsInst%lwtop/31536000.0_r8 !annual fraction converted to per second

    ! -----------------------------------------
    ! Call any subroutine specific initialization routines
    ! -----------------------------------------

    if ( crop_prog ) call CropPhenologyInit(bounds)

    !$acc update device(&
    !$acc   fracday         &
    !$acc  , crit_dayl       &
    !$acc  , crit_dayl_stress&
    !$acc  , cumprec_onset   &
    !$acc  , ndays_on        &
    !$acc  , ndays_off       &
    !$acc  , fstor2tran      &
    !$acc  , crit_onset_fdd  &
    !$acc  , crit_onset_swi  &
    !$acc  , soilpsi_on      &
    !$acc  , crit_offset_fdd &
    !$acc  , crit_offset_swi &
    !$acc  , soilpsi_off     &
    !$acc  , lwtop           &
    !$acc  , p1d, p1v       &
    !$acc  , hti   &
    !$acc  , tbase &
    !$acc  , inhemi       &
    !$acc  , minplantjday &
    !$acc  , maxplantjday &
    !$acc  , jdayyrstart )

  end subroutine PhenologyInit

  !-----------------------------------------------------------------------
  subroutine PhenologyClimate (num_soilp, filter_soilp, num_pcropp, filter_pcropp, &
          cnstate_vars, crop_vars)
    !
    ! !DESCRIPTION:
    ! For coupled carbon-nitrogen code (CN).
    !
    ! !USES:
    use timeinfoMod
    !
    ! !ARGUMENTS:
      !$acc routine seq
    integer                , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                , intent(in)    :: filter_soilp(:) ! filter for soil patches
    integer                , intent(in)    :: num_pcropp      ! number of prognostic crops in filter
    integer                , intent(in)    :: filter_pcropp(:)! filter for prognostic crop patches
    type(cnstate_type)     , intent(inout) :: cnstate_vars
    type(crop_type)        , intent(inout) :: crop_vars

    !
    ! !LOCAL VARIABLES:
    integer :: p                    ! indices
    integer :: fp                   ! lake filter pft index
    real(r8):: dayspyr              ! days per year (days)
    integer kyr                     ! current year
    integer kmo                     !         month of year  (1, ..., 12)
    integer kda                     !         day of month   (1, ..., 31)
    integer mcsec                   !         seconds of day (0, ..., seconds/day)
    real(r8), parameter :: yravg   = 20.0_r8      ! length of years to average for gdd
    real(r8), parameter :: yravgm1 = yravg-1.0_r8 ! minus 1 of above
    real(r8) :: dt
    !-----------------------------------------------------------------------

    associate(                                                  &
        !NEW TO MASTER
         nyrs_crop_active => crop_vars%nyrs_crop_active_patch,   & ! InOut:  [integer (:)  ]  number of years this crop patch has been active
         t_ref2m        => veg_es%t_ref2m     , & ! Input:  [real(r8) (:) ]  2m air temperature (K)
         gdd0           => veg_es%gdd0        , & ! Output: [real(r8) (:) ]  growing deg. days base 0 deg C (ddays)
         gdd8           => veg_es%gdd8        , & ! Output: [real(r8) (:) ]     "     "    "    "   8  "  "    "
         gdd10          => veg_es%gdd10       , & ! Output: [real(r8) (:) ]     "     "    "    "  10  "  "    "
         gdd020         => veg_es%gdd020      , & ! Output: [real(r8) (:) ]  20-yr mean of gdd0 (ddays)
         gdd820         => veg_es%gdd820      , & ! Output: [real(r8) (:) ]  20-yr mean of gdd8 (ddays)
         gdd1020        => veg_es%gdd1020     , & ! Output: [real(r8) (:) ]  20-yr mean of gdd10 (ddays)

         tempavg_t2m    => cnstate_vars%tempavg_t2m_patch       & ! Output: [real(r8) (:) ]  temp. avg 2m air temperature (K)
         )

      ! set time steps
      dt = dtime_mod
      dayspyr = dayspyr_mod
      !time info only used if num_pcropp > 1
      kyr = year_curr
      kda = day_curr
      kmo = mon_curr
      mcsec = secs_curr

      do fp = 1,num_soilp
         p = filter_soilp(fp)
         tempavg_t2m(p) = tempavg_t2m(p) + t_ref2m(p) * (fracday/dayspyr)
      end do

      !
      ! The following crop related steps are done here rather than CropPhenology
      ! so that they will be completed each time-step rather than with doalb.
      !
      ! The following lines come from ibis's climate.f + stats.f
      ! gdd SUMMATIONS ARE RELATIVE TO THE PLANTING DATE (see subr. updateAccFlds)


      do fp = 1,num_pcropp
         p = filter_pcropp(fp)
         if (kmo == 1 .and. kda == 1 .and. nyrs_crop_active(p) == 0) then ! YR 1:
            gdd020(p)  = 0._r8                             ! set gdd..20 variables to 0
            gdd820(p)  = 0._r8                             ! and crops will not be planted
            gdd1020(p) = 0._r8
         end if
         if (kmo == 1 .and. kda == 1 .and. mcsec == 0) then        ! <-- END of EVERY YR:
            if (nyrs_crop_active(p)  == 1) then                    ! <-- END of YR 1
               gdd020(p)  = gdd0(p)                                ! <-- END of YR 1
               gdd820(p)  = gdd8(p)                                ! <-- END of YR 1
               gdd1020(p) = gdd10(p)                               ! <-- END of YR 1
            end if                                                 ! <-- END of YR 1
            gdd020(p)  = (yravgm1* gdd020(p)  + gdd0(p))  / yravg  ! gdd..20 must be long term avgs
            gdd820(p)  = (yravgm1* gdd820(p)  + gdd8(p))  / yravg  ! so ignore results for yrs 1 & 2
            gdd1020(p) = (yravgm1* gdd1020(p) + gdd10(p)) / yravg
         end if
      end do

    end associate

  end subroutine PhenologyClimate

  !-----------------------------------------------------------------------
  subroutine CNEvergreenPhenology (num_soilp, filter_soilp , &
       cnstate_vars)
    !
    ! !DESCRIPTION:
    ! For coupled carbon-nitrogen code (CN).
    !
    ! !USES:
    !$acc routine seq
    use elm_varcon       , only : secspday
    !
    ! !ARGUMENTS:
    integer           , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer           , intent(in)    :: filter_soilp(:) ! filter for soil patches
    type(cnstate_type), intent(inout) :: cnstate_vars

    !
    ! !LOCAL VARIABLES:
    real(r8):: dayspyr                ! Days per year
    integer :: p                      ! indices
    integer :: fp                     ! lake filter pft index
    !-----------------------------------------------------------------------

    associate(                                    &
         ivt         => veg_pp%itype                , & ! Input:  [integer  (:) ]  pft vegetation type

         evergreen   => veg_vp%evergreen     , & ! Input:  [real(r8) (:) ]  binary flag for evergreen leaf habit (0 or 1)
         leaf_long   => veg_vp%leaf_long     , & ! Input:  [real(r8) (:) ]  leaf longevity (yrs)
         froot_long  => veg_vp%froot_long    , & ! Input:  [real(r8) (:) ]  fine root longevity (yrs)
         bglfr_leaf  => cnstate_vars%bglfr_leaf_patch , & ! Output: [real(r8) (:) ]  background leaf litterfall rate (1/s)
         bglfr_froot => cnstate_vars%bglfr_froot_patch, & ! Output: [real(r8) (:) ]  background fine root litterfall (1/s)
         bgtr        => cnstate_vars%bgtr_patch  , & ! Output: [real(r8) (:) ]  background transfer growth rate (1/s)
         lgsf        => cnstate_vars%lgsf_patch  , & ! Output: [real(r8) (:) ]  long growing season factor [0-1]
        
         woody                               =>    veg_vp%woody                        , &

         leafc_storage                       =>    veg_cs%leafc_storage                , & ! Input:  [real(r8)  (:)   ]  (gC/m2) leaf C storage
         frootc_storage                      =>    veg_cs%frootc_storage               , & ! Input:  [real(r8)  (:)   ]  (gC/m2) fine root C storage
         livestemc_storage                   =>    veg_cs%livestemc_storage            , & ! Input:  [real(r8)  (:)   ]  (gC/m2) live stem C storage
         deadstemc_storage                   =>    veg_cs%deadstemc_storage            , & ! Input:  [real(r8)  (:)   ]  (gC/m2) dead stem C storage
         livecrootc_storage                  =>    veg_cs%livecrootc_storage           , & ! Input:  [real(r8)  (:)   ]  (gC/m2) live coarse root C storage
         deadcrootc_storage                  =>    veg_cs%deadcrootc_storage           , & ! Input:  [real(r8)  (:)   ]  (gC/m2) dead coarse root C storage
         gresp_storage                       =>    veg_cs%gresp_storage                , & ! Input:  [real(r8)  (:)   ]  (gC/m2) growth respiration storage

         leafn_storage                       =>    veg_ns%leafn_storage                , & ! Input:  [real(r8)  (:)   ]  (gN/m2) leaf N storage
         frootn_storage                      =>    veg_ns%frootn_storage               , & ! Input:  [real(r8)  (:)   ]  (gN/m2) fine root N storage
         livestemn_storage                   =>    veg_ns%livestemn_storage            , & ! Input:  [real(r8)  (:)   ]  (gN/m2) live stem N storage
         deadstemn_storage                   =>    veg_ns%deadstemn_storage            , & ! Input:  [real(r8)  (:)   ]  (gN/m2) dead stem N storage
         livecrootn_storage                  =>    veg_ns%livecrootn_storage           , & ! Input:  [real(r8)  (:)   ]  (gN/m2) live coarse root N storage
         deadcrootn_storage                  =>    veg_ns%deadcrootn_storage           , & ! Input:  [real(r8)  (:)   ]  (gN/m2) dead coarse root N storage

         leafp_storage                       =>    veg_ps%leafp_storage                , & ! Input:  [real(r8)  (:)   ]  (gP/m2) leaf P storage
         frootp_storage                      =>    veg_ps%frootp_storage               , & ! Input:  [real(r8)  (:)   ]  (gP/m2) fine root P storage
         livestemp_storage                   =>    veg_ps%livestemp_storage            , & ! Input:  [real(r8)  (:)   ]  (gP/m2) live stem P storage
         deadstemp_storage                   =>    veg_ps%deadstemp_storage            , & ! Input:  [real(r8)  (:)   ]  (gP/m2) dead stem P storage
         livecrootp_storage                  =>    veg_ps%livecrootp_storage           , & ! Input:  [real(r8)  (:)   ]  (gP/m2) live coarse root P storage
         deadcrootp_storage                  =>    veg_ps%deadcrootp_storage           , & ! Input:  [real(r8)  (:)   ]  (gP/m2) dead coarse root P storage

         leafc_storage_to_xfer               =>    veg_cf%leafc_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         frootc_storage_to_xfer              =>    veg_cf%frootc_storage_to_xfer       , & ! Output:  [real(r8) (:)   ]
         livestemc_storage_to_xfer           =>    veg_cf%livestemc_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         deadstemc_storage_to_xfer           =>    veg_cf%deadstemc_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         livecrootc_storage_to_xfer          =>    veg_cf%livecrootc_storage_to_xfer   , & ! Output:  [real(r8) (:)   ]
         deadcrootc_storage_to_xfer          =>    veg_cf%deadcrootc_storage_to_xfer   , & ! Output:  [real(r8) (:)   ]
         gresp_storage_to_xfer               =>    veg_cf%gresp_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         leafn_storage_to_xfer               =>    veg_nf%leafn_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         frootn_storage_to_xfer              =>    veg_nf%frootn_storage_to_xfer       , & ! Output:  [real(r8) (:)   ]
         livestemn_storage_to_xfer           =>    veg_nf%livestemn_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         deadstemn_storage_to_xfer           =>    veg_nf%deadstemn_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         livecrootn_storage_to_xfer          =>    veg_nf%livecrootn_storage_to_xfer   , & ! Output:  [real(r8) (:)   ]
         deadcrootn_storage_to_xfer          =>    veg_nf%deadcrootn_storage_to_xfer   , & ! Output:  [real(r8) (:)   ]

         leafp_storage_to_xfer               =>    veg_pf%leafp_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         frootp_storage_to_xfer              =>    veg_pf%frootp_storage_to_xfer       , & ! Output:  [real(r8) (:)   ]
         livestemp_storage_to_xfer           =>    veg_pf%livestemp_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         deadstemp_storage_to_xfer           =>    veg_pf%deadstemp_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         livecrootp_storage_to_xfer          =>    veg_pf%livecrootp_storage_to_xfer   , & ! Output:  [real(r8) (:)   ]
         deadcrootp_storage_to_xfer          =>    veg_pf%deadcrootp_storage_to_xfer     & ! Output:  [real(r8) (:)   ]
         )

      dayspyr = dayspyr_mod

      do fp = 1,num_soilp
         p = filter_soilp(fp)
         if (evergreen(ivt(p)) == 1._r8) then
            bglfr_leaf(p)  = 1._r8/(leaf_long(ivt(p)) * dayspyr * secspday)
            bglfr_froot(p) = 1._r8/(froot_long(ivt(p)) * dayspyr * secspday)
            ! bgtr(p)  = 0._r8
            ! set background transfer rate based on interpreting fstor2tran as a per-year fraction
            ! If bgtr is nonzero, C/N/P will automatically be transferred from xfer to displayed pools in CNOnsetGrowth
            bgtr(p)   = PhenolParamsInst%fstor2tran/(dayspyr * secspday) 
            lgsf(p)  = 0._r8

            ! Allow evergreen plants to transfer C/N/P from storage pools to growth, at a constant rate (for now)
            leafc_storage_to_xfer(p)  = bgtr(p) * leafc_storage(p)
            frootc_storage_to_xfer(p)  = bgtr(p) * frootc_storage(p)
            livecrootc_storage_to_xfer(p) = bgtr(p) * livecrootc_storage(p) ! For graminoid rhizomes
            gresp_storage_to_xfer(p)      = bgtr(p) * gresp_storage(p)
            if (woody(ivt(p)) >= 1.0_r8) then
                livestemc_storage_to_xfer(p)  = bgtr(p) * livestemc_storage(p)
                deadstemc_storage_to_xfer(p)  = bgtr(p) * deadstemc_storage(p)
                deadcrootc_storage_to_xfer(p) = bgtr(p) * deadcrootc_storage(p)
            end if

            ! set nitrogen fluxes for shifting storage pools to transfer pools
            leafn_storage_to_xfer(p)  = bgtr(p) * leafn_storage(p)
            frootn_storage_to_xfer(p) = bgtr(p) * frootn_storage(p)
            livecrootn_storage_to_xfer(p) = bgtr(p) * livecrootn_storage(p)
            if (woody(ivt(p)) >= 1.0_r8) then
                 livestemn_storage_to_xfer(p)  = bgtr(p) * livestemn_storage(p)
                 deadstemn_storage_to_xfer(p)  = bgtr(p) * deadstemn_storage(p)
                 deadcrootn_storage_to_xfer(p) = bgtr(p) * deadcrootn_storage(p)
            end if

            ! set phosphorus fluxes for shifting storage pools to transfer pools
            leafp_storage_to_xfer(p)  = bgtr(p) * leafp_storage(p)
            frootp_storage_to_xfer(p) = bgtr(p) * frootp_storage(p)
            livecrootp_storage_to_xfer(p) = bgtr(p) * livecrootp_storage(p)
            if (woody(ivt(p)) >= 1.0_r8) then
                livestemp_storage_to_xfer(p)  = bgtr(p) * livestemp_storage(p)
                deadstemp_storage_to_xfer(p)  = bgtr(p) * deadstemp_storage(p)
                deadcrootp_storage_to_xfer(p) = bgtr(p) * deadcrootp_storage(p)
            end if
         end if
      end do

    end associate

  end subroutine CNEvergreenPhenology

  !-----------------------------------------------------------------------
  subroutine CNSeasonDecidPhenology (num_soilp, filter_soilp, cnstate_vars)
    !
    ! !DESCRIPTION:
    ! For coupled carbon-nitrogen code (CN).
    ! This routine handles the seasonal deciduous phenology code (temperate
    ! deciduous vegetation that has only one growing season per year).
    !
    ! !USES:
      !$acc routine seq
    use shr_const_mod   , only: SHR_CONST_TKFRZ, SHR_CONST_PI
    use elm_varcon      , only: secspday
    use elm_varctl      , only: onset_gdd_extension
    !
    ! !ARGUMENTS:
    integer                  , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                  , intent(in)    :: filter_soilp(:) ! filter for soil patches
    type(cnstate_type)       , intent(inout) :: cnstate_vars
    !
    ! !LOCAL VARIABLES:
    integer :: g,c,p          !indices
    integer :: fp             !lake filter pft index
    real(r8):: ws_flag        !winter-summer solstice flag (0 or 1)
    real(r8):: crit_onset_gdd !critical onset growing degree-day sum
    real(r8):: soilt
    real(r8):: dt
    !-----------------------------------------------------------------------

    associate(                                                                                             &
         ivt                                 =>    veg_pp%itype                                             , & ! Input:  [integer   (:)   ]  pft vegetation type
         dayl                                =>    grc_pp%dayl                                              , & ! Input:  [real(r8)  (:)   ]  daylength (s)
         prev_dayl                           =>    grc_pp%prev_dayl                                         , & ! Input:  [real(r8)  (:)   ]  daylength from previous time step (s)

         season_decid                        =>    veg_vp%season_decid                               , & ! Input:  [real(r8)  (:)   ]  binary flag for seasonal-deciduous leaf habit (0 or 1)
         woody                               =>    veg_vp%woody                                      , & ! Input:  [real(r8)  (:)   ]  woody lifeform flag (0 = non-woody, 1 = tree, 2 = shrub)

         t_soisno                            =>    col_es%t_soisno                         , & ! Input:  [real(r8)  (:,:) ]  soil temperature (Kelvin)  (-nlevsno+1:nlevgrnd)

         annavg_t2m                          =>    cnstate_vars%annavg_t2m_patch                         , & ! Input:  [real(r8)  (:)   ]  annual average 2m air temperature (K)
         dormant_flag                        =>    cnstate_vars%dormant_flag_patch                       , & ! Output: [real(r8)  (:)   ]  dormancy flag
         days_active                         =>    cnstate_vars%days_active_patch                        , & ! Output: [real(r8)  (:)   ]  number of days since last dormancy
         onset_flag                          =>    cnstate_vars%onset_flag_patch                         , & ! Output: [real(r8)  (:)   ]  onset flag
         onset_counter                       =>    cnstate_vars%onset_counter_patch                      , & ! Output: [real(r8)  (:)   ]  onset counter (seconds)
         onset_gddflag                       =>    cnstate_vars%onset_gddflag_patch                      , & ! Output: [real(r8)  (:)   ]  onset freeze flag
         onset_gdd                           =>    cnstate_vars%onset_gdd_patch                          , & ! Output: [real(r8)  (:)   ]  onset growing degree days
         offset_flag                         =>    cnstate_vars%offset_flag_patch                        , & ! Output: [real(r8)  (:)   ]  offset flag
         offset_counter                      =>    cnstate_vars%offset_counter_patch                     , & ! Output: [real(r8)  (:)   ]  offset counter (seconds)
         bglfr_leaf                          =>    cnstate_vars%bglfr_leaf_patch                         , & ! Output: [real(r8)  (:)   ]  background leaf litterfall rate (1/s)
         bglfr_froot                         =>    cnstate_vars%bglfr_froot_patch                        , & ! Output: [real(r8)  (:)   ]  background fine root litterfall rate (1/s)
         bgtr                                =>    cnstate_vars%bgtr_patch                               , & ! Output: [real(r8)  (:)   ]  background transfer growth rate (1/s)
         lgsf                                =>    cnstate_vars%lgsf_patch                               , & ! Output: [real(r8)  (:)   ]  long growing season factor [0-1]

         leafc_storage                       =>    veg_cs%leafc_storage                  , & ! Input:  [real(r8)  (:)   ]  (gC/m2) leaf C storage
         frootc_storage                      =>    veg_cs%frootc_storage                 , & ! Input:  [real(r8)  (:)   ]  (gC/m2) fine root C storage
         livestemc_storage                   =>    veg_cs%livestemc_storage              , & ! Input:  [real(r8)  (:)   ]  (gC/m2) live stem C storage
         deadstemc_storage                   =>    veg_cs%deadstemc_storage              , & ! Input:  [real(r8)  (:)   ]  (gC/m2) dead stem C storage
         livecrootc_storage                  =>    veg_cs%livecrootc_storage             , & ! Input:  [real(r8)  (:)   ]  (gC/m2) live coarse root C storage
         deadcrootc_storage                  =>    veg_cs%deadcrootc_storage             , & ! Input:  [real(r8)  (:)   ]  (gC/m2) dead coarse root C storage
         gresp_storage                       =>    veg_cs%gresp_storage                  , & ! Input:  [real(r8)  (:)   ]  (gC/m2) growth respiration storage
         leafc_xfer                          =>    veg_cs%leafc_xfer                     , & ! Output:  [real(r8) (:)   ]  (gC/m2) leaf C transfer
         frootc_xfer                         =>    veg_cs%frootc_xfer                    , & ! Output:  [real(r8) (:)   ]  (gC/m2) fine root C transfer
         livestemc_xfer                      =>    veg_cs%livestemc_xfer                 , & ! Output:  [real(r8) (:)   ]  (gC/m2) live stem C transfer
         deadstemc_xfer                      =>    veg_cs%deadstemc_xfer                 , & ! Output:  [real(r8) (:)   ]  (gC/m2) dead stem C transfer
         livecrootc_xfer                     =>    veg_cs%livecrootc_xfer                , & ! Output:  [real(r8) (:)   ]  (gC/m2) live coarse root C transfer
         deadcrootc_xfer                     =>    veg_cs%deadcrootc_xfer                , & ! Output:  [real(r8) (:)   ]  (gC/m2) dead coarse root C transfer

         leafn_storage                       =>    veg_ns%leafn_storage                , & ! Input:  [real(r8)  (:)   ]  (gN/m2) leaf N storage
         frootn_storage                      =>    veg_ns%frootn_storage               , & ! Input:  [real(r8)  (:)   ]  (gN/m2) fine root N storage
         livestemn_storage                   =>    veg_ns%livestemn_storage            , & ! Input:  [real(r8)  (:)   ]  (gN/m2) live stem N storage
         deadstemn_storage                   =>    veg_ns%deadstemn_storage            , & ! Input:  [real(r8)  (:)   ]  (gN/m2) dead stem N storage
         livecrootn_storage                  =>    veg_ns%livecrootn_storage           , & ! Input:  [real(r8)  (:)   ]  (gN/m2) live coarse root N storage
         deadcrootn_storage                  =>    veg_ns%deadcrootn_storage           , & ! Input:  [real(r8)  (:)   ]  (gN/m2) dead coarse root N storage

         !! phosphorus
         leafp_storage                       =>    veg_ps%leafp_storage                , & ! Input:  [real(r8)  (:)   ]  (gP/m2) leaf P storage
         frootp_storage                      =>    veg_ps%frootp_storage               , & ! Input:  [real(r8)  (:)   ]  (gP/m2) fine root P storage
         livestemp_storage                   =>    veg_ps%livestemp_storage            , & ! Input:  [real(r8)  (:)   ]  (gP/m2) live stem P storage
         deadstemp_storage                   =>    veg_ps%deadstemp_storage            , & ! Input:  [real(r8)  (:)   ]  (gP/m2) dead stem P storage
         livecrootp_storage                  =>    veg_ps%livecrootp_storage           , & ! Input:  [real(r8)  (:)   ]  (gP/m2) live coarse root P storage
         deadcrootp_storage                  =>    veg_ps%deadcrootp_storage           , & ! Input:  [real(r8)  (:)   ]  (gP/m2) dead coarse root P storage

         prev_leafc_to_litter                =>    veg_cf%prev_leafc_to_litter            , & ! Output: [real(r8)  (:)   ]  previous timestep leaf C litterfall flux (gC/m2/s)
         prev_frootc_to_litter               =>    veg_cf%prev_frootc_to_litter           , & ! Output: [real(r8)  (:)   ]  previous timestep froot C litterfall flux (gC/m2/s)
         leafc_xfer_to_leafc                 =>    veg_cf%leafc_xfer_to_leafc             , & ! Output:  [real(r8) (:)   ]
         frootc_xfer_to_frootc               =>    veg_cf%frootc_xfer_to_frootc           , & ! Output:  [real(r8) (:)   ]
         livestemc_xfer_to_livestemc         =>    veg_cf%livestemc_xfer_to_livestemc     , & ! Output:  [real(r8) (:)   ]
         deadstemc_xfer_to_deadstemc         =>    veg_cf%deadstemc_xfer_to_deadstemc     , & ! Output:  [real(r8) (:)   ]
         livecrootc_xfer_to_livecrootc       =>    veg_cf%livecrootc_xfer_to_livecrootc   , & ! Output:  [real(r8) (:)   ]
         deadcrootc_xfer_to_deadcrootc       =>    veg_cf%deadcrootc_xfer_to_deadcrootc   , & ! Output:  [real(r8) (:)   ]
         leafc_storage_to_xfer               =>    veg_cf%leafc_storage_to_xfer           , & ! Output:  [real(r8) (:)   ]
         frootc_storage_to_xfer              =>    veg_cf%frootc_storage_to_xfer          , & ! Output:  [real(r8) (:)   ]
         livestemc_storage_to_xfer           =>    veg_cf%livestemc_storage_to_xfer       , & ! Output:  [real(r8) (:)   ]
         deadstemc_storage_to_xfer           =>    veg_cf%deadstemc_storage_to_xfer       , & ! Output:  [real(r8) (:)   ]
         livecrootc_storage_to_xfer          =>    veg_cf%livecrootc_storage_to_xfer      , & ! Output:  [real(r8) (:)   ]
         deadcrootc_storage_to_xfer          =>    veg_cf%deadcrootc_storage_to_xfer      , & ! Output:  [real(r8) (:)   ]
         gresp_storage_to_xfer               =>    veg_cf%gresp_storage_to_xfer           , & ! Output:  [real(r8) (:)   ]

         leafn_xfer_to_leafn                 =>    veg_nf%leafn_xfer_to_leafn           , & ! Output:  [real(r8) (:)   ]
         frootn_xfer_to_frootn               =>    veg_nf%frootn_xfer_to_frootn         , & ! Output:  [real(r8) (:)   ]
         livestemn_xfer_to_livestemn         =>    veg_nf%livestemn_xfer_to_livestemn   , & ! Output:  [real(r8) (:)   ]
         deadstemn_xfer_to_deadstemn         =>    veg_nf%deadstemn_xfer_to_deadstemn   , & ! Output:  [real(r8) (:)   ]
         livecrootn_xfer_to_livecrootn       =>    veg_nf%livecrootn_xfer_to_livecrootn , & ! Output:  [real(r8) (:)   ]
         deadcrootn_xfer_to_deadcrootn       =>    veg_nf%deadcrootn_xfer_to_deadcrootn , & ! Output:  [real(r8) (:)   ]
         leafn_xfer                          =>    veg_ns%leafn_xfer                    , & ! Output:  [real(r8) (:)   ]  (gN/m2) leaf N transfer
         frootn_xfer                         =>    veg_ns%frootn_xfer                   , & ! Output:  [real(r8) (:)   ]  (gN/m2) fine root N transfer
         livestemn_xfer                      =>    veg_ns%livestemn_xfer                , & ! Output:  [real(r8) (:)   ]  (gN/m2) live stem N transfer
         deadstemn_xfer                      =>    veg_ns%deadstemn_xfer                , & ! Output:  [real(r8) (:)   ]  (gN/m2) dead stem N transfer
         livecrootn_xfer                     =>    veg_ns%livecrootn_xfer               , & ! Output:  [real(r8) (:)   ]  (gN/m2) live coarse root N transfer
         deadcrootn_xfer                     =>    veg_ns%deadcrootn_xfer               , & ! Output:  [real(r8) (:)   ]  (gN/m2) dead coarse root N transfer
         leafn_storage_to_xfer               =>    veg_nf%leafn_storage_to_xfer         , & ! Output:  [real(r8) (:)   ]
         frootn_storage_to_xfer              =>    veg_nf%frootn_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         livestemn_storage_to_xfer           =>    veg_nf%livestemn_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         deadstemn_storage_to_xfer           =>    veg_nf%deadstemn_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         livecrootn_storage_to_xfer          =>    veg_nf%livecrootn_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         deadcrootn_storage_to_xfer          =>    veg_nf%deadcrootn_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]

         leafp_xfer_to_leafp                 =>    veg_pf%leafp_xfer_to_leafp           , & ! Output:  [real(r8) (:)   ]
         frootp_xfer_to_frootp               =>    veg_pf%frootp_xfer_to_frootp         , & ! Output:  [real(r8) (:)   ]
         livestemp_xfer_to_livestemp         =>    veg_pf%livestemp_xfer_to_livestemp   , & ! Output:  [real(r8) (:)   ]
         deadstemp_xfer_to_deadstemp         =>    veg_pf%deadstemp_xfer_to_deadstemp   , & ! Output:  [real(r8) (:)   ]
         livecrootp_xfer_to_livecrootp       =>    veg_pf%livecrootp_xfer_to_livecrootp , & ! Output:  [real(r8) (:)   ]
         deadcrootp_xfer_to_deadcrootp       =>    veg_pf%deadcrootp_xfer_to_deadcrootp , & ! Output:  [real(r8) (:)   ]
         leafp_xfer                          =>    veg_ps%leafp_xfer                    , & ! Output:  [real(r8) (:)   ]  (gP/m2) leaf P transfer
         frootp_xfer                         =>    veg_ps%frootp_xfer                   , & ! Output:  [real(r8) (:)   ]  (gP/m2) fine root P transfer
         livestemp_xfer                      =>    veg_ps%livestemp_xfer                , & ! Output:  [real(r8) (:)   ]  (gP/m2) live stem P transfer
         deadstemp_xfer                      =>    veg_ps%deadstemp_xfer                , & ! Output:  [real(r8) (:)   ]  (gP/m2) dead stem P transfer
         livecrootp_xfer                     =>    veg_ps%livecrootp_xfer               , & ! Output:  [real(r8) (:)   ]  (gP/m2) live coarse root P transfer
         deadcrootp_xfer                     =>    veg_ps%deadcrootp_xfer               , & ! Output:  [real(r8) (:)   ]  (gP/m2) dead coarse root P transfer
         leafp_storage_to_xfer               =>    veg_pf%leafp_storage_to_xfer         , & ! Output:  [real(r8) (:)   ]
         frootp_storage_to_xfer              =>    veg_pf%frootp_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         livestemp_storage_to_xfer           =>    veg_pf%livestemp_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         deadstemp_storage_to_xfer           =>    veg_pf%deadstemp_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         livecrootp_storage_to_xfer          =>    veg_pf%livecrootp_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         deadcrootp_storage_to_xfer          =>    veg_pf%deadcrootp_storage_to_xfer      & ! Output:  [real(r8) (:)   ]

         )
         dt = dtime_mod
      ! start pft loop
      do fp = 1,num_soilp
         p = filter_soilp(fp)
         c = veg_pp%column(p)
         g = veg_pp%gridcell(p)

         if (season_decid(ivt(p)) == 1._r8) then

            ! set background litterfall rate, background transfer rate, and
            ! long growing season factor to 0 for seasonal deciduous types
            bglfr_leaf(p) = 0._r8
            bglfr_froot(p) = 0._r8
            bgtr(p) = 0._r8
            lgsf(p) = 0._r8

            ! onset gdd sum from Biome-BGC, v4.1.2
            crit_onset_gdd = exp(4.8_r8 + 0.13_r8*(annavg_t2m(p) - SHR_CONST_TKFRZ))

            ! set flag for solstice period (winter->summer = 1, summer->winter = 0)
            if (dayl(g) >= prev_dayl(g)) then
               ws_flag = 1._r8
            else
               ws_flag = 0._r8
            end if

            ! update offset_counter and test for the end of the offset period
            if (offset_flag(p) == 1.0_r8) then
               ! decrement counter for offset period
               offset_counter(p) = offset_counter(p) - dt

               ! if this is the end of the offset_period, reset phenology
               ! flags and indices
               ! Restarted counters can be out of phase with the current timestep.

               ! A restarted counter that is not a multiple of dt steps past 0.
               ! CNOffsetLitterfall has not run yet, so keep the flag on and make
               ! this the normal final step. The next step hits 0.
               if (offset_counter(p) < 0.0_r8) then
                  offset_counter(p) = dt
               ! if this is the end of the offset_period, reset phenology
               ! flags and indices
               else if (offset_counter(p) == 0.0_r8) then
                  ! this code block was originally handled by call cn_offset_cleanup(p)
                  ! inlined during vectorization

                  offset_flag(p) = 0._r8
                  offset_counter(p) = 0._r8
                  dormant_flag(p) = 1._r8
                  days_active(p) = 0._r8

                  ! reset the previous timestep litterfall flux memory
                  prev_leafc_to_litter(p) = 0._r8
                  prev_frootc_to_litter(p) = 0._r8
               end if
            end if

            ! update onset_counter and test for the end of the onset period
            if (onset_flag(p) == 1.0_r8) then
               ! decrement counter for onset period
               onset_counter(p) = onset_counter(p) - dt

               ! if this is the end of the onset period, reset phenology
               ! flags and indices
               ! Restarted counters can be out of phase with the current timestep.

               ! A restarted counter that is not a multiple of dt steps past 0.
               ! CNOnsetGrowth has not run yet, so keep the flag on and make
               ! this the normal final step. The next step hits 0.
               if (onset_counter(p) < 0.0_r8) then
                  onset_counter(p) = dt
               ! if this is the end of the onset period, reset phenology
               ! flags and indices
               else if (onset_counter(p) == 0.0_r8) then
                  ! this code block was originally handled by call cn_onset_cleanup(p)
                  ! inlined during vectorization

                  onset_flag(p) = 0.0_r8
                  onset_counter(p) = 0.0_r8
                  ! set all transfer growth rates to 0.0
                  leafc_xfer_to_leafc(p)   = 0.0_r8
                  frootc_xfer_to_frootc(p) = 0.0_r8
                  leafn_xfer_to_leafn(p)   = 0.0_r8
                  frootn_xfer_to_frootn(p) = 0.0_r8
                  leafp_xfer_to_leafp(p)   = 0.0_r8
                  frootp_xfer_to_frootp(p) = 0.0_r8
                  livecrootc_xfer_to_livecrootc(p) = 0.0_r8 ! Graminoid rhizomes
                  livecrootn_xfer_to_livecrootn(p) = 0.0_r8
                  livecrootp_xfer_to_livecrootp(p) = 0.0_r8
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemc_xfer_to_livestemc(p)   = 0.0_r8
                     deadstemc_xfer_to_deadstemc(p)   = 0.0_r8
                     deadcrootc_xfer_to_deadcrootc(p) = 0.0_r8
                     livestemn_xfer_to_livestemn(p)   = 0.0_r8
                     deadstemn_xfer_to_deadstemn(p)   = 0.0_r8
                     deadcrootn_xfer_to_deadcrootn(p) = 0.0_r8
                     livestemp_xfer_to_livestemp(p)   = 0.0_r8
                     deadstemp_xfer_to_deadstemp(p)   = 0.0_r8
                     deadcrootp_xfer_to_deadcrootp(p) = 0.0_r8
                  end if
                  ! set transfer pools to 0.0
                  leafc_xfer(p) = 0.0_r8
                  leafn_xfer(p) = 0.0_r8
                  leafp_xfer(p) = 0.0_r8
                  frootc_xfer(p) = 0.0_r8
                  frootn_xfer(p) = 0.0_r8
                  frootp_xfer(p) = 0.0_r8
                  livecrootc_xfer(p) = 0.0_r8
                  livecrootn_xfer(p) = 0.0_r8
                  livecrootp_xfer(p) = 0.0_r8
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemc_xfer(p) = 0.0_r8
                     livestemn_xfer(p) = 0.0_r8
                     livestemp_xfer(p) = 0.0_r8
                     deadstemc_xfer(p) = 0.0_r8
                     deadstemn_xfer(p) = 0.0_r8
                     deadstemp_xfer(p) = 0.0_r8
                     deadcrootc_xfer(p) = 0.0_r8
                     deadcrootn_xfer(p) = 0.0_r8
                     deadcrootp_xfer(p) = 0.0_r8
                  end if
               end if
            end if

            ! test for switching from dormant period to growth period
            if (dormant_flag(p) == 1.0_r8) then

               ! Test to turn on growing degree-day sum, if off.
               ! switch on the growing degree day sum on the winter solstice

               if (onset_gddflag(p) == 0._r8 .and. ws_flag == 1._r8) then
                  onset_gddflag(p) = 1._r8
                  onset_gdd(p) = 0._r8
               end if

               ! Test to turn off growing degree-day sum, if on.
               ! This test resets the growing degree day sum if it gets past
               ! the summer solstice without reaching the threshold value.
               ! In that case, it will take until the next winter solstice
               ! before the growing degree-day summation starts again.

               ! A note by F-M Yuan (2020-02-21): when having heavy snow winter,
               ! snow melting may be lasting into July in some Arctic area (esp. East Russia)
               ! So better to let ONSET stage up to 'offset' starting criteria date, if this feature is on.

               if (onset_gdd_extension) then
                  if (onset_gddflag(p) == 1._r8 .and. ws_flag == 0._r8 &
                    .and. dayl(g) < PhenolParamsInst%crit_dayl) then
                     onset_gddflag(p) = 0._r8
                     onset_gdd(p) = 0._r8

                  end if

               else

                  if (onset_gddflag(p) == 1._r8 .and. ws_flag == 0._r8) then
                     onset_gddflag(p) = 0._r8
                     onset_gdd(p) = 0._r8
                  end if
               end if


               ! if the gdd flag is set, and if the soil is above freezing
               ! then accumulate growing degree days for onset trigger

               soilt = t_soisno(c,3)
               if (onset_gddflag(p) == 1.0_r8 .and. soilt > SHR_CONST_TKFRZ) then
                  onset_gdd(p) = onset_gdd(p) + (soilt-SHR_CONST_TKFRZ)*fracday
               end if

               ! set onset_flag if critical growing degree-day sum is exceeded
               if (onset_gdd(p) > crit_onset_gdd) then
                  onset_flag(p) = 1.0_r8
                  dormant_flag(p) = 0.0_r8
                  onset_gddflag(p) = 0.0_r8
                  onset_gdd(p) = 0.0_r8
                  onset_counter(p) = PhenolParamsInst%ndays_on * secspday

                  ! move all the storage pools into transfer pools,
                  ! where they will be transfered to displayed growth over the onset period.
                  ! this code was originally handled with call cn_storage_to_xfer(p)
                  ! inlined during vectorization

                  ! set carbon fluxes for shifting storage pools to transfer pools
                  leafc_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * leafc_storage(p)/dt
                  frootc_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * frootc_storage(p)/dt
                  livecrootc_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * livecrootc_storage(p)/dt
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemc_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * livestemc_storage(p)/dt
                     deadstemc_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * deadstemc_storage(p)/dt
                     deadcrootc_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * deadcrootc_storage(p)/dt
                     gresp_storage_to_xfer(p)      = PhenolParamsInst%fstor2tran * gresp_storage(p)/dt
                  end if

                  ! set nitrogen fluxes for shifting storage pools to transfer pools
                  leafn_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * leafn_storage(p)/dt
                  frootn_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * frootn_storage(p)/dt
                  livecrootn_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * livecrootn_storage(p)/dt
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemn_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * livestemn_storage(p)/dt
                     deadstemn_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * deadstemn_storage(p)/dt
                     deadcrootn_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * deadcrootn_storage(p)/dt
                  end if

                  ! set phosphorus fluxes for shifting storage pools to transfer pools
                  leafp_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * leafp_storage(p)/dt
                  frootp_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * frootp_storage(p)/dt
                  livecrootp_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * livecrootp_storage(p)/dt
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemp_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * livestemp_storage(p)/dt
                     deadstemp_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * deadstemp_storage(p)/dt
                     deadcrootp_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * deadcrootp_storage(p)/dt
                  end if
               end if

               ! test for switching from growth period to offset period
            else if (offset_flag(p) == 0.0_r8) then
               ! only begin to test for offset daylength once past the summer sol
               if (ws_flag == 0._r8 .and. dayl(g) < PhenolParamsInst%crit_dayl) then
                  offset_flag(p) = 1._r8
                  offset_counter(p) = PhenolParamsInst%ndays_off * secspday
                  prev_leafc_to_litter(p) = 0._r8
                  prev_frootc_to_litter(p) = 0._r8
               end if
            end if

         end if ! end if seasonal deciduous

      end do ! end of pft loop

    end associate

  end subroutine CNSeasonDecidPhenology

  !-----------------------------------------------------------------------
  subroutine CNStressDecidPhenology (num_soilp, filter_soilp , &
       soilstate_vars, atm2lnd_vars, cnstate_vars)
    !
    ! !DESCRIPTION:
    ! This routine handles phenology for vegetation types, such as grasses and
    ! tropical drought deciduous trees, that respond to cold and drought stress
    ! signals and that can have multiple growing seasons in a given year.
    ! This routine allows for the possibility that leaves might persist year-round
    ! in the absence of a suitable stress trigger, by switching to an essentially
    ! evergreen habit, but maintaining a deciduous leaf longevity, while waiting
    ! for the next stress trigger.  This is in contrast to the seasonal deciduous
    ! algorithm (for temperate deciduous trees) that forces a single growing season
    ! per year.
    !
    ! !USES:
      !$acc routine seq
    use elm_varcon       , only : secspday
    use shr_const_mod    , only : SHR_CONST_TKFRZ, SHR_CONST_PI
    !
    ! !ARGUMENTS:
    integer                  , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                  , intent(in)    :: filter_soilp(:) ! filter for soil patches
    type(soilstate_type)     , intent(in)    :: soilstate_vars
    type(atm2lnd_type)       , intent(in)    :: atm2lnd_vars
    type(cnstate_type)       , intent(inout) :: cnstate_vars
    !
    ! !LOCAL VARIABLES:
    integer :: g,t,c,p           ! indices
    integer :: fp              ! lake filter pft index
    real(r8):: dayspyr         ! days per year
    real(r8) :: dt
    real(r8):: crit_onset_gdd  ! degree days for onset trigger
    real(r8):: soilt           ! temperature of top soil layer
    real(r8):: psi             ! water stress of top soil layer
    !-----------------------------------------------------------------------

    associate(                                                                                             &
         ivt                                 =>    veg_pp%itype                                             , & ! Input:  [integer   (:)   ]  pft vegetation type
         dayl                                =>    grc_pp%dayl                                              , & ! Input:  [real(r8)  (:)   ]  daylength (s)

         leaf_long                           =>    veg_vp%leaf_long                                  , & ! Input:  [real(r8)  (:)   ]  leaf longevity (yrs)
         froot_long                          =>    veg_vp%froot_long                                 , & ! Input:  [real(r8)  (:)   ]  fine root longevity (yrs)
         woody                               =>    veg_vp%woody                                      , & ! Input:  [real(r8)  (:)   ]  woody lifeform flag (0 = non-woody, 1 = tree, 2 = shrub)
         stress_decid                        =>    veg_vp%stress_decid                               , & ! Input:  [real(r8)  (:)   ]  binary flag for stress-deciduous leaf habit (0 or 1)

         soilpsi                             =>    soilstate_vars%soilpsi_col                            , & ! Input:  [real(r8)  (:,:) ]  soil water potential in each soil layer (MPa)

         t_soisno                            =>    col_es%t_soisno                         , & ! Input:  [real(r8)  (:,:) ]  soil temperature (Kelvin)  (-nlevsno+1:nlevgrnd)

         prec10                              =>    top_af%prec10d                                        , & ! Input:  [real(r8) (:)    ]  10-day running mean precipitation, mm H2O/s
         dormant_flag                        =>    cnstate_vars%dormant_flag_patch                       , & ! Output:  [real(r8) (:)   ]  dormancy flag
         days_active                         =>    cnstate_vars%days_active_patch                        , & ! Output:  [real(r8) (:)   ]  number of days since last dormancy
         onset_flag                          =>    cnstate_vars%onset_flag_patch                         , & ! Output:  [real(r8) (:)   ]  onset flag
         onset_counter                       =>    cnstate_vars%onset_counter_patch                      , & ! Output:  [real(r8) (:)   ]  onset counter (seconds)
         onset_gddflag                       =>    cnstate_vars%onset_gddflag_patch                      , & ! Output:  [real(r8) (:)   ]  onset freeze flag
         onset_fdd                           =>    cnstate_vars%onset_fdd_patch                          , & ! Output:  [real(r8) (:)   ]  onset freezing degree days counter
         onset_gdd                           =>    cnstate_vars%onset_gdd_patch                          , & ! Output:  [real(r8) (:)   ]  onset growing degree days
         onset_swi                           =>    cnstate_vars%onset_swi_patch                          , & ! Output:  [real(r8) (:)   ]  onset soil water index
         offset_flag                         =>    cnstate_vars%offset_flag_patch                        , & ! Output:  [real(r8) (:)   ]  offset flag
         offset_counter                      =>    cnstate_vars%offset_counter_patch                     , & ! Output:  [real(r8) (:)   ]  offset counter (seconds)
         offset_fdd                          =>    cnstate_vars%offset_fdd_patch                         , & ! Output:  [real(r8) (:)   ]  offset freezing degree days counter
         offset_swi                          =>    cnstate_vars%offset_swi_patch                         , & ! Output:  [real(r8) (:)   ]  offset soil water index
         lgsf                                =>    cnstate_vars%lgsf_patch                               , & ! Output:  [real(r8) (:)   ]  long growing season factor [0-1]
         bglfr_leaf                          =>    cnstate_vars%bglfr_leaf_patch                         , & ! Output:  [real(r8) (:)   ]  background leaf litterfall rate (1/s)
         bglfr_froot                         =>    cnstate_vars%bglfr_froot_patch                        , & ! Output:  [real(r8) (:)   ]  background fine root litterfall rate (1/s)
         bgtr                                =>    cnstate_vars%bgtr_patch                               , & ! Output:  [real(r8) (:)   ]  background transfer growth rate (1/s)
         annavg_t2m                          =>    cnstate_vars%annavg_t2m_patch                         , & ! Output:  [real(r8) (:)   ]  annual average 2m air temperature (K)

         leafc_storage                       =>    veg_cs%leafc_storage                  , & ! Input:  [real(r8)  (:)   ]  (gC/m2) leaf C storage
         frootc_storage                      =>    veg_cs%frootc_storage                 , & ! Input:  [real(r8)  (:)   ]  (gC/m2) fine root C storage
         livestemc_storage                   =>    veg_cs%livestemc_storage              , & ! Input:  [real(r8)  (:)   ]  (gC/m2) live stem C storage
         deadstemc_storage                   =>    veg_cs%deadstemc_storage              , & ! Input:  [real(r8)  (:)   ]  (gC/m2) dead stem C storage
         livecrootc_storage                  =>    veg_cs%livecrootc_storage             , & ! Input:  [real(r8)  (:)   ]  (gC/m2) live coarse root C storage
         deadcrootc_storage                  =>    veg_cs%deadcrootc_storage             , & ! Input:  [real(r8)  (:)   ]  (gC/m2) dead coarse root C storage
         gresp_storage                       =>    veg_cs%gresp_storage                  , & ! Input:  [real(r8)  (:)   ]  (gC/m2) growth respiration storage
         leafc_xfer                          =>    veg_cs%leafc_xfer                     , & ! Output:  [real(r8) (:)   ]  (gC/m2) leaf C transfer
         frootc_xfer                         =>    veg_cs%frootc_xfer                    , & ! Output:  [real(r8) (:)   ]  (gC/m2) fine root C transfer
         livestemc_xfer                      =>    veg_cs%livestemc_xfer                 , & ! Output:  [real(r8) (:)   ]  (gC/m2) live stem C transfer
         deadstemc_xfer                      =>    veg_cs%deadstemc_xfer                 , & ! Output:  [real(r8) (:)   ]  (gC/m2) dead stem C transfer
         livecrootc_xfer                     =>    veg_cs%livecrootc_xfer                , & ! Output:  [real(r8) (:)   ]  (gC/m2) live coarse root C transfer
         deadcrootc_xfer                     =>    veg_cs%deadcrootc_xfer                , & ! Output:  [real(r8) (:)   ]  (gC/m2) dead coarse root C transfer

         leafn_storage                       =>    veg_ns%leafn_storage                , & ! Input:  [real(r8)  (:)   ]  (gN/m2) leaf N storage
         frootn_storage                      =>    veg_ns%frootn_storage               , & ! Input:  [real(r8)  (:)   ]  (gN/m2) fine root N storage
         livestemn_storage                   =>    veg_ns%livestemn_storage            , & ! Input:  [real(r8)  (:)   ]  (gN/m2) live stem N storage
         deadstemn_storage                   =>    veg_ns%deadstemn_storage            , & ! Input:  [real(r8)  (:)   ]  (gN/m2) dead stem N storage
         livecrootn_storage                  =>    veg_ns%livecrootn_storage           , & ! Input:  [real(r8)  (:)   ]  (gN/m2) live coarse root N storage
         deadcrootn_storage                  =>    veg_ns%deadcrootn_storage           , & ! Input:  [real(r8)  (:)   ]  (gN/m2) dead coarse root N storage
         leafn_xfer                          =>    veg_ns%leafn_xfer                   , & ! Output:  [real(r8) (:)   ]  (gN/m2) leaf N transfer
         frootn_xfer                         =>    veg_ns%frootn_xfer                  , & ! Output:  [real(r8) (:)   ]  (gN/m2) fine root N transfer
         livestemn_xfer                      =>    veg_ns%livestemn_xfer               , & ! Output:  [real(r8) (:)   ]  (gN/m2) live stem N transfer
         deadstemn_xfer                      =>    veg_ns%deadstemn_xfer               , & ! Output:  [real(r8) (:)   ]  (gN/m2) dead stem N transfer
         livecrootn_xfer                     =>    veg_ns%livecrootn_xfer              , & ! Output:  [real(r8) (:)   ]  (gN/m2) live coarse root N transfer
         deadcrootn_xfer                     =>    veg_ns%deadcrootn_xfer              , & ! Output:  [real(r8) (:)   ]  (gN/m2) dead coarse root N transfer


         leafp_storage                       =>    veg_ps%leafp_storage                , & ! Input:  [real(r8)  (:)   ]  (gP/m2) leaf P storage
         frootp_storage                      =>    veg_ps%frootp_storage               , & ! Input:  [real(r8)  (:)   ]  (gP/m2) fine root P storage
         livestemp_storage                   =>    veg_ps%livestemp_storage            , & ! Input:  [real(r8)  (:)   ]  (gP/m2) live stem P storage
         deadstemp_storage                   =>    veg_ps%deadstemp_storage            , & ! Input:  [real(r8)  (:)   ]  (gP/m2) dead stem P storage
         livecrootp_storage                  =>    veg_ps%livecrootp_storage           , & ! Input:  [real(r8)  (:)   ]  (gP/m2) live coarse root P storage
         deadcrootp_storage                  =>    veg_ps%deadcrootp_storage           , & ! Input:  [real(r8)  (:)   ]  (gP/m2) dead coarse root P storage
         leafp_xfer                          =>    veg_ps%leafp_xfer                   , & ! Output:  [real(r8) (:)   ]  (gP/m2) leaf P transfer
         frootp_xfer                         =>    veg_ps%frootp_xfer                  , & ! Output:  [real(r8) (:)   ]  (gP/m2) fine root P transfer
         livestemp_xfer                      =>    veg_ps%livestemp_xfer               , & ! Output:  [real(r8) (:)   ]  (gP/m2) live stem P transfer
         deadstemp_xfer                      =>    veg_ps%deadstemp_xfer               , & ! Output:  [real(r8) (:)   ]  (gP/m2) dead stem P transfer
         livecrootp_xfer                     =>    veg_ps%livecrootp_xfer              , & ! Output:  [real(r8) (:)   ]  (gP/m2) live coarse root P transfer
         deadcrootp_xfer                     =>    veg_ps%deadcrootp_xfer              , & ! Output:  [real(r8) (:)   ]  (gP/m2) dead coarse root P transfer

         prev_leafc_to_litter                =>    veg_cf%prev_leafc_to_litter            , & ! Output:  [real(r8) (:)   ]  previous timestep leaf C litterfall flux (gC/m2/s)
         prev_frootc_to_litter               =>    veg_cf%prev_frootc_to_litter           , & ! Output:  [real(r8) (:)   ]  previous timestep froot C litterfall flux (gC/m2/s)
         leafc_xfer_to_leafc                 =>    veg_cf%leafc_xfer_to_leafc             , & ! Output:  [real(r8) (:)   ]
         frootc_xfer_to_frootc               =>    veg_cf%frootc_xfer_to_frootc           , & ! Output:  [real(r8) (:)   ]
         livestemc_xfer_to_livestemc         =>    veg_cf%livestemc_xfer_to_livestemc     , & ! Output:  [real(r8) (:)   ]
         deadstemc_xfer_to_deadstemc         =>    veg_cf%deadstemc_xfer_to_deadstemc     , & ! Output:  [real(r8) (:)   ]
         livecrootc_xfer_to_livecrootc       =>    veg_cf%livecrootc_xfer_to_livecrootc   , & ! Output:  [real(r8) (:)   ]
         deadcrootc_xfer_to_deadcrootc       =>    veg_cf%deadcrootc_xfer_to_deadcrootc   , & ! Output:  [real(r8) (:)   ]
         leafc_storage_to_xfer               =>    veg_cf%leafc_storage_to_xfer           , & ! Output:  [real(r8) (:)   ]
         frootc_storage_to_xfer              =>    veg_cf%frootc_storage_to_xfer          , & ! Output:  [real(r8) (:)   ]
         livestemc_storage_to_xfer           =>    veg_cf%livestemc_storage_to_xfer       , & ! Output:  [real(r8) (:)   ]
         deadstemc_storage_to_xfer           =>    veg_cf%deadstemc_storage_to_xfer       , & ! Output:  [real(r8) (:)   ]
         livecrootc_storage_to_xfer          =>    veg_cf%livecrootc_storage_to_xfer      , & ! Output:  [real(r8) (:)   ]
         deadcrootc_storage_to_xfer          =>    veg_cf%deadcrootc_storage_to_xfer      , & ! Output:  [real(r8) (:)   ]
         gresp_storage_to_xfer               =>    veg_cf%gresp_storage_to_xfer           , & ! Output:  [real(r8) (:)   ]

         leafn_xfer_to_leafn                 =>    veg_nf%leafn_xfer_to_leafn           , & ! Output:  [real(r8) (:)   ]
         frootn_xfer_to_frootn               =>    veg_nf%frootn_xfer_to_frootn         , & ! Output:  [real(r8) (:)   ]
         livestemn_xfer_to_livestemn         =>    veg_nf%livestemn_xfer_to_livestemn   , & ! Output:  [real(r8) (:)   ]
         deadstemn_xfer_to_deadstemn         =>    veg_nf%deadstemn_xfer_to_deadstemn   , & ! Output:  [real(r8) (:)   ]
         livecrootn_xfer_to_livecrootn       =>    veg_nf%livecrootn_xfer_to_livecrootn , & ! Output:  [real(r8) (:)   ]
         deadcrootn_xfer_to_deadcrootn       =>    veg_nf%deadcrootn_xfer_to_deadcrootn , & ! Output:  [real(r8) (:)   ]
         leafn_storage_to_xfer               =>    veg_nf%leafn_storage_to_xfer         , & ! Output:  [real(r8) (:)   ]
         frootn_storage_to_xfer              =>    veg_nf%frootn_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         livestemn_storage_to_xfer           =>    veg_nf%livestemn_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         deadstemn_storage_to_xfer           =>    veg_nf%deadstemn_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         livecrootn_storage_to_xfer          =>    veg_nf%livecrootn_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         deadcrootn_storage_to_xfer          =>    veg_nf%deadcrootn_storage_to_xfer    ,  & ! Output:  [real(r8) (:)   ]

         leafp_xfer_to_leafp                 =>    veg_pf%leafp_xfer_to_leafp           , & ! Output:  [real(r8) (:)   ]
         frootp_xfer_to_frootp               =>    veg_pf%frootp_xfer_to_frootp         , & ! Output:  [real(r8) (:)   ]
         livestemp_xfer_to_livestemp         =>    veg_pf%livestemp_xfer_to_livestemp   , & ! Output:  [real(r8) (:)   ]
         deadstemp_xfer_to_deadstemp         =>    veg_pf%deadstemp_xfer_to_deadstemp   , & ! Output:  [real(r8) (:)   ]
         livecrootp_xfer_to_livecrootp       =>    veg_pf%livecrootp_xfer_to_livecrootp , & ! Output:  [real(r8) (:)   ]
         deadcrootp_xfer_to_deadcrootp       =>    veg_pf%deadcrootp_xfer_to_deadcrootp , & ! Output:  [real(r8) (:)   ]
         leafp_storage_to_xfer               =>    veg_pf%leafp_storage_to_xfer         , & ! Output:  [real(r8) (:)   ]
         frootp_storage_to_xfer              =>    veg_pf%frootp_storage_to_xfer        , & ! Output:  [real(r8) (:)   ]
         livestemp_storage_to_xfer           =>    veg_pf%livestemp_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         deadstemp_storage_to_xfer           =>    veg_pf%deadstemp_storage_to_xfer     , & ! Output:  [real(r8) (:)   ]
         livecrootp_storage_to_xfer          =>    veg_pf%livecrootp_storage_to_xfer    , & ! Output:  [real(r8) (:)   ]
         deadcrootp_storage_to_xfer          =>    veg_pf%deadcrootp_storage_to_xfer      & ! Output:  [real(r8) (:)   ]

         )

      ! set time steps
      dt = dtime_mod
      dayspyr = dayspyr_mod


      do fp = 1,num_soilp
         p = filter_soilp(fp)
         c = veg_pp%column(p)
         t = veg_pp%topounit(p)
         g = veg_pp%gridcell(p)

         if (stress_decid(ivt(p)) == 1._r8) then
            soilt = t_soisno(c,3)
            psi = soilpsi(c,3)

            ! onset gdd sum from Biome-BGC, v4.1.2
            crit_onset_gdd = exp(4.8_r8 + 0.13_r8*(annavg_t2m(p) - SHR_CONST_TKFRZ))


            ! update offset_counter and test for the end of the offset period
            if (offset_flag(p) == 1._r8) then
               ! decrement counter for offset period
               offset_counter(p) = offset_counter(p) - dt

               ! if this is the end of the offset_period, reset phenology
               ! flags and indices
               ! Restarted counters can be out of phase with the current timestep.

               ! A restarted counter that is not a multiple of dt steps past 0.
               ! CNOffsetLitterfall has not run yet, so keep the flag on and make
               ! this the normal final step. The next step hits 0.
               if (offset_counter(p) < 0.0_r8) then
                  offset_counter(p) = dt
               ! if this is the end of the offset_period, reset phenology
               ! flags and indices
               else if (offset_counter(p) == 0.0_r8) then
                  ! this code block was originally handled by call cn_offset_cleanup(p)
                  ! inlined during vectorization
                  offset_flag(p) = 0._r8
                  offset_counter(p) = 0._r8
                  dormant_flag(p) = 1._r8
                  days_active(p) = 0._r8

                  ! reset the previous timestep litterfall flux memory
                  prev_leafc_to_litter(p) = 0._r8
                  prev_frootc_to_litter(p) = 0._r8
               end if
            end if

            ! update onset_counter and test for the end of the onset period
            if (onset_flag(p) == 1.0_r8) then
               ! decrement counter for onset period
               onset_counter(p) = onset_counter(p) - dt

               ! if this is the end of the onset period, reset phenology
               ! flags and indices
               ! Restarted counters can be out of phase with the current timestep.

               ! A restarted counter that is not a multiple of dt steps past 0.
               ! CNOnsetGrowth has not run yet, so keep the flag on and make
               ! this the normal final step. The next step hits 0.
               if (onset_counter(p) < 0.0_r8) then
                  onset_counter(p) = dt
               ! if this is the end of the onset period, reset phenology
               ! flags and indices
               else if (onset_counter(p) == 0.0_r8) then
                  ! this code block was originally handled by call cn_onset_cleanup(p)
                  ! inlined during vectorization
                  onset_flag(p) = 0._r8
                  onset_counter(p) = 0._r8
                  ! set all transfer growth rates to 0.0
                  leafc_xfer_to_leafc(p)   = 0._r8
                  frootc_xfer_to_frootc(p) = 0._r8
                  leafn_xfer_to_leafn(p)   = 0._r8
                  frootn_xfer_to_frootn(p) = 0._r8
                  leafp_xfer_to_leafp(p)   = 0._r8
                  frootp_xfer_to_frootp(p) = 0._r8
                  livecrootc_xfer_to_livecrootc(p) = 0._r8
                  livecrootn_xfer_to_livecrootn(p) = 0._r8
                  livecrootp_xfer_to_livecrootp(p) = 0._r8
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemc_xfer_to_livestemc(p)   = 0._r8
                     deadstemc_xfer_to_deadstemc(p)   = 0._r8
                     deadcrootc_xfer_to_deadcrootc(p) = 0._r8
                     livestemn_xfer_to_livestemn(p)   = 0._r8
                     deadstemn_xfer_to_deadstemn(p)   = 0._r8
                     deadcrootn_xfer_to_deadcrootn(p) = 0._r8
                     livestemp_xfer_to_livestemp(p)   = 0._r8
                     deadstemp_xfer_to_deadstemp(p)   = 0._r8
                     deadcrootp_xfer_to_deadcrootp(p) = 0._r8
                  end if
                  ! set transfer pools to 0.0
                  leafc_xfer(p) = 0._r8
                  leafn_xfer(p) = 0._r8
                  leafp_xfer(p) = 0._r8
                  frootc_xfer(p) = 0._r8
                  frootn_xfer(p) = 0._r8
                  frootp_xfer(p) = 0._r8
                  livecrootc_xfer(p) = 0._r8
                  livecrootn_xfer(p) = 0._r8
                  livecrootp_xfer(p) = 0._r8
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemc_xfer(p) = 0._r8
                     livestemn_xfer(p) = 0._r8
                     livestemp_xfer(p) = 0._r8
                     deadstemc_xfer(p) = 0._r8
                     deadstemn_xfer(p) = 0._r8
                     deadstemp_xfer(p) = 0._r8
                     deadcrootc_xfer(p) = 0._r8
                     deadcrootn_xfer(p) = 0._r8
                     deadcrootp_xfer(p) = 0._r8
                  end if
               end if
            end if

            ! test for switching from dormant period to growth period
            if (dormant_flag(p) == 1._r8) then

               ! keep track of the number of freezing degree days in this
               ! dormancy period (only if the freeze flag has not previously been set
               ! for this dormancy period

               if (onset_gddflag(p) == 0._r8 .and. soilt < SHR_CONST_TKFRZ) onset_fdd(p) = onset_fdd(p) + fracday

               ! if the number of freezing degree days exceeds a critical value,
               ! then onset will require both wet soils and a critical soil
               ! temperature sum.  If this case is triggered, reset any previously
               ! accumulated value in onset_swi, so that onset now depends on
               ! the accumulated soil water index following the freeze trigger

               if (onset_fdd(p) > crit_onset_fdd) then
                  onset_gddflag(p) = 1._r8
                  onset_fdd(p) = 0._r8
                  onset_swi(p) = 0._r8
               end if

               ! if the freeze flag is set, and if the soil is above freezing
               ! then accumulate growing degree days for onset trigger

               if (onset_gddflag(p) == 1._r8 .and. soilt > SHR_CONST_TKFRZ) then
                  onset_gdd(p) = onset_gdd(p) + (soilt-SHR_CONST_TKFRZ)*fracday
               end if

               ! if soils are wet, accumulate soil water index for onset trigger
               if (psi >= soilpsi_on) onset_swi(p) = onset_swi(p) + fracday

               ! if critical soil water index is exceeded, set onset_flag, and
               ! then test for soil temperature criteria

               if (onset_swi(p) > crit_onset_swi) then
                  onset_flag(p) = 1._r8

                  ! only check soil temperature criteria if freeze flag set since
                  ! beginning of last dormancy.  If freeze flag set and growing
                  ! degree day sum (since freeze trigger) is lower than critical
                  ! value, then override the onset_flag set from soil water.

                  if (onset_gddflag(p) == 1._r8 .and. onset_gdd(p) < crit_onset_gdd) onset_flag(p) = 0._r8
               end if

               ! only allow onset if dayl > 6hrs
               if (onset_flag(p) == 1._r8 .and. dayl(g) <= PhenolParamsInst%crit_dayl_stress) then
                  onset_flag(p) = 0._r8
               end if
               ! Require cumulative precipitation threshold for onset
               ! Dahlin et al., Biogeosciences 2015.
               if (prec10(t) * 86400._r8 * 10._r8 < PhenolParamsInst%cumprec_onset .and. nu_com .eq. 'RD') then
                  onset_flag(p) = 0._r8
               end if

               ! if this is the beginning of the onset period
               ! then reset the phenology flags and indices

               if (onset_flag(p) == 1._r8) then
                  dormant_flag(p) = 0._r8
                  days_active(p) = 0._r8
                  onset_gddflag(p) = 0._r8
                  onset_fdd(p) = 0._r8
                  onset_gdd(p) = 0._r8
                  onset_swi(p) = 0._r8
                  onset_counter(p) = PhenolParamsInst%ndays_on * secspday

                  ! call subroutine to move all the storage pools into transfer pools,
                  ! where they will be transfered to displayed growth over the onset period.
                  ! this code was originally handled with call cn_storage_to_xfer(p)
                  ! inlined during vectorization

                  ! set carbon fluxes for shifting storage pools to transfer pools
                  leafc_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * leafc_storage(p)/dt
                  frootc_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * frootc_storage(p)/dt
                  livecrootc_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * livecrootc_storage(p)/dt
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemc_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * livestemc_storage(p)/dt
                     deadstemc_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * deadstemc_storage(p)/dt
                     deadcrootc_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * deadcrootc_storage(p)/dt
                     gresp_storage_to_xfer(p)      = PhenolParamsInst%fstor2tran * gresp_storage(p)/dt
                  end if

                  ! set nitrogen fluxes for shifting storage pools to transfer pools
                  leafn_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * leafn_storage(p)/dt
                  frootn_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * frootn_storage(p)/dt
                  livecrootn_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * livecrootn_storage(p)/dt
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemn_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * livestemn_storage(p)/dt
                     deadstemn_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * deadstemn_storage(p)/dt
                     deadcrootn_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * deadcrootn_storage(p)/dt
                  end if

                  ! set phosphorus fluxes for shifting storage pools to transfer pools
                  leafp_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * leafp_storage(p)/dt
                  frootp_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * frootp_storage(p)/dt
                  livecrootp_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * livecrootp_storage(p)/dt
                  if (woody(ivt(p)) >= 1.0_r8) then
                     livestemp_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * livestemp_storage(p)/dt
                     deadstemp_storage_to_xfer(p)  = PhenolParamsInst%fstor2tran * deadstemp_storage(p)/dt
                     deadcrootp_storage_to_xfer(p) = PhenolParamsInst%fstor2tran * deadcrootp_storage(p)/dt
                  end if

               end if

               ! test for switching from growth period to offset period
            else if (offset_flag(p) == 0._r8) then

               ! if soil water potential lower than critical value, accumulate
               ! as stress in offset soil water index

               if (psi <= soilpsi_off) then
                  offset_swi(p) = offset_swi(p) + fracday

                  ! if the offset soil water index exceeds critical value, and
                  ! if this is not the middle of a previously initiated onset period,
                  ! then set flag to start the offset period and reset index variables

                  if (offset_swi(p) >= crit_offset_swi .and. onset_flag(p) == 0._r8) offset_flag(p) = 1._r8

                  ! if soil water potential higher than critical value, reduce the
                  ! offset water stress index.  By this mechanism, there must be a
                  ! sustained period of water stress to initiate offset.

               else if (psi >= soilpsi_on) then
                  offset_swi(p) = offset_swi(p) - fracday
                  offset_swi(p) = max(offset_swi(p),0._r8)
               end if

               ! decrease freezing day accumulator for warm soil
               if (offset_fdd(p) > 0._r8 .and. soilt > SHR_CONST_TKFRZ) then
                  offset_fdd(p) = offset_fdd(p) - fracday
                  offset_fdd(p) = max(0._r8, offset_fdd(p))
               end if

               ! increase freezing day accumulator for cold soil
               if (soilt <= SHR_CONST_TKFRZ) then
                  offset_fdd(p) = offset_fdd(p) + fracday

                  ! if freezing degree day sum is greater than critical value, initiate offset
                  if (offset_fdd(p) > crit_offset_fdd .and. onset_flag(p) == 0._r8) offset_flag(p) = 1._r8
               end if

               ! force offset if daylength is < 6 hrs
               if (dayl(g) <= PhenolParamsInst%crit_dayl_stress) then
                  offset_flag(p) = 1._r8
               end if

               ! if this is the beginning of the offset period
               ! then reset flags and indices
               if (offset_flag(p) == 1._r8) then
                  offset_fdd(p) = 0._r8
                  offset_swi(p) = 0._r8
                  offset_counter(p) = PhenolParamsInst%ndays_off * secspday
                  prev_leafc_to_litter(p) = 0._r8
                  prev_frootc_to_litter(p) = 0._r8
               end if
            end if

            ! keep track of number of days since last dormancy for control on
            ! fraction of new growth to send to storage for next growing season

            if (dormant_flag(p) == 0.0_r8) then
               days_active(p) = days_active(p) + fracday
            end if

            ! calculate long growing season factor (lgsf)
            ! only begin to calculate a lgsf greater than 0.0 once the number
            ! of days active exceeds days/year.
            lgsf(p) = max(min((days_active(p)-dayspyr)/dayspyr, 1._r8),0._r8)

            ! set background litterfall rate, when not in the phenological offset period
            if (offset_flag(p) == 1._r8) then
               bglfr_leaf(p) = 0._r8
               bglfr_froot(p) = 0._r8
            else
               ! calculate the background litterfall rate (bglfr)
               ! in units 1/s, based on leaf longevity (yrs) and correction for long growing season

               bglfr_leaf(p)  = (1._r8/(leaf_long(ivt(p))*dayspyr*secspday))*lgsf(p)
               bglfr_froot(p) = (1._r8/(froot_long(ivt(p))*dayspyr*secspday))*lgsf(p)

            end if

            ! set background transfer rate when active but not in the phenological onset period
            if (onset_flag(p) == 1._r8) then
               bgtr(p) = 0._r8
            else
               ! the background transfer rate is calculated as the rate that would result
               ! in complete turnover of the storage pools in one year at steady state,
               ! once lgsf has reached 1.0 (after 730 days active).

               bgtr(p) = (1._r8/(dayspyr*secspday))*lgsf(p)

               ! set carbon fluxes for shifting storage pools to transfer pools

               leafc_storage_to_xfer(p)  = leafc_storage(p) * bgtr(p)
               frootc_storage_to_xfer(p) = frootc_storage(p) * bgtr(p)
               livecrootc_storage_to_xfer(p) = livecrootc_storage(p) * bgtr(p)
               if (woody(ivt(p)) >= 1.0_r8) then
                  livestemc_storage_to_xfer(p)  = livestemc_storage(p) * bgtr(p)
                  deadstemc_storage_to_xfer(p)  = deadstemc_storage(p) * bgtr(p)
                  deadcrootc_storage_to_xfer(p) = deadcrootc_storage(p) * bgtr(p)
                  gresp_storage_to_xfer(p)      = gresp_storage(p) * bgtr(p)
               end if

               ! set nitrogen fluxes for shifting storage pools to transfer pools
               leafn_storage_to_xfer(p)  = leafn_storage(p) * bgtr(p)
               frootn_storage_to_xfer(p) = frootn_storage(p) * bgtr(p)
               livecrootn_storage_to_xfer(p) = livecrootn_storage(p) * bgtr(p)
               if (woody(ivt(p)) >= 1.0_r8) then
                  livestemn_storage_to_xfer(p)  = livestemn_storage(p) * bgtr(p)
                  deadstemn_storage_to_xfer(p)  = deadstemn_storage(p) * bgtr(p)
                  deadcrootn_storage_to_xfer(p) = deadcrootn_storage(p) * bgtr(p)
               end if


               ! set phosphorus fluxes for shifting storage pools to transfer pools
               leafp_storage_to_xfer(p)  = leafp_storage(p) * bgtr(p)
               frootp_storage_to_xfer(p) = frootp_storage(p) * bgtr(p)
               livecrootp_storage_to_xfer(p) = livecrootp_storage(p) * bgtr(p)
               if (woody(ivt(p)) >= 1.0_r8) then
                  livestemp_storage_to_xfer(p)  = livestemp_storage(p) * bgtr(p)
                  deadstemp_storage_to_xfer(p)  = deadstemp_storage(p) * bgtr(p)
                  deadcrootp_storage_to_xfer(p) = deadcrootp_storage(p) * bgtr(p)
               end if
            end if

         end if ! end if stress deciduous

      end do ! end of pft loop

    end associate

  end subroutine CNStressDecidPhenology

  !-----------------------------------------------------------------------
  subroutine CropPhenology(num_pcropp, filter_pcropp, &
        crop_vars, canopystate_vars, cnstate_vars)

    ! !DESCRIPTION:
    ! Code from AgroIBIS to determine crop phenology and code from CN to
    ! handle CN fluxes during the phenological onset                       & offset periods.

    ! !USES:
      !$acc routine seq
    use pftvarcon        , only : ncorn, nscereal, nwcereal, nsoybean, gddmin, hybgdd
    use pftvarcon        , only : nwcerealirrig, nsoybeanirrig, ncornirrig, nscerealirrig
    use pftvarcon        , only : lfemerg, grnfill, mxmat, minplanttemp, planttemp
    use elm_varcon       , only : spval, secspday
    use CropType         , only : tcvp, tcvt, cst
    use elm_varctl       , only : fan_to_bgc_crop
    !
    ! !ARGUMENTS:
    integer                  , intent(in)    :: num_pcropp       ! number of prog crop patches in filter
    integer                  , intent(in)    :: filter_pcropp                                    (:) ! filter for prognostic crop patches
    type(crop_type)          , intent(inout) :: crop_vars
    type(canopystate_type)   , intent(in)    :: canopystate_vars
    type(cnstate_type)       , intent(inout) :: cnstate_vars
    !
    ! LOCAL VARAIBLES:
    integer kyr       ! current year
    integer kmo       !         month of year  (1, ..., 12)
    integer kda       !         day of month   (1, ..., 31)
    integer mcsec     !         seconds of day (0, ..., seconds/day)
    integer jday      ! julian day of the year
    integer fp,p      ! patch indices
    integer c         ! column indices
    integer g         ! gridcell indices
    integer h         ! hemisphere indices
    integer t         ! topographic indices
    integer idpp      ! number of days past planting
    real(r8) dayspyr  ! days per year
    real(r8) crmcorn  ! comparitive relative maturity for corn
    real(r8) ndays_on ! number of days to fertilize
    logical p_season  ! precipitation seasonal
    logical t_season  ! temperature seasonal
    logical no_season ! neither temperature or precipitation seasonal
    real(r8), parameter :: minrain = 0.1_r8    ! minimum rainfall for planting
    real(r8), parameter :: minwet = 0.2_r8     ! minimum fraction of saturation for planting
    real(r8), parameter :: maxwet = 0.8_r8     ! maximum fraction of saturation for planting
    real(r8) :: dt
    !------------------------------------------------------------------------

    associate(                                                                   &
         ivt                =>    veg_pp%itype                                 , & ! Input:  [integer  (:) ]  pft vegetation type

         leaf_long          =>    veg_vp%leaf_long                             , & ! Input:  [real(r8) (:) ]  leaf longevity (yrs)
         froot_long         =>    veg_vp%froot_long                            , & ! Input:  [real(r8) (:) ]  fine root longevity (yrs)

         leafcn             =>    veg_vp%leafcn                                , & ! Input:  [real(r8) (:) ]  leaf C:N (gC/gN)
         manunitro          =>    veg_vp%manunitro             , & ! Input: max manure to apply (kgN/m2)
         t_ref2m_min        =>    veg_es%t_ref2m_min           , & ! Input:  [real(r8) (:) ]  daily minimum of average 2 m height surface air temperature (K)
         t10                =>    veg_es%t_a10                 , & ! Input:  [real(r8) (:) ]  10-day running mean of the 2 m temperature (K)
         a5tmin             =>    veg_es%t_a5min               , & ! Input:  [real(r8) (:) ]  5-day running mean of min 2-m temperature
         a10tmin            =>    veg_es%t_a10min              , & ! Input:  [real(r8) (:) ]  10-day running mean of min 2-m temperature
         gdd020             =>    veg_es%gdd020                , & ! Input:  [real(r8) (:) ]  20 yr mean of gdd0
         gdd820             =>    veg_es%gdd820                , & ! Input:  [real(r8) (:) ]  20 yr mean of gdd8
         gdd1020            =>    veg_es%gdd1020               , & ! Input:  [real(r8) (:) ]  20 yr mean of gdd10
         fertnitro          =>    crop_vars%fertnitro_patch    , & ! Input:  [real(r8) (:) ]  max N fertilizer to be applied in total (kgN/m2)
         fertphosp          =>    crop_vars%fertphosp_patch    , & ! Input:  [real(r8) (:) ]  max P fertilizer to be applied in total (kgP/m2)
         hui                =>    crop_vars%gddplant_patch                     , & ! Input:  [real(r8) (:) ]  gdd since planting (gddplant)
         leafout            =>    crop_vars%gddtsoi_patch                      , & ! Input:  [real(r8) (:) ]  gdd from top soil layer temperature

         tlai               =>    canopystate_vars%tlai_patch                  , & ! Input:  [real(r8) (:) ]  one-sided leaf area index, no burying by snow

         idop               =>    cnstate_vars%idop_patch                      , & ! Output: [integer  (:) ]  date of planting
         harvdate           =>    crop_vars%harvdate_patch                     , & ! Output: [integer  (:) ]  harvest date
         tilldate           =>    crop_vars%tilldate_patch                     , & ! Output: [integer  (:) ]  tillage date
         croplive           =>    crop_vars%croplive_patch                     , & ! Output: [logical  (:) ]  Flag, true if planted, not harvested
         cropplant          =>    crop_vars%cropplant_patch                    , & ! Output: [logical  (:) ]  Flag, true if crop may be planted
         istilled           =>    crop_vars%istilled_patch                     , & ! Output: [logical  (:) ]  Flag, true if tillage performed
         gddmaturity        =>    cnstate_vars%gddmaturity_patch               , & ! Output: [real(r8) (:) ]  gdd needed to harvest
         huileaf            =>    cnstate_vars%huileaf_patch                   , & ! Output: [real(r8) (:) ]  heat unit index needed from planting to leaf emergence
         huigrain           =>    cnstate_vars%huigrain_patch                  , & ! Output: [real(r8) (:) ]  same to reach vegetative maturity
         cumvd              =>    cnstate_vars%cumvd_patch                     , & ! Output: [real(r8) (:) ]  cumulative vernalization d?ependence?
         hdidx              =>    cnstate_vars%hdidx_patch                     , & ! Output: [real(r8) (:) ]  cold hardening index?
         lt50               =>    crop_vars%lt50_patch                         , & ! Output: [integer  (:) ]  the lethal temperature at which 50% of the individuals are damaged
         wdd                =>    crop_vars%wdd_patch                          , & ! Output: [integer  (:) ]  winter wheat weighted cumulated degree days
         rateh              =>    crop_vars%rateh_patch                        , & ! Output: [integer  (:) ]  increase of tolerance caused by cold hardening index
         rated              =>    crop_vars%rated_patch                        , & ! Output: [integer  (:) ]  loss of tolerance caused by dehardening
         rates              =>    crop_vars%rates_patch                        , & ! Output: [integer  (:) ]  loss of tolerance caused by low temperature
         rater              =>    crop_vars%rater_patch                        , & ! Output: [integer  (:) ]  loss of tolerance caused by respiration under snow
         fsurv              =>    crop_vars%fsurv_patch                        , & ! Output: [integer  (:) ]  winter wheat survival rate
         accfsurv           =>    crop_vars%accfsurv_patch                     , & ! Output: [integer  (:) ]  accumulated winter wheat survival rate
         countfsurv         =>    crop_vars%countfsurv_patch                   , & ! Output: [integer  (:) ]  count of accumulated winter wheat survival rate
         vf                 =>    crop_vars%vf_patch                           , & ! Output: [real(r8) (:) ]  vernalization factor
         bglfr_leaf         =>    cnstate_vars%bglfr_leaf_patch                , & ! Output: [real(r8) (:) ]  background leaf litterfall rate (1/s)
         bglfr_froot        =>    cnstate_vars%bglfr_froot_patch               , & ! Output: [real(r8) (:) ]  background fine root litterfall rate (1/s)
         bgtr               =>    cnstate_vars%bgtr_patch                      , & ! Output: [real(r8) (:) ]  background transfer growth rate (1/s)
         lgsf               =>    cnstate_vars%lgsf_patch                      , & ! Output: [real(r8) (:) ]  long growing season factor [0-1]
         onset_flag         =>    cnstate_vars%onset_flag_patch                , & ! Output: [real(r8) (:) ]  onset flag
         offset_flag        =>    cnstate_vars%offset_flag_patch               , & ! Output: [real(r8) (:) ]  offset flag
         onset_counter      =>    cnstate_vars%onset_counter_patch             , & ! Output: [real(r8) (:) ]  onset counter
         offset_counter     =>    cnstate_vars%offset_counter_patch            , & ! Output: [real(r8) (:) ]  offset counter

         leafc_xfer         =>    veg_cs%leafc_xfer            , & ! Output: [real(r8) (:) ]  (gC/m2)   leaf C transfer

         crop_seedc_to_leaf =>    veg_cf%crop_seedc_to_leaf     , & ! Output: [real(r8) (:) ]  (gC/m2/s) seed source to PFT-level

         fert_counter       =>    veg_nf%fert_counter         , & ! Output: [real(r8) (:) ]  >0 fertilize; <=0 not (seconds)
         leafn_xfer         =>    veg_ns%leafn_xfer          , & ! Output: [real(r8) (:) ]  (gN/m2)   leaf N transfer
         crop_seedn_to_leaf =>    veg_nf%crop_seedn_to_leaf   , & ! Output: [real(r8) (:) ]  (gN/m2/s) seed source to PFT-level
         crpyld             =>    crop_vars%crpyld_patch                       , & ! Output: [real(r8) ):)]  harvested crop (bu/acre)
         dmyield            =>    crop_vars%dmyield_patch                      , & ! Output: [real(r8) ):)]  dry matter harvested crop (t/ha)
         !NEW TO MASTER
         leafcp             =>    veg_vp%leafcp                                , & ! Input:  [real(r8) (:) ]  leaf C:P (gC/gP)
         leafp_xfer         =>    veg_ps%leafp_xfer        , & ! Output: [real(r8) (:) ]  (gP/m2)   leaf P transfer
         crop_seedp_to_leaf =>    veg_pf%crop_seedp_to_leaf , & ! Output: [real(r8) (:) ]  (gP/m2/s) seed source to PFT-level
         synthfert          =>    veg_nf%synthfert          , & ! Output: [real(r8) (:) ]  (gN/m2/s) fertilizer applied each timestep
         manure             =>    veg_nf%manure             , & ! Output: [real(r8) (:) ]  (gN/m2/s) manure applied each timestep
         fert_p             =>    veg_pf%fert_p             , & ! Output: [real(r8) (:) ]  (gP/m2/s) P fertilizer applied each timestep
         cvt                =>    crop_vars%cvt_patch                     , & ! Output:  [real(r8) ):)]  exp weighted moving average average CV precip
         cvp                =>    crop_vars%cvp_patch                     , & ! Output:  [real(r8) ):)]  exp weighted moving average average CV temp
         xt_bar             =>    crop_vars%xt_bar_patch                  , & ! Output:  [real(r8) ):)]  exp weighted moving average average monthly temp
         plantmonth         =>    crop_vars%plantmonth_patch              , & ! Output:  [real(r8) ):)]  plant month
         plantday           =>    crop_vars%plantday_patch                , & ! Output:  [real(r8) ):)]  plant day
         harvday            =>    crop_vars%harvday_patch                 , & ! Ouptut:  [real(r8) ):)]  harvest day
         cphase             =>    crop_vars%cphase_patch                  , & ! Output:  [real(r8) (:)]  phenology phase
         forc_rain          =>    top_af%rain                             , & ! Input:   [real(r8) (:)]  rainfall rate
         wf2                =>    col_ws%wf2                                & ! Output:  [real(r8) (:)]  soil water as frac. of whc for top 0.17 m
         )

      ! get time info
      !NEED TO FIX!
      dt = dtime_mod
      dayspyr = dayspyr_mod
      kyr = year_curr
      kda = day_curr
      kmo = mon_curr
      mcsec = secs_curr
      jday  = jday_mod

      ndays_on = 20._r8 ! number of days to fertilize

      do fp = 1, num_pcropp
         p = filter_pcropp(fp)
         c = veg_pp%column(p)
         g = veg_pp%gridcell(p)
         t = veg_pp%topounit(p)
         h = inhemi(p)

         ! background litterfall and transfer rates; long growing season factor

         bglfr_leaf(p)  = 0._r8 ! this value changes later in a crop's life cycle
         bglfr_froot(p) = 0._r8 ! this value changes later in a crop's life cycle
         bgtr(p)  = 0._r8
         lgsf(p)  = 0._r8

         ! B.Drewniak - zero our yield calculator
         crpyld(p)  = 0._r8
         dmyield(p) = 0._r8

         ! ---------------------------------
         ! from AgroIBIS subroutine planting
         ! ---------------------------------

         ! in order to allow a crop to be planted only once each year
         ! initialize cropplant = .false., but hold it = .true. through the end of the year

         ! initialize other variables that are calculated for crops
         ! on an annual basis in cropresidue subroutine

         if ( jday == jdayyrstart(h) .and. mcsec == 0 )then

            ! make sure variables aren't changed at beginning of the year
            ! for a crop that is currently planted (e.g. winter temperate cereal)

            if (.not. croplive(p))  then
               cropplant(p) = .false.
               istilled(p)  = .false.
               idop(p)      = NOT_Planted
               plantday(p)  = NOT_Planted
               ! Preserve a wrapped post-harvest tillage date of 1 at year start;
               ! clearing it would skip tillage scheduled for day 1.
               if (tilldate(p) /= jday) tilldate(p) = NOT_Tilled

               ! keep next for continuous, annual winter temperate cereal type crop;
               ! if we removed elseif,
               ! winter cereal grown continuously would amount to a cereal/fallow
               ! rotation because cereal would only be planted every other year

            else if (croplive(p) .and. (ivt(p) == nwcereal .or. ivt(p) == nwcerealirrig)) then
               cropplant(p) = .false.
               istilled(p)  = .false.
               !           else ! not possible to have croplive and ivt==cornORsoy? (slevis)
               ! keep next for precip based annual crop that may be planted in
               ! January in the SH to prevent from cereal/fallow rotation
            else if (croplive(p) .and. cvp(p) > 0.4_r8) then
               cropplant(p) = .false.
               istilled(p)  = .false.
            end if

         end if

         if ( (.not. croplive(p)) .and. (.not. cropplant(p)) ) then

            ! gdd needed for * chosen crop and a likely hybrid (for that region) *
            ! to reach full physiological maturity

            ! based on accumulated seasonal average growing degree days from
            ! April 1 - Sept 30 (inclusive)
            ! for corn and soybeans in the United States -
            ! decided upon by what the typical average growing season length is
            ! and the gdd needed to reach maturity in those regions

            ! first choice is used for spring temperate cereal and/or soybeans and maize

            ! slevis: ibis reads xinpdate in io.f from control.crops.nc variable name 'plantdate'
            !         According to Chris Kucharik, the dataset of
            !         xinpdate was generated from a previous model run at 0.5 deg resolution

            ! winter temperate cereal : use gdd0 as a limit to plant winter cereal

            if (ivt(p) == nwcereal .or. ivt(p) == nwcerealirrig) then

               ! add check to only plant winter cereal after other crops (soybean, maize)
               ! have been harvested

               ! *** remember order of planting is crucial - in terms of which crops you want
               ! to be grown in what order ***

               ! in this case, corn or soybeans are assumed to be planted before
               ! cereal would be in any particular year that both patches are allowed
               ! to grow in the same grid cell (e.g., double-cropping)

               ! slevis: harvdate below needs cropplant(p) above to be cropplant(p,ivt(p))
               !         where ivt(p) has rotated to winter cereal because
               !         cropplant through the end of the year for a harvested crop.
               !         Also harvdate(p) should be harvdate(p,ivt(p)) and should be
               !         updated on Jan 1st instead of at harvest (slevis)
               if (a5tmin(p)             /= spval                  .and. &
                    a5tmin(p)             <= minplanttemp(ivt(p))   .and. &
                    jday                  >= minplantjday(ivt(p),h) .and. &
                    (gdd020(p)            /= spval                  .and. &
                    gdd020(p)             >= gddmin(ivt(p)))) then

                  cumvd(p)       = 0._r8
                  hdidx(p)       = 0._r8
                  lt50(p)        = -5._r8
                  wdd(p)         = 0._r8
                  rateh(p)       = 0._r8
                  rated(p)       = 0._r8
                  rater(p)       = 0._r8
                  rates(p)       = 0._r8
                  fsurv(p)       = 1._r8
                  accfsurv(p)    = 1._r8
                  countfsurv(p)  = 1._r8
                  vf(p)          = 0._r8
                  croplive(p)    = .true.
                  cropplant(p)   = .true.
                  istilled(p)    = .false.
                  idop(p)        = jday
                  plantday(p)    = jday
                  tilldate(p)    = jday
                  harvdate(p)    = NOT_Harvested
                  harvday(p)     = NOT_Harvested
                  gddmaturity(p) = hybgdd(ivt(p))
                  leafc_xfer(p)  = 1._r8 ! initial seed at planting to appear
                  leafn_xfer(p)  = leafc_xfer(p) / leafcn(ivt(p)) ! with onset
                  crop_seedc_to_leaf(p) = leafc_xfer(p)/dt
                  crop_seedn_to_leaf(p) = leafn_xfer(p)/dt

                  leafp_xfer(p)  = leafc_xfer(p) / leafcp(ivt(p)) ! with onset
                  crop_seedp_to_leaf(p) = leafp_xfer(p)/dt

                  ! latest possible date to plant winter cereal and after all other
                  ! crops were harvested for that year

               else if (jday       >=  maxplantjday(ivt(p),h) .and. &
                    gdd020(p)  /= spval                   .and. &
                    gdd020(p)  >= gddmin(ivt(p))) then

                  cumvd(p)       = 0._r8
                  hdidx(p)       = 0._r8
                  lt50(p)        = -5._r8
                  wdd(p)         = 0._r8
                  rateh(p)       = 0._r8
                  rated(p)       = 0._r8
                  rater(p)       = 0._r8
                  rates(p)       = 0._r8
                  fsurv(p)       = 1._r8
                  accfsurv(p)    = 1._r8
                  countfsurv(p)  = 1._r8
                  vf(p)          = 0._r8
                  croplive(p)    = .true.
                  cropplant(p)   = .true.
                  istilled(p)    = .false.
                  idop(p)        = jday
                  plantday(p)    = jday
                  tilldate(p)    = jday
                  harvday(p)     = NOT_Harvested
                  harvdate(p)    = NOT_Harvested
                  gddmaturity(p) = hybgdd(ivt(p))
                  leafc_xfer(p)  = 1._r8 ! initial seed at planting to appear
                  leafn_xfer(p)  = leafc_xfer(p) / leafcn(ivt(p)) ! with onset
                  crop_seedc_to_leaf(p) = leafc_xfer(p)/dt
                  crop_seedn_to_leaf(p) = leafn_xfer(p)/dt

                  leafp_xfer(p)  = leafc_xfer(p) / leafcp(ivt(p)) ! with onset
                  crop_seedp_to_leaf(p) = leafp_xfer(p)/dt
               else
                  gddmaturity(p) = 0._r8
               end if

            else ! not winter cereal... slevis: added distinction between NH and SH
               ! slevis: The idea is that jday will equal idop sooner or later in the year
               !         while the gdd part is either true or false for the year.
               ! Assign seasonality - either temperature or precipitation
               t_season = .false.
               p_season = .false.
               no_season = .false.
               if (cvp(p) > tcvp) then        ! precipitation CV indicator
                  if (cvt(p) >= tcvt) then    ! Both temperature and precip seasonality
                     if (minval(xt_bar(p,:)) .lt. cst)then ! cold season exists (i.e., min temp below 10 deg C)
                        t_season = .true.
                     else                            ! no cold season
                        p_season = .true.
                     end if
                  else                     ! precipitation seasonality
                     p_season = .true.
                  end if
               else if (cvt(p) >= tcvt) then   ! temperature seasonality
                  t_season = .true.
               else                        ! no seasonality at all - tropics
                  no_season = .true.
               end if

               if (kmo .eq. plantmonth(p)               .and. &
                    gdd820(p) /= spval                  .and. &
                    gdd820(p) >= gddmin(ivt(p))) then
                  ! also require reasonable soil moisture to plant
                  ! between 0.2 (dry) and 0.8 (wet) saturation in top soil
                  ! layers
                  if ( (wf2(c) .ge. minwet .and. wf2(c) .le. maxwet)  .and. &
                    (t_season                                  .and. &
                    t10(p) /= spval .and. a10tmin(p) /= spval  .and. &
                    t10(p)     > planttemp(ivt(p))             .and. &
                    a10tmin(p) > minplanttemp(ivt(p)))               &
                                                               .or.  &
                    (p_season                                  .and. &
                    forc_rain(t) .gt. minrain/dt)                    &  ! rain threshold to trigger
                                                               .or.  &  ! the beginnig of rain season
                    (no_season)) then


                     ! impose limit on growing season length needed
                     ! for crop maturity - for cold weather constraints
                     croplive(p)  = .true.
                     cropplant(p) = .true.
                     istilled(p)  = .false.
                     idop(p)      = jday
                     plantday(p)  = jday
                     tilldate(p)  = jday
                     harvday(p)   = NOT_Harvested
                     harvdate(p)  = NOT_Harvested

                     ! go a specified amount of time before/after
                     ! climatological date
                     if (ivt(p)==nsoybean .or. ivt(p) == nsoybeanirrig) gddmaturity(p)=min(gdd1020(p),hybgdd(ivt(p)))
                     if (ivt(p)==ncorn .or. ivt(p)==ncornirrig) then
                        gddmaturity(p)=max(950._r8, min(gdd820(p)*0.85_r8, hybgdd(ivt(p))))
                        gddmaturity(p)=max(950._r8, min(gddmaturity(p)+150._r8,1850._r8))
                     end if
                     if (ivt(p)==nscereal .or. ivt(p) == nscerealirrig) gddmaturity(p)=min(gdd020(p),hybgdd(ivt(p)))

                     leafc_xfer(p) = 1._r8 ! initial seed at planting to appear
                     leafn_xfer(p) = leafc_xfer(p) / leafcn(ivt(p)) ! with onset
                     crop_seedc_to_leaf(p) = leafc_xfer(p)/dt
                     crop_seedn_to_leaf(p) = leafn_xfer(p)/dt

                     leafp_xfer(p) = leafc_xfer(p) / leafcp(ivt(p)) ! with onset
                     crop_seedp_to_leaf(p) = leafp_xfer(p)/dt
                  end if
                     ! If hit the next month (outside planting month) -- go ahead and plant
               else if (kmo .eq. (plantmonth(p) + 1) .and. gdd820(p) > 0._r8 .and. &
                    gdd820(p) /= spval ) then
                  croplive(p)  = .true.
                  cropplant(p) = .true.
                  istilled(p)  = .false.
                  idop(p)      = jday
                  plantday(p)  = jday
                  tilldate(p)  = jday
                  harvday(p)   = NOT_Harvested
                  harvdate(p)  = NOT_Harvested

                  if (ivt(p)==nsoybean .or. ivt(p) == nsoybeanirrig) gddmaturity(p)=min(gdd1020(p),hybgdd(ivt(p)))
                  if (ivt(p)==ncorn .or. ivt(p)==ncornirrig) then
                          gddmaturity(p)=max(950._r8, min(gdd820(p)*0.85_r8, hybgdd(ivt(p))))
                  end if
                  if (ivt(p)==nscereal .or. ivt(p) == nscerealirrig) gddmaturity(p)=min(gdd020(p),hybgdd(ivt(p)))

                  leafc_xfer(p) = 1._r8 ! initial seed at planting to appear
                  leafn_xfer(p) = leafc_xfer(p) / leafcn(ivt(p)) ! with onset
                  crop_seedc_to_leaf(p) = leafc_xfer(p)/dt
                  crop_seedn_to_leaf(p) = leafn_xfer(p)/dt

                  leafp_xfer(p) = leafc_xfer(p) / leafcp(ivt(p)) ! with onset
                  crop_seedp_to_leaf(p) = leafp_xfer(p)/dt
               else
                  gddmaturity(p) = 0._r8
               end if
            end if ! crop pft distinction

            ! crop phenology (gdd thresholds) controlled by gdd needed for
            ! maturity (physiological) which is based on the average gdd
            ! accumulation and hybrids in United States from April 1 - Sept 30

            ! calculate threshold from phase 1 to phase 2:
            ! threshold for attaining leaf emergence (based on fraction of
            ! gdd(i) -- climatological average)
            ! Hayhoe and Dwyer, 1990, Can. J. Soil Sci 70:493-497
            ! Carlson and Gage, 1989, Agric. For. Met., 45: 313-324
            ! J.T. Ritchie, 1991: Modeling Plant and Soil systems

            huileaf(p) = lfemerg(ivt(p)) * gddmaturity(p) ! 3-7% in cereal

            ! calculate threshhold from phase 2 to phase 3:
            ! from leaf emergence to beginning of grain-fill period
            ! this hypothetically occurs at the end of tassling, not the beginning
            ! tassel initiation typically begins at 0.5-0.55 * gddmaturity

            ! calculate linear relationship between huigrain fraction and relative
            ! maturity rating for maize

            if (ivt(p) == ncorn .or. ivt(p)==ncornirrig) then
               ! the following estimation of crmcorn from gddmaturity is based on a linear
               ! regression using data from Pioneer-brand corn hybrids (Kucharik, 2003,
               ! Earth Interactions 7:1-33: fig. 2)
               crmcorn = max(73._r8, min(135._r8, (gddmaturity(p)+ 53.683_r8)/13.882_r8))

               ! the following adjustment of grnfill based on crmcorn is based on a tuning
               ! of Agro-IBIS to give reasonable results for max LAI and the seasonal
               ! progression of LAI growth (pers. comm. C. Kucharik June 10, 2010)
               huigrain(p) = -0.002_r8  * (crmcorn - 73._r8) + grnfill(ivt(p))

               huigrain(p) = min(max(huigrain(p), grnfill(ivt(p))-0.1_r8), grnfill(ivt(p)))
               huigrain(p) = huigrain(p) * gddmaturity(p)     ! Cabelguenne et
            else
               huigrain(p) = grnfill(ivt(p)) * gddmaturity(p) ! al. 1999
            end if

         end if ! crop not live nor planted

         ! ----------------------------------
         ! from AgroIBIS subroutine phenocrop
         ! ----------------------------------

         ! all of the phenology changes are based on the total number of gdd needed
         ! to change to the next phase - based on fractions of the total gdd typical
         ! for  that region based on the April 1 - Sept 30 window of development

         ! crop phenology (gdd thresholds) controlled by gdd needed for
         ! maturity (physiological) which is based on the average gdd
         ! accumulation and hybrids in United States from April 1 - Sept 30

         ! Phase 1: Planting to leaf emergence (now in CNAllocation)
         ! Phase 2: Leaf emergence to beginning of grain fill (general LAI accumulation)
         ! Phase 3: Grain fill to physiological maturity and harvest (LAI decline)
         ! Harvest: if gdd past grain fill initiation exceeds limit
         ! or number of days past planting reaches a maximum, the crop has
         ! reached physiological maturity and plant is harvested;
         ! crop could be live or dead at this stage - these limits
         ! could lead to reaching physiological maturity or determining
         ! a harvest date for a crop killed by an early frost (see next comments)
         ! --- --- ---
         ! keeping comments without the code (slevis):
         ! if minimum temperature, t_ref2m_min <= freeze kill threshold, tkill
         ! for 3 consecutive days and lai is above a minimum,
         ! plant will be damaged/killed. This function is more for spring freeze events
         ! or for early fall freeze events

         ! spring temperate cereal is affected by this, winter cereal kill function
         ! is determined in crops.f - is a more elaborate function of
         ! cold hardening of the plant

         ! currently simulates too many grid cells killed by freezing temperatures

         ! removed on March 12 2002 - C. Kucharik
         ! until it can be a bit more refined, or used at a smaller scale.
         ! we really have no way of validating this routine
         ! too difficult to implement on 0.5 degree scale grid cells
         ! --- --- ---

         onset_flag(p)  = 0._r8 ! CN terminology to trigger certain
         offset_flag(p) = 0._r8 ! carbon and nitrogen transfers

         if (croplive(p)) then
            cphase(p) = 1._r8

            ! call vernalization if winter temperate cereal planted, living, and the
            ! vernalization factor is not 1;
            ! vf affects the calculation of gddtsoi & gddplant

            ! Modifications based on Yaqiong Lu et al., 2017 in Geosci. Model Dev.
            if (vf(p) /= 1._r8 .and. (ivt(p) == nwcereal .or. ivt(p) == nwcerealirrig) .and. hui(p) < 0.7_r8*huigrain(p)) then
               call vernalization(p, cnstate_vars, crop_vars)
            end if

            if (ivt(p) == nwcereal .or. ivt(p) == nwcerealirrig) then
               call coldtolerance(p, cnstate_vars, crop_vars)
            end if

            ! days past planting may determine harvest

            if (jday >= idop(p)) then
               idpp = jday - idop(p)
            else
               idpp = int(dayspyr) + jday - idop(p)
            end if

            ! onset_counter initialized to zero when .not. croplive
            ! offset_counter relevant only at time step of harvest

            onset_counter(p) = onset_counter(p) - dt

            ! enter phase 2 onset for one time step:
            ! transfer seed carbon to leaf emergence

            if (leafout(p) >= huileaf(p) .and. hui(p) < huigrain(p) .and. idpp < mxmat(ivt(p))) then
               cphase(p) = 2._r8
               if (abs(onset_counter(p)) > 1.e-6_r8) then
                  onset_flag(p)    = 1._r8
                  onset_counter(p) = dt
                  fert_counter(p)  = ndays_on * secspday
                  fert_p(p) = fertphosp(p)  / fert_counter(p)
                  synthfert(p) = fertnitro(p)  / fert_counter(p)
                  if (.not. fan_to_bgc_crop) then
                     manure(p) = (manunitro(ivt(p)) * 1000._r8) / fert_counter(p)
                  else
                     ! CLM default manure not used; FAN determines the application.
                     manure(p) = 0.0_r8
                  end if
               else
                  ! this ensures no re-entry to onset of phase2
                  ! b/c onset_counter(p) = onset_counter(p) - dt
                  ! at every time step

                  onset_counter(p) = dt
               end if

               ! enter harvest for one time step:
               ! - transfer live biomass to litter and to crop yield
               ! - send xsmrpool to the atmosphere
               ! if onset and harvest needed to last longer than one timestep
               ! the onset_counter would change from dt and you'd need to make
               ! changes to the offset subroutine below

            else if (hui(p) >= gddmaturity(p) .or. idpp >= mxmat(ivt(p))) then
               if (harvdate(p) >= NOT_Harvested) then
                  harvdate(p) = jday
                  istilled(p) = .false.
                  ! Schedule post-harvest tillage for the next day, wrapping at
                  ! year end. Planting-day and post-harvest tillage are distinct
                  ! operations.
                  tilldate(p) = mod(jday, nint(dayspyr)) + 1
               end if
               if (harvday(p) >= NOT_Harvested) harvday(p) = jday
               croplive(p) = .false.     ! no re-entry in greater if-block
               cphase(p) = 4._r8
               if (tlai(p) > 0._r8) then ! plant had emerged before harvest
                  offset_flag(p) = 1._r8
                  offset_counter(p) = dt
               else                      ! plant never emerged from the ground
                  crop_seedc_to_leaf(p) = crop_seedc_to_leaf(p) - leafc_xfer(p)/dt
                  crop_seedn_to_leaf(p) = crop_seedn_to_leaf(p) - leafn_xfer(p)/dt
                  crop_seedp_to_leaf(p) = crop_seedp_to_leaf(p) - leafp_xfer(p)/dt
                  leafc_xfer(p) = 0._r8  ! revert planting transfers
                  leafn_xfer(p) = leafc_xfer(p) / leafcn(ivt(p))
                  leafp_xfer(p) = leafc_xfer(p) / leafcp(ivt(p))
               end if

               ! enter phase 3 while previous criteria fail and next is true;
               ! in terms of order, phase 3 occurs before harvest, but when
               ! harvest *can* occur, we want it to have first priority.
               ! AgroIBIS uses a complex formula for lai decline.
               ! Use CN's simple formula at least as a place holder (slevis)

            else if (hui(p) >= huigrain(p)) then
               cphase(p) = 3._r8
               bglfr_leaf(p)  = 1._r8/(leaf_long(ivt(p))*dayspyr*secspday)
               bglfr_froot(p) = 1._r8/(froot_long(ivt(p))*dayspyr*secspday)
            end if

            ! continue fertilizer application while in phase 2;
            ! assumes that onset of phase 2 took one time step only

            if (fert_counter(p) <= 0._r8) then
               synthfert(p) = 0._r8
               manure(p) = 0._r8
               fert_p(p) = 0._r8
            else ! continue same fert application every timestep
               fert_counter(p) = fert_counter(p) - dt
            end if

         else   ! crop not live
            ! next 2 lines conserve mass if leaf*_xfer > 0 due to interpinic
            crop_seedc_to_leaf(p) = crop_seedc_to_leaf(p) - leafc_xfer(p)/dt
            crop_seedn_to_leaf(p) = crop_seedn_to_leaf(p) - leafn_xfer(p)/dt
            crop_seedp_to_leaf(p) = crop_seedp_to_leaf(p) - leafp_xfer(p)/dt
            onset_counter(p) = 0._r8
            leafc_xfer(p) = 0._r8
            leafn_xfer(p) = leafc_xfer(p) / leafcn(ivt(p))
            leafp_xfer(p) = leafc_xfer(p) / leafcp(ivt(p))
         end if ! croplive

      end do ! prognostic crops loop

    end associate

  end subroutine CropPhenology

!-----------------------------------------------------------------------
  subroutine PerennialCropPhenology(num_ppercropp, filter_ppercropp, &
       crop_vars, cnstate_vars)

    ! !DESCRIPTION:
    ! Code based on ORCHIDEE-MICT-BIOENERGY model (Li et al., 2018)
    ! !USES:
    use shr_const_mod    , only : SHR_CONST_TKFRZ
    use elm_time_manager , only : get_curr_calday, get_days_per_year
    use pftvarcon        , only : gddmin, hybgdd, lfemerg, baset, nsugarcane, nsugarcaneirrig
    use pftvarcon        , only : minplanttemp, planttemp, senestemp, min_days_senes
    use elm_varcon       , only : spval, secspday
    use elm_varctl       , only : fan_to_bgc_crop
    !
    ! !ARGUMENTS:
    integer              , intent(in)    :: num_ppercropp       ! number of prog perennial crop patches in filter
    integer              , intent(in)    :: filter_ppercropp(:) ! filter for prognostic perennial crop patches
    type(crop_type)      , intent(inout) :: crop_vars
    type(cnstate_type)   , intent(inout) :: cnstate_vars
    !
    ! LOCAL VARAIBLES:
    integer jday      ! julian day of the year
    integer fp,p      ! patch indices
    integer c         ! column indices
    integer g         ! gridcell indices
    integer h         ! hemisphere indices
    integer t         ! topographic indices
    real(r8) dayspyr  ! days per year
    real(r8) ndays_on ! number of days to fertilize
    real(r8):: soilt
    real(r8):: dt
    !------------------------------------------------------------------------

    associate(                                                          &
         ivt                =>    veg_pp%itype                        , & ! Input:  [integer  (:) ]  pft vegetation type

         t_soisno           =>    col_es%t_soisno                     , & ! Input:  [real(r8) (:,:) ]  soil temperature (Kelvin)  (-nlevsno+1:nlevgrnd)

         leaf_long          =>    veg_vp%leaf_long                    , & ! Input:  [real(r8) (:) ]  leaf longevity (yrs)
         froot_long         =>    veg_vp%froot_long                   , & ! Input:  [real(r8) (:) ]  fine root longevity (yrs)
         leafcn             =>    veg_vp%leafcn                       , & ! Input:  [real(r8) (:) ]  leaf C:N (gC/gN)
         leafcp             =>    veg_vp%leafcp                       , & ! Input:  [real(r8) (:) ]  leaf C:P (gC/gP)
         manunitro          =>    veg_vp%manunitro                    , & ! Input: max manure to apply (kgN/m2)
         t10                =>    veg_es%t_a10                        , & ! Input:  [real(r8) (:) ]  10-day running mean of the 2 m temperature (K)
         a10tmin            =>    veg_es%t_a10min                     , & ! Input:  [real(r8) (:) ]  10-day running mean of min 2-m temperature
         t_ref2m_min_inst   =>    veg_es%t_ref2m_min_inst             , & ! Input:  [real(r8) (:) ]  instantaneous daily min of average 2 m height surface air temp (K)
         t_ref2m_max_inst   =>    veg_es%t_ref2m_max_inst             , & ! Input:  [real(r8) (:) ]  instantaneous daily max of average 2 m height surface air temp (K)
         fertnitro          =>    crop_vars%fertnitro_patch           , & ! Input:  [real(r8) (:) ]  max fertilizer to be applied in total (kgN/m2)
         fertphosp          =>    crop_vars%fertphosp_patch           , & ! Input:  [real(r8) (:) ]  max P fertilizer to be applied in total (kgP/m2)

         harvdate           =>    crop_vars%harvdate_patch            , & ! Output: [integer  (:) ]  harvest date
         harvday            =>    crop_vars%harvday_patch             , & ! Ouptut: [real(r8) (:) ]  harvest day
         istilled           =>    crop_vars%istilled_patch            , & ! Output: [logical  (:) ]  Flag, true if tillage performed
         tilldate           =>    crop_vars%tilldate_patch            , & ! Output: [integer  (:) ]  tillage date
         croplive           =>    crop_vars%croplive_patch            , & ! Output: [logical  (:) ]  Flag, true if planted, not harvested
         crpyld             =>    crop_vars%crpyld_patch              , & ! Output: [real(r8) ):) ]  harvested crop (bu/acre)
         dmyield            =>    crop_vars%dmyield_patch             , & ! Output: [real(r8) ):) ]  dry matter harvested crop (t/ha)
         nyrs_crop_active   =>    crop_vars%nyrs_crop_active_patch    , & ! Input:  [integer (:)  ]  number of years this crop patch has been active

         bglfr_leaf         =>    cnstate_vars%bglfr_leaf_patch       , & ! Output: [real(r8) (:) ]  background leaf litterfall rate (1/s)
         bglfr_froot        =>    cnstate_vars%bglfr_froot_patch      , & ! Output: [real(r8) (:) ]  background fine root litterfall rate (1/s)
         bgtr               =>    cnstate_vars%bgtr_patch             , & ! Output: [real(r8) (:) ]  background transfer growth rate (1/s)
         lgsf               =>    cnstate_vars%lgsf_patch             , & ! Output: [real(r8) (:) ]  long growing season factor [0-1]
         onset_flag         =>    cnstate_vars%onset_flag_patch       , & ! Output: [real(r8) (:) ]  onset flag
         onset_counter      =>    cnstate_vars%onset_counter_patch    , & ! Output: [real(r8) (:) ]  onset counter
         onset_gddflag      =>    cnstate_vars%onset_gddflag_patch    , & ! Output: [real(r8) (:) ]  onset growing degree days flag
         onset_gdd          =>    cnstate_vars%onset_gdd_patch        , & ! Output: [real(r8) (:) ]  onset growing degree days
         offset_flag        =>    cnstate_vars%offset_flag_patch      , & ! Output: [real(r8) (:) ]  offset flag
         offset_counter     =>    cnstate_vars%offset_counter_patch   , & ! Output: [real(r8) (:) ]  offset counter
         gddmaturity        =>    cnstate_vars%gddmaturity_patch      , & ! Output: [real(r8) (:) ]  gdd needed to harvest
         huileaf            =>    cnstate_vars%huileaf_patch          , & ! Output: [real(r8) (:) ]  heat unit index needed from planting to leaf emergence

         leafc_xfer         =>    veg_cs%leafc_xfer                   , & ! Output: [real(r8) (:) ]  (gC/m2)   leaf C transfer

         crop_seedc_to_leaf =>    veg_cf%crop_seedc_to_leaf           , & ! Output: [real(r8) (:) ]  (gC/m2/s) seed source to PFT-level

         synthfert          =>    veg_nf%synthfert                    , & ! Output: [real(r8) (:) ]  (gN/m2/s) fertilizer applied each timestep
         manure             =>    veg_nf%manure                       , & ! Output: [real(r8) (:) ]  (gN/m2/s) manure applied each timestep
         fert_p             =>    veg_pf%fert_p                       , & ! Output:  [real(r8) (:) ] (gP/m2/s) phosphorus fertilizer applied each timestep
         fert_counter       =>    veg_nf%fert_counter                 , & ! Output: [real(r8) (:) ]  >0 fertilize; <=0 not (seconds)

         leafn_xfer         =>    veg_ns%leafn_xfer                   , & ! Output: [real(r8) (:) ]  (gN/m2)   leaf N transfer

         crop_seedn_to_leaf =>    veg_nf%crop_seedn_to_leaf           , & ! Output: [real(r8) (:) ]  (gN/m2/s) seed source to PFT-level

         leafp_xfer         =>    veg_ps%leafp_xfer                   , & ! Output: [real(r8) (:) ]  (gP/m2)   leaf P transfer

         crop_seedp_to_leaf =>    veg_pf%crop_seedp_to_leaf             & ! Output [real(r8) (:) ]  (gP/m2/s) seed source to PFT-level
         )

      ! get time info
      dt = dtime_mod
      dayspyr = get_days_per_year()
      jday    = get_curr_calday()

      ndays_on = 20._r8 ! number of days to fertilize

      do fp = 1, num_ppercropp     ! prognostic perennial crops loop
         p = filter_ppercropp(fp)
         c = veg_pp%column(p)
         g = veg_pp%gridcell(p)
         t = veg_pp%topounit(p)
         h = inhemi(p)

         ! background litterfall and transfer rates; long growing season factor
         bglfr_leaf(p)  = 0._r8 ! this value changes later in a crop's life cycle
         bglfr_froot(p) = 0._r8 ! this value changes later in a crop's life cycle
         bgtr(p)  = 0._r8
         lgsf(p)  = 0._r8

         ! B.Drewniak - zero our yield calculator
         crpyld(p)  = 0._r8
         dmyield(p) = 0._r8

         ! no tillage for perennial crop
         istilled(p) = .false.
         tilldate(p) = NOT_Tilled

         if (.not. croplive(p)) then

            ! Perennial crop is planted when temperature conditions are met
            if ( t10(p) /= spval .and. a10tmin(p) /= spval  .and. &
                 t10(p)     > planttemp(ivt(p))             .and. &
                 a10tmin(p) > minplanttemp(ivt(p))          .and. &
                 jday       >= minplantjday(ivt(p),h)       .and. &
                 jday       <= maxplantjday(ivt(p),h) ) then
               croplive(p)  = .true.
               gddmaturity(p) = hybgdd(ivt(p))
               offset_flag(p) = 1._r8
               offset_counter(p) = dt
               harvdate(p) = NOT_Harvested
               harvday(p) = NOT_Harvested

               leafc_xfer(p) = 1._r8 ! initial seed at planting to appear
               leafn_xfer(p) = leafc_xfer(p) / leafcn(ivt(p))
               leafp_xfer(p) = leafc_xfer(p) / leafcp(ivt(p))

               crop_seedc_to_leaf(p) = leafc_xfer(p)/dt
               crop_seedn_to_leaf(p) = leafn_xfer(p)/dt
               crop_seedp_to_leaf(p) = leafp_xfer(p)/dt
            end if
         end if     ! crop not live

         if (croplive(p)) then

            ! update onset_counter and test for the end of the onset period
            if (onset_flag(p) == 1.0_r8) then
               ! decrement counter for onset period
               onset_counter(p) = onset_counter(p) - dt

               ! fertilizer counter
               if (fert_counter(p) <= 0._r8) then
                  synthfert(p) = 0._r8
                  manure(p) = 0._r8
                  fert_p(p) = 0._r8
               else ! continue same fert application every timestep
                  fert_counter(p) = fert_counter(p) - dt
               end if

               ! if end of the onset period, reset phenology flags and indices
               if (onset_counter(p) <= 0.0_r8 .and. &
                   (t10(p) /= spval  .and. t10(p) < senestemp(ivt(p)))) then

                  onset_flag(p) = 0.0_r8
                  onset_counter(p) = 0.0_r8
                  offset_flag(p) = 1._r8
                  onset_gdd(p) = 0._r8
                  offset_counter(p) = dt
                  if (harvdate(p) >= NOT_Harvested) harvdate(p) = jday
                  if (harvday(p) >= NOT_Harvested) harvday(p) = jday
                  croplive(p) = .false.
                  bglfr_leaf(p)  = 1._r8/(leaf_long(ivt(p)) * dayspyr * secspday)
                  bglfr_froot(p) = 1._r8/(froot_long(ivt(p)) * dayspyr * secspday)

               end if
            end if    ! onset flag

            if (ivt(p)==nsugarcane .or. ivt(p)==nsugarcaneirrig) then
               if (t_ref2m_min_inst(p) /= spval .and. t_ref2m_max_inst(p) /= spval) then
                  onset_gdd(p) = onset_gdd(p) + (max( ((t_ref2m_min_inst(p) + t_ref2m_max_inst(p))/2.0_r8) &
                                              - (baset(ivt(p)) + 273.15_r8), 0._r8))*fracday
               end if
            end if

            ! test for switching from senescence period to growth period
            if (offset_flag(p) == 1.0_r8) then

               if (ivt(p)/=nsugarcane .and. ivt(p)/=nsugarcaneirrig) then
                  ! Test to turn on growing degree-day sum, if off
                  if (onset_gddflag(p) == 0._r8) then
                     onset_gddflag(p) = 1._r8
                     onset_gdd(p) = 0._r8
                  end if

                  ! if the gdd flag is set, and if the soil is above freezing
                  ! then accumulate growing degree days for onset trigger
                  soilt = t_soisno(c,3)
                  if (onset_gddflag(p) == 1.0_r8 .and. soilt > SHR_CONST_TKFRZ) then
                     onset_gdd(p) = onset_gdd(p) + (soilt-SHR_CONST_TKFRZ)*fracday
                  end if
               end if

               ! Based on Colmanetti et al., 2024 10.1016/j.eja.2023.127061
               if (nyrs_crop_active(p) == 0) then ! Year 1
                  huileaf(p) = lfemerg(ivt(p)) * gddmaturity(p)
               else
                  huileaf(p) = lfemerg(ivt(p)) * gddmaturity(p) * (1. / 6.)
               end if

               ! if accumulated gdd has exceeded gdd required for leaf onset
               ! then set onset flag
               ! for perennial crops gddmin tracks gdd required for leaf onset
               if ( ((ivt(p)==nsugarcane .or. ivt(p)==nsugarcaneirrig) .and. (onset_gdd(p) > huileaf(p))) .or. &
                    ((ivt(p)/=nsugarcane .and. ivt(p)/=nsugarcaneirrig) .and. (onset_gdd(p) > gddmin(ivt(p)))) ) then

                  ! Initialize onset counter
                  onset_flag(p) = 1.0_r8
                  offset_flag(p) = 0._r8
                  harvdate(p) = NOT_Harvested
                  harvday(p) = NOT_Harvested
                  onset_gddflag(p) = 0.0_r8
                  onset_counter(p) = min_days_senes(ivt(p)) * secspday
                  fert_counter(p)  = ndays_on * secspday
                  fert_p(p) = fertphosp(p)  / fert_counter(p)
                  synthfert(p) = fertnitro(p)  / fert_counter(p)
                  if (.not. fan_to_bgc_crop) then
                     manure(p) = (manunitro(ivt(p)) * 1000._r8) / fert_counter(p)
                  else
                     ! ELM default manure not used; FAN determines the
                     ! application.
                     manure(p) = 0.0_r8
                  end if
               end if
            end if    ! offset flag
         else     ! crop not live
            ! next 2 lines conserve mass if leaf*_xfer > 0 due to interpinic
            crop_seedc_to_leaf(p) = crop_seedc_to_leaf(p) - leafc_xfer(p)/dt
            crop_seedn_to_leaf(p) = crop_seedn_to_leaf(p) - leafn_xfer(p)/dt
            crop_seedp_to_leaf(p) = crop_seedp_to_leaf(p) - leafp_xfer(p)/dt
            onset_counter(p) = 0._r8
            leafc_xfer(p) = 0._r8
            leafn_xfer(p) = leafc_xfer(p) / leafcn(ivt(p))
            leafp_xfer(p) = leafc_xfer(p) / leafcp(ivt(p))
         end if     ! croplive

      end do     ! prognostic perennial crops loop

    end associate

  end subroutine PerennialCropPhenology

  !-----------------------------------------------------------------------
  subroutine CropPhenologyInit(bounds)
    !
    ! !DESCRIPTION:
    ! Initialization of CropPhenology. Must be called after time-manager is
    ! initialized, and after ecophyscon file is read in.
    !
    ! !USES:
    use elm_varpar      , only : mxpft
    use pftvarcon       , only: iscft, mnNHplantdate
    use pftvarcon       , only: mnSHplantdate, mxNHplantdate
    use pftvarcon       , only: mxSHplantdate
    use elm_time_manager, only: get_calday
    !
    ! !ARGUMENTS:
    implicit none
    type(bounds_type), intent(in) :: bounds
    !
    ! LOCAL VARAIBLES:
    integer           :: p,g,n,i                     ! indices

    !------------------------------------------------------------------------

    allocate( inhemi(bounds%begp:bounds%endp) )

    allocate( minplantjday(0:numpft,inSH)) ! minimum planting julian day
    allocate( maxplantjday(0:numpft,inSH)) ! minimum planting julian day

    ! Julian day for the start of the year (mid-winter)
    jdayyrstart(inNH) =   1
    jdayyrstart(inSH) = 182

    ! Convert planting dates into julian day
    minplantjday(:,:) = huge(1)
    maxplantjday(:,:) = huge(1)
    do n = 0, mxpft
      if (iscft(n)) then
        minplantjday(n,inNH) = int( get_calday( mnNHplantdate(n), 0 ) )
        maxplantjday(n,inNH) = int( get_calday( mxNHplantdate(n), 0 ) )
      end if
    end do
    do n = 0, mxpft
      if (iscft(n)) then
        minplantjday(n,inSH) = int( get_calday( mnSHplantdate(n), 0 ) )
        maxplantjday(n,inSH) = int( get_calday( mxSHplantdate(n), 0 ) )
      end if
    end do

    ! Figure out what hemisphere each PFT is in
    do p = bounds%begp, bounds%endp
       g = veg_pp%gridcell(p)
       ! Northern hemisphere
       if ( grc_pp%latdeg(g) > 0.0_r8 )then
          inhemi(p) = inNH
       else
          inhemi(p) = inSH
       end if
    end do

    !
    ! Constants for Crop vernalization
    !
    ! photoperiod factor calculation
    ! genetic constant - can be modified

    p1d = 0.004_r8  ! average for genotypes from Ritchey, 1991.
    ! Modeling plant & soil systems: Wheat phasic developmt
    p1v = 0.003_r8  ! average for genotypes from Ritchey, 1991.

    hti   = 1._r8
    tbase = 0._r8

  end subroutine CropPhenologyInit

  !-----------------------------------------------------------------------
  subroutine vernalization(p, cnstate_vars, crop_vars)
    !
    ! !DESCRIPTION:
    !
    ! * * * only call for winter temperate cereal * * *
    !
    ! subroutine calculates vernalization and photoperiod effects on
    ! gdd accumulation in winter temperate cereal varieties. Thermal time accumulation
    ! is reduced in 1st period until plant is fully vernalized. During this
    ! time of emergence to spikelet formation, photoperiod can also have a
    ! drastic effect on plant development.
    !
    ! !ARGUMENTS:
      !$acc routine seq
    integer                , intent(in)    :: p    ! PATCH index running over
    type(cnstate_type)     , intent(inout) :: cnstate_vars
    type(crop_type)        , intent(inout) :: crop_vars
    !
    ! LOCAL VARAIBLES:
    real(r8), parameter :: vtmin = -1.3_r8 ! vernalization minimum temp based on Lu et al., 2017
    real(r8), parameter :: vtopt = 4.9_r8  ! vernalization optimum temp based on Lu et al., 2017
    real(r8), parameter :: vtmax = 15.7_r8 ! vernalization maximum temp based on Lu et al., 2017
    real(r8) alpha                      ! parameter in calculating vernalization rate
    real(r8) tc                         ! t_ref2m in degree C
    integer  c                          ! indices
    real(r8) dt_hr                      ! convert dt from sec to hour
    !------------------------------------------------------------------------

    associate(                                               &
         tcrown      => crop_vars%tcrown_patch             , & ! Output: [integer  (:) ]  crown temperature
         t_ref2m     => veg_es%t_ref2m                     , & ! Input:  [real(r8) (:) ]  2 m height surface air temperature (K)
         snow_depth  => col_ws%snow_depth                  , & ! Input:  [real(r8) (:) ]  snow height (m)
         cumvd       => cnstate_vars%cumvd_patch           , & ! Output: [real(r8) (:) ]  cumulative vernalization d?ependence?
         vf          => crop_vars%vf_patch                   & ! Output: [real(r8) (:) ]  vernalization factor for cereal
         )

      c = veg_pp%column(p)

      ! for all equations - temperatures must be in degrees (C)
      ! calculate temperature of crown of crop (e.g., 3 cm soil temperature)
      ! snow depth in centimeters

      if (t_ref2m(p) < tfrz) then !slevis: t_ref2m inst of td=daily avg (K)
         tcrown = 2._r8 + (t_ref2m(p) - tfrz) * (0.4_r8 + 0.0018_r8 * &
              (min(snow_depth(c)*100._r8, 15._r8) - 15._r8)**2)
      else !slevis: snow_depth inst of adsnod=daily average (m)
         tcrown = t_ref2m(p) - tfrz
      end if

      ! vernalization factor calculation
      ! if vf(p) = 1.  then plant is fully vernalized - and thermal time
      ! accumulation in phase 1 will be unaffected
      ! refers to gddtsoi & gddplant, defined in the accumulation routines (slevis)
      ! reset vf and cumvd to 0 at planting of crop (slevis)
      !-----------------------------------------------------------------------------
      !-----------------------------------------------------------------------------
      ! Modifications based on Yaqiong Lu et al., 2017 in Geosci. Model Dev.
      ! A generalized vernalization response function for winter wheat (Streck
      ! et al.,2003) was used here
      ! Streck, N.A., Weiss, A., Baenziger, P.S., 2003. A generalized
      ! vernalization response &
      ! function for winter wheat. Agron. J. 95

      dt_hr = dtime_mod/3600.0_r8  ! dt_hr is the time step in hour

      alpha = log(2._r8)/log((vtmax - vtmin)/(vtopt - vtmin))

      tc = t_ref2m(p) - tfrz
      if(tc >= vtmin .and. tc <= vtmax) then
         ! Fixes minor typo in Yaqiong Lu et al., 2017 code
         cumvd(p) = cumvd(p) + ((2._r8 * ((tc - vtmin)**alpha)*(vtopt - vtmin)**alpha) &
                 - (tc - vtmin)**(2._r8 * alpha))/(vtopt - vtmin)**(2._r8 * alpha) * (dt_hr/24._r8)
      end if

      vf(p) = (cumvd(p)**5._r8)/(22.5_r8**5._r8 + cumvd(p)**5._r8)

    end associate

  end subroutine vernalization

  !-----------------------------------------------------------------------
  ! Added based on Yaqiong Lu et al., 2017 in Geosci. Model Dev.
  subroutine coldtolerance(p, cnstate_vars, crop_vars)
    !
    ! !DESCRIPTION:
    !
    ! * * * only call for winter temperate cereal * * *
    !
    !the subroutine calculates the lethal temperature at 50% of crop alive,
    !survival rate, winter degree days
    ! !USES:
    use elm_time_manager, only: get_step_size,get_curr_date
    !
    ! !ARGUMENTS:
    implicit none
    integer                , intent(in)    :: p    ! PATCH index running over
    type(cnstate_type)     , intent(inout) :: cnstate_vars
    type(crop_type)        , intent(inout) :: crop_vars
    !
    ! LOCAL VARAIBLES:
    logical :: end_cd               ! temporary for is_end_curr_day() value
    real(r8) tc                     ! t_ref2m in degree C
    real(r8) prevleafc              ! previous step leafc
    real(r8) tempfsurv              ! averaged survival rate
    integer  c,g                    ! indices
    integer kyr                     ! current year
    integer kmo                     ! month of year  (1, ..., 12)
    integer kda                     ! day of month   (1, ..., 31)
    integer mcsec                   ! seconds of day (0, ..., seconds/day)
    real(r8) :: dt
    real(r8) dt_hr                  ! convert dt from sec to hour
    real(r8), parameter :: Hparam=0.0093 ! based on Lu et al., 2017 which was based on Bergjord et al. (2008)
    real(r8), parameter :: Dparam=2.7e-5 ! based on Lu et al., 2017 which was based on Bergjord et al. (2008)
    real(r8), parameter :: Sparam=1.9
    real(r8), parameter :: Rparam=0.54
    real(r8), parameter :: T_S_max=12.5
    real(r8), parameter :: lt50max=-23

    !the calculation of frost tolerance is based on Bergjord et
    !al.,(2008), Europ. J. Agronomy
    !the calculation of survival rate and WDD is based on Vico et al.,(2014),Agri
    !and Forest Metero.

    !------------------------------------------------------------------------

    associate(                                                &
         ivt             => veg_pp%itype                    , & ! Input:  [integer  (:) ]  pft vegetation type
         rateh           => crop_vars%rateh_patch           , & ! Output: [integer  (:) ]  increase of tolerance caused by cold hardening index
         rated           => crop_vars%rated_patch           , & ! Output: [integer  (:) ]  loss of tolerance caused by dehardening
         rates           => crop_vars%rates_patch           , & ! Output: [integer  (:) ]  loss of tolerance caused by low temperature
         rater           => crop_vars%rater_patch           , & ! Output: [integer  (:) ]  loss of tolerance caused by respiration under snow
         lt50            => crop_vars%lt50_patch            , & ! Output: [integer  (:) ]  the lethal temperature at which 50% of the individuals are damaged
         fsurv           => crop_vars%fsurv_patch           , & ! Output: [integer  (:) ]  winter wheat survival rate
         accfsurv        => crop_vars%accfsurv_patch        , & ! Output: [integer  (:) ]  accumulated winter wheat survival rate
         countfsurv      => crop_vars%countfsurv_patch      , & ! Output: [integer  (:) ]  count of accumulated winter wheat survival rate
         wdd             => crop_vars%wdd_patch             , & ! Output: [integer  (:) ]  winter wheat weighted cumulated degree days
         tcrown          => crop_vars%tcrown_patch          , & ! Output: [integer  (:) ]  crown temperature
         vf              => crop_vars%vf_patch              , & ! Output: [real(r8) (:) ]  vernalization factor
         leafc_to_litter => veg_cf%leafc_to_litter          , & ! Input:  [real(r8) (:) ]  leaf C litterfall (gC/m2/s)
         leafn_to_litter => veg_nf%leafn_to_litter          , & ! Output: [real(r8) (:) ]  leaf N litterfall (gN/m2/s)
         leafc           => veg_cs%leafc                    , & ! Input:  [real(r8) (:) ]  (gC/m2) leaf C
         leafn           => veg_ns%leafn                    , & ! Input:  [real(r8) (:) ]  (gN/m2) leaf N
         lflitcn         => veg_vp%lflitcn                  , & ! Input:  [real(r8) (:) ]  leaf litter C:N (gC/gN)
         t_ref2m         => veg_es%t_ref2m                  , & ! Input:  [real(r8) (:) ]  2m air temperature (K)
         snow_depth      => col_ws%snow_depth                 & ! Input:  [real(r8) (:) ]  snow height (m)
         )

      dt = dtime_mod
      dt_hr = dt/3600.0_r8  ! dt_hr is the time step in hour

      c = veg_pp%column(p)

      ! for all equations - temperatures must be in degrees (C)
      ! calculate temperature of crown of crop (e.g., 3 cm soil temperature)
      ! snow depth in centimeters

      if (t_ref2m(p) < tfrz) then !slevis: t_ref2m inst of td=daily avg (K)
         tcrown = 2._r8 + (t_ref2m(p) - tfrz) * (0.4_r8 + 0.0018_r8 * &
              (min(snow_depth(c)*100._r8, 15._r8) - 15._r8)**2)
      else !slevis: snow_depth inst of adsnod=daily average (m)
         tcrown = t_ref2m(p) - tfrz
      end if

      ! frost tolerance and survival rate calculation

      if(tcrown(p) < 10._r8) then
         ! Fixes minor typo in Yaqiong Lu et al., 2017 code
         rateh(p) = Hparam * (10._r8 - max(tcrown(p), 0._r8)) * (lt50(p) - lt50max)
      end if

      if((tcrown(p) >= -4._r8 .and. vf(p) == 1._r8) .or. (tcrown(p) >= 10._r8 .and. vf(p) < 1._r8)) then
         rated(p) = Dparam * (-0.6_r8 + 0.142_r8 * lt50max - lt50(p)) * (tcrown(p) + 4._r8)**3._r8
      end if

      ! Fixes minor typo in Yaqiong Lu et al., 2017 code
      rater(p) = Rparam * (exp(0.84 + 0.051 * tcrown(p)) - 2._r8)/1.85_r8 * (min(snow_depth(c)*100._r8, 12.5_r8))/12.5
      rates(p) = (lt50(p) - tcrown(p))/exp(-Sparam * (lt50(p) - tcrown(p)) - 3.74_r8)
      lt50(p) = lt50(p) + (rated(p) + rates(p) + rater(p) - rateh(p)) * (dt_hr/24._r8)

      fsurv(p) = 2._r8**(-(abs(tcrown(p))/abs(lt50(p)))**4._r8)
      wdd(p) = wdd(p) + (max(tbase - tcrown(p), 0._r8) * (1._r8 - fsurv(p))) * (dt_hr/24._r8)

      if(wdd(p) > 0._r8) then
         accfsurv(p) = accfsurv(p) + fsurv(p)
         countfsurv(p) = countfsurv(p) + 1._r8
      end if

      call get_curr_date(kyr, kmo, kda, mcsec)

      end_cd = (mcsec == 0)
      if(end_cd .and. wdd(p) > 0._r8 .and. vf(p) < 0.9_r8 .and. leafc(p) > 10._r8 ) then
         leafc_to_litter(p) = leafc_to_litter(p) + 5._r8 * (1._r8 - fsurv(p))/dt
         leafn_to_litter(p) = leafn_to_litter(p) + (5._r8 * (1._r8 - fsurv(p)))/(dt * lflitcn(ivt(p)))
      end if

      if(end_cd .and. wdd(p) > 1.0_r8 .and. vf(p) > 0.9_r8 ) then
         tempfsurv = accfsurv(p)/countfsurv(p)
         prevleafc = leafc(p)
         leafc_to_litter(p) = leafc_to_litter(p) + prevleafc * (1._r8 - tempfsurv)/dt
         leafn_to_litter(p) = leafn_to_litter(p) + (prevleafc * (1._r8 - tempfsurv))/(dt * lflitcn(ivt(p)))
         accfsurv(p) = 1._r8
         countfsurv(p) = 1._r8
         wdd(p) = 0._r8
      end if

    end associate

  end subroutine coldtolerance

  !-----------------------------------------------------------------------
  subroutine CropPlantDate (num_soilp, filter_soilp, num_pcropp, filter_pcropp, &
        cnstate_vars, crop_vars, solarabs_vars)
    !
    ! !DESCRIPTION:
    ! For determining the plant month for crops, plant day is established in
    ! CropPhenologyMod
    !
    ! !USES:
      !$acc routine seq
    use elm_varcon       , only : secspday
    use elm_varpar       , only : numpft
    use pftvarcon        , only : planttemp
    use CropMod          , only : calculate_eto, plant_month

    !
    ! !ARGUMENTS:
    integer                , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                , intent(in)    :: filter_soilp(:) ! filter for soil patches
    integer                , intent(in)    :: num_pcropp      ! number of prognostic crops in filter
    integer                , intent(in)    :: filter_pcropp(:)! filter for prognostic crop patches
    type(cnstate_type)     , intent(inout) :: cnstate_vars
    type(crop_type)        , intent(inout) :: crop_vars
    type(solarabs_type)    , intent(in)    :: solarabs_vars
    !
    ! !LOCAL VARIABLES:
    integer :: p,c,m,t,n,h          ! indices
    integer :: fp                   ! lake filter pft index
    integer kyr                     ! current year
    integer kmo                     ! month of year  (1, ..., 12)
    integer kda                     ! day of month   (1, ..., 31)
    integer mcsec                   ! seconds of day (0, ..., seconds/day)
    integer , parameter :: nmon = 12        ! number months in year
    real(r8), parameter :: alpha = 0.05_r8  ! coefficient representing degree of weighting decrease
    real(r8), parameter :: mon = 12._r8     ! used for some calculations (number of days in month)
    real(r8) :: mu_p, mu_t, sigmasum_t, sigmasum_p, sigma_t, sigma_p
    real(r8) :: ETout, netrad
    integer, dimension(12) :: ndaypm= &
         (/31,28,31,30,31,30,31,31,30,31,30,31/) !days per month
    real(r8) :: dt
    !-----------------------------------------------------------------------

    associate(                                                &
         ivt            => veg_pp%itype                     , &
         t_ref2m        => veg_es%t_ref2m                   , & ! Input: [real(r8) (:) ]  2m air temperature (K)
         forc_rain      => top_af%rain                      , & ! Input: [real(r8) (:) ]  rainfall rate
         forc_snow      => top_af%snow                      , & ! Input: [real(r8) (:) ]  downscaled snow
         forc_rh        => top_as%rhbot                     , & ! Input: [real(r8) (:) ]  relative humidity
         forc_wind      => top_as%windbot                   , & ! Input: [real(r8) (:) ]  atmospheric wind speed (m/s)
         forc_pbot      => top_as%pbot                      , & ! Input: [real(r8) (:) ]  downscaled surface pressure (Pa)
         eflx_soil_grnd => veg_ef%eflx_soil_grnd            , & ! Input: [real(r8) (:) ]  soil heat flux (W/m**2) [+ = into soil]
         eflx_lwrad_net => veg_ef%eflx_lwrad_net            , & ! Input: [real(r8) (:) ]  net infrared (longwave) rad (W/m**2) [+ = to atm]
         fsa            => solarabs_vars%fsa_patch           , & ! Input: [real(r8) (:) ]  solar radiation absorbed (total) (W/m**2)
         nyrs_crop_active => crop_vars%nyrs_crop_active_patch,   & ! InOut:  [integer (:)  ]  number of years this crop patch has been active
         cvt            => crop_vars%cvt_patch              , & ! Output: [real(r8) (:) ]  coefficient of variance temperature
         cvp            => crop_vars%cvp_patch              , & ! Output: [real(r8) (:) ]     "     "    "    "    precipitation
         xt             => crop_vars%xt_patch               , & ! Output: [real(r8) (:) ]  monthly average temperature
         xp             => crop_vars%xp_patch               , & ! Output: [real(r8) (:) ]  monthly total precipitation
         xt_bar         => crop_vars%xt_bar_patch           , & ! Output: [real(r8) (:) ]  exp weighted moving ave of temp
         xp_bar         => crop_vars%xp_bar_patch           , & ! Output: [real(r8) (:) ]  exp weighted moving ave of precip
         prev_xt_bar    => crop_vars%prev_xt_bar_patch      , & ! Output: [real(r8) (:) ]  previous years exp weighted moving ave of temp
         prev_xp_bar    => crop_vars%prev_xp_bar_patch      , & ! Output: [real(r8) (:) ]  previous years exp weighted moving ave of prec
         p2ETo          => crop_vars%p2ETo_patch            , & ! Output: [real(r8) (:) ]  precipitation:evapotranspiration ratio
         p2ETo_bar      => crop_vars%p2ETo_bar_patch        , & ! Output: [real(r8) (:) ]  exp weighted moving ave of P:PET
         prev_p2ETo_bar => crop_vars%prev_p2ETo_bar_patch   , & ! Output: [real(r8) (:) ]  previous years exp weighted moving ave of P:PET
         P2E_rm         => crop_vars%P2E_rm_patch           , & ! Output: [real(r8) (:) ]  precipitation:evapotranspiration ratio 4-month sum
         ETo            => crop_vars%ETo_patch              , & ! Output: [real(r8) (:) ]  reference evapotranspiration (mm)
         plantmonth     => crop_vars%plantmonth_patch         & ! Output: [real(r8) (:) ]  month to plant crops
         )

      !
      ! The following crop related steps are done here rather than CropPhenology
      ! so that they will be completed each time-step rather than with doalb.
      !
      ! The following lines of code will determine the precipitation or
      ! temperature seasonality of the grid cell for determing the plant trigger
      ! The method is from Waha et al., 2012 which calculates the coefficient of
      ! variation of temperature and precipitation to determin which climate
      ! variable drives the growing season. Then thresholds for the warm season
      ! and wet season are determined from either temperature thresholds or the
      ! P:PET ratio

      dt = dtime_mod


      fracday = dt/secspday

      if (num_pcropp > 0) then
         ! get time-related info
         kyr = year_curr
         kmo = mon_curr
         kda = day_curr
         mcsec = secs_curr
      end if

      do fp = 1,num_pcropp
         p = filter_pcropp(fp)
         c = veg_pp%column(p)
         t = veg_pp%topounit(p)
         h = inhemi(p)
         if (kmo == 1 .and. kda == 1 .and. nyrs_crop_active(p) == 0) then ! YR 1:
            P2E_rm(p,:) = 0._r8
            if (mcsec == 3600) then
               xt(p,:) = 0._r8          ! set these values to zero the first of the year
               xp(p,:) = 0._r8
               ETo(p,:) = 0._r8
            end if
         end if
         if (kmo == 1 .and. kda == 1 .and. mcsec == 0) then        ! <-- END of EVERY YR:
            if (nyrs_crop_active(p) > 0) then
               ! grab the precipitation to evapotranspiration from previous year
               ! last months (oct-dec) before it is overwritten
               ! for the 4-month sum, zero out the remainder
               P2E_rm(p,1) = sum(prev_p2ETo_bar(p,10:12))
               P2E_rm(p,2) = sum(prev_p2ETo_bar(p,11:12))
               P2E_rm(p,3) = prev_p2ETo_bar(p,12)
               P2E_rm(p,4:12) = 0._r8
               ! calculate the annual mean temperature and precipitation
               mu_t = 0._r8
               mu_p = 0._r8
               do m=1,nmon
                  mu_t = mu_t + (xt_bar(p,m))
                  mu_p = mu_p + (xp_bar(p,m))
               end do
               mu_t = mu_t/mon
               mu_p = mu_p/mon
               ! calculate the standard deviation of temperature and
               ! precipitation
               sigmasum_t = 0._r8
               sigmasum_p = 0._r8
               do m = 1,nmon
                  sigmasum_t = sigmasum_t + (xt_bar(p,m) - mu_t)**2
                  sigmasum_p = sigmasum_p + (xp_bar(p,m) - mu_p)**2
               end do
               sigma_t = sqrt( (1._r8/(mon-1._r8)) * sigmasum_t)
               sigma_p = sqrt( (1._r8/(mon-1._r8)) * sigmasum_p)
               ! calculate the new coefficient of variance of temperature and
               ! precipitation
               cvt(p) = sigma_t/mu_t
               cvp(p) = sigma_p/mu_p
               ! calculate the P:ET0 ratio for precipitation seasonality
               ! now finish the P:PET calculation for the 4-month sum
               P2E_rm(p,1) = P2E_rm(p,1) + p2ETo_bar(p,1)
               P2E_rm(p,2) = P2E_rm(p,2) + p2ETo_bar(p,1) + p2ETo_bar(p,2)
               P2E_rm(p,3) = P2E_rm(p,3) + p2ETo_bar(p,1) + p2ETo_bar(p,2) + p2ETo_bar(p,3)
               do m=4,nmon
                  n = m-3
                  P2E_rm(p,m) = P2E_rm(p,m) + sum(p2ETo_bar(p,n:m))
               end do
            else
               cvt(p) = 0._r8
               cvp(p) = 0._r8
            end if
            ! the next call will determine next years plant month
            call plant_month(p, cvt(p), cvp(p), xt_bar(p,:), P2E_rm(p,:), minplantjday(ivt(p),h), plantmonth(p))
            prev_xt_bar(p,:) = xt_bar(p,:)   ! save last years values
            prev_xp_bar(p,:) = xp_bar(p,:)
            prev_p2ETo_bar(p,:) = p2ETo_bar(p,:)
            xt(p,:) = 0._r8          ! reset monthly averages
            xp(p,:) = 0._r8
            ETo(p,:) = 0._r8
         end if

         xt(p,kmo) = xt(p,kmo) + t_ref2m(p) * fracday/ndaypm(kmo) ! monthly average temperature
         xp(p,kmo) = xp(p,kmo) + (forc_rain(t)+forc_snow(t))*dt   ! monthly average precipitation
         ! calculate the potential evapotranspiration
         netrad = fsa(p) + eflx_lwrad_net(p) ! moved this here because it is calculated too late
         call calculate_eto(t_ref2m(p), netrad, eflx_soil_grnd(p), forc_pbot(t), forc_rh(t), forc_wind(t), dt, ETout)
         ! monthly ETo
         ETo(p,kmo) = ETo(p,kmo) + ETout

         ! calculate the P:PET for each month
         if ( abs(ETo(p,kmo)) > 0._r8) then
            p2ETo(p,kmo) = xp(p,kmo)/ETo(p,kmo)
         else ! P:PET is undefined.
            ! Setting to a fill value ( 'spval' ) would
            ! require nested if statements due to
            ! the weighting of previous years (i.e., p2ETo and prev_p2ETo_bar )
            ! So, set to zero for simplicity.
            p2ETo(p,kmo) = 0._r8
         end if

         if (nyrs_crop_active(p) == 0) then ! for the first year, use last years values
            prev_xt_bar(p,kmo) = xt(p,kmo)
            prev_xp_bar(p,kmo) = xp(p,kmo)
            prev_p2ETo_bar(p,kmo) = p2ETo(p,kmo)
         end if

         ! the following calculates the exponential weighted moving average of
         ! temperature, precipitation and P:PET for each month. This still  gives an
         ! average, but with more weight toward recent years to account for farmer
         ! memory, rather than a simple 20-year average with is used for growing
         ! season calculations (i.e., GDD). It is used in the plant_month call
         xt_bar(p,kmo) = alpha * xt(p,kmo) + (1-alpha) * prev_xt_bar(p,kmo)
         xp_bar(p,kmo) = alpha * xp(p,kmo) + (1-alpha) * prev_xp_bar(p,kmo)
         p2ETo_bar(p,kmo) = alpha * p2ETo(p,kmo) + (1-alpha) * prev_p2ETo_bar(p,kmo)

      end do

    end associate

  end subroutine CropPlantDate

  !-----------------------------------------------------------------------
  subroutine CNOnsetGrowth (num_soilp, filter_soilp, &
       cnstate_vars)
    !
    ! !DESCRIPTION:
    ! Determines the flux of stored C and N from transfer pools to display
    ! pools during the phenological onset period.
    ! add flux for phosphorus - X.YANG
    ! !USES:
    use pftvarcon            , only : percrop
    use elm_varctl           , only : use_crop
    !
    ! !ARGUMENTS:
      !$acc routine seq
    integer                  , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                  , intent(in)    :: filter_soilp(:) ! filter for soil patches
    type(cnstate_type)       , intent(in)    :: cnstate_vars

    !
    ! !LOCAL VARIABLES:
    integer :: p            ! indices
    integer :: fp           ! lake filter pft index
    real(r8):: t1           ! temporary variable
    real(r8) :: dt
    !-----------------------------------------------------------------------

    associate(                                                                                             &
         ivt                                 =>    veg_pp%itype                                             , & ! Input:  [integer   (:) ]  pft vegetation type

         woody                               =>    veg_vp%woody                                      , & ! Input:  [real(r8)  (:) ]  woody lifeform flag (0 = non-woody, 1 = tree, 2 = shrub)

         onset_flag                          =>    cnstate_vars%onset_flag_patch                           , & ! Input:  [real(r8)  (:) ]  onset flag
         onset_counter                       =>    cnstate_vars%onset_counter_patch                        , & ! Input:  [real(r8)  (:) ]  onset days counter
         bgtr                                =>    cnstate_vars%bgtr_patch                                 , & ! Input:  [real(r8)  (:) ]  background transfer growth rate (1/s)

         leafc_xfer                          =>    veg_cs%leafc_xfer                     , & ! Input:  [real(r8)  (:) ]  (gC/m2) leaf C transfer
         frootc_xfer                         =>    veg_cs%frootc_xfer                    , & ! Input:  [real(r8)  (:) ]  (gC/m2) fine root C transfer
         livestemc_xfer                      =>    veg_cs%livestemc_xfer                 , & ! Input:  [real(r8)  (:) ]  (gC/m2) live stem C transfer
         deadstemc_xfer                      =>    veg_cs%deadstemc_xfer                 , & ! Input:  [real(r8)  (:) ]  (gC/m2) dead stem C transfer
         livecrootc_xfer                     =>    veg_cs%livecrootc_xfer                , & ! Input:  [real(r8)  (:) ]  (gC/m2) live coarse root C transfer
         deadcrootc_xfer                     =>    veg_cs%deadcrootc_xfer                , & ! Input:  [real(r8)  (:) ]  (gC/m2) dead coarse root C transfer

         leafn_xfer                          =>    veg_ns%leafn_xfer                   , & ! Input:  [real(r8)  (:) ]  (gN/m2) leaf N transfer
         frootn_xfer                         =>    veg_ns%frootn_xfer                  , & ! Input:  [real(r8)  (:) ]  (gN/m2) fine root N transfer
         livestemn_xfer                      =>    veg_ns%livestemn_xfer               , & ! Input:  [real(r8)  (:) ]  (gN/m2) live stem N transfer
         deadstemn_xfer                      =>    veg_ns%deadstemn_xfer               , & ! Input:  [real(r8)  (:) ]  (gN/m2) dead stem N transfer
         livecrootn_xfer                     =>    veg_ns%livecrootn_xfer              , & ! Input:  [real(r8)  (:) ]  (gN/m2) live coarse root N transfer
         deadcrootn_xfer                     =>    veg_ns%deadcrootn_xfer              , & ! Input:  [real(r8)  (:) ]  (gN/m2) dead coarse root N transfer


         leafp_xfer                          =>    veg_ps%leafp_xfer                   , & ! Input:  [real(r8)(:)   ]  (gP/m2) leaf P transfer
         frootp_xfer                         =>    veg_ps%frootp_xfer                  , & ! Input:  [real(r8)(:)   ]  (gP/m2) fine root P transfer
         livestemp_xfer                      =>    veg_ps%livestemp_xfer               , & ! Input:  [real(r8)(:)   ]  (gP/m2) live stem P transfer
         deadstemp_xfer                      =>    veg_ps%deadstemp_xfer               , & ! Input:  [real(r8)(:)   ]  (gP/m2) dead stem P transfer
         livecrootp_xfer                     =>    veg_ps%livecrootp_xfer              , & ! Input:  [real(r8)(:)   ]  (gP/m2) live coarse root P transfer
         deadcrootp_xfer                     =>    veg_ps%deadcrootp_xfer              , & ! Input:  [real(r8)(:)   ]  (gP/m2) dead coarse root P transfer


         leafc_xfer_to_leafc                 =>    veg_cf%leafc_xfer_to_leafc             , & ! Output:  [real(r8) (:) ]
         frootc_xfer_to_frootc               =>    veg_cf%frootc_xfer_to_frootc           , & ! Output:  [real(r8) (:) ]
         livestemc_xfer_to_livestemc         =>    veg_cf%livestemc_xfer_to_livestemc     , & ! Output:  [real(r8) (:) ]
         deadstemc_xfer_to_deadstemc         =>    veg_cf%deadstemc_xfer_to_deadstemc     , & ! Output:  [real(r8) (:) ]
         livecrootc_xfer_to_livecrootc       =>    veg_cf%livecrootc_xfer_to_livecrootc   , & ! Output:  [real(r8) (:) ]
         deadcrootc_xfer_to_deadcrootc       =>    veg_cf%deadcrootc_xfer_to_deadcrootc   , & ! Output:  [real(r8) (:) ]

         leafn_xfer_to_leafn                 =>    veg_nf%leafn_xfer_to_leafn           , & ! Output:  [real(r8) (:) ]
         frootn_xfer_to_frootn               =>    veg_nf%frootn_xfer_to_frootn         , & ! Output:  [real(r8) (:) ]
         livestemn_xfer_to_livestemn         =>    veg_nf%livestemn_xfer_to_livestemn   , & ! Output:  [real(r8) (:) ]
         deadstemn_xfer_to_deadstemn         =>    veg_nf%deadstemn_xfer_to_deadstemn   , & ! Output:  [real(r8) (:) ]
         livecrootn_xfer_to_livecrootn       =>    veg_nf%livecrootn_xfer_to_livecrootn , & ! Output:  [real(r8) (:) ]
         deadcrootn_xfer_to_deadcrootn       =>    veg_nf%deadcrootn_xfer_to_deadcrootn , & ! Output:  [real(r8) (:) ]

         leafp_xfer_to_leafp                 =>    veg_pf%leafp_xfer_to_leafp           , & ! Output:  [real(r8) (:) ]
         frootp_xfer_to_frootp               =>    veg_pf%frootp_xfer_to_frootp         , & ! Output:  [real(r8) (:) ]
         livestemp_xfer_to_livestemp         =>    veg_pf%livestemp_xfer_to_livestemp   , & ! Output:  [real(r8) (:) ]
         deadstemp_xfer_to_deadstemp         =>    veg_pf%deadstemp_xfer_to_deadstemp   , & ! Output:  [real(r8) (:) ]
         livecrootp_xfer_to_livecrootp       =>    veg_pf%livecrootp_xfer_to_livecrootp , & ! Output:  [real(r8) (:) ]
         deadcrootp_xfer_to_deadcrootp       =>    veg_pf%deadcrootp_xfer_to_deadcrootp   & ! Output:  [real(r8) (:) ]
         )

      ! patch loop
      dt = dtime_mod
      do fp = 1,num_soilp
         p = filter_soilp(fp)

         ! only calculate these fluxes during onset period
         if (onset_flag(p) == 1._r8) then

            ! The transfer rate is a linearly decreasing function of time,
            ! going to zero on the last timestep of the onset period

            ! Cap the smooth transfer rate so one timestep cannot consume more
            ! than the remaining xfer pool if a restarted counter is out of phase.
            if (use_crop .and. percrop(ivt(p)) == 1.0_r8) then
               t1 = 1.0_r8 / dt
            else
               t1 = min(2.0_r8 / onset_counter(p), 1.0_r8 / dt)
            end if
            leafc_xfer_to_leafc(p)   = t1 * leafc_xfer(p)
            frootc_xfer_to_frootc(p) = t1 * frootc_xfer(p)
            leafn_xfer_to_leafn(p)   = t1 * leafn_xfer(p)
            frootn_xfer_to_frootn(p) = t1 * frootn_xfer(p)
            leafp_xfer_to_leafp(p)   = t1 * leafp_xfer(p)
            frootp_xfer_to_frootp(p) = t1 * frootp_xfer(p)
            livecrootc_xfer_to_livecrootc(p) = t1 * livecrootc_xfer(p)
            livecrootn_xfer_to_livecrootn(p) = t1 * livecrootn_xfer(p)
            livecrootp_xfer_to_livecrootp(p) = t1 * livecrootp_xfer(p)
            if (woody(ivt(p)) >= 1.0_r8) then
               livestemc_xfer_to_livestemc(p)   = t1 * livestemc_xfer(p)
               deadstemc_xfer_to_deadstemc(p)   = t1 * deadstemc_xfer(p)
               deadcrootc_xfer_to_deadcrootc(p) = t1 * deadcrootc_xfer(p)
               livestemn_xfer_to_livestemn(p)   = t1 * livestemn_xfer(p)
               deadstemn_xfer_to_deadstemn(p)   = t1 * deadstemn_xfer(p)
               deadcrootn_xfer_to_deadcrootn(p) = t1 * deadcrootn_xfer(p)

               livestemp_xfer_to_livestemp(p)   = t1 * livestemp_xfer(p)
               deadstemp_xfer_to_deadstemp(p)   = t1 * deadstemp_xfer(p)
               deadcrootp_xfer_to_deadcrootp(p) = t1 * deadcrootp_xfer(p)
            end if

         end if ! end if onset period

         ! calculate the background rate of transfer growth (used for stress
         ! deciduous algorithm). In this case, all of the mass in the transfer
         ! pools should be moved to displayed growth in each timestep.

         if (bgtr(p) > 0._r8) then
            leafc_xfer_to_leafc(p)   = leafc_xfer(p) / dt
            frootc_xfer_to_frootc(p) = frootc_xfer(p) / dt
            leafn_xfer_to_leafn(p)   = leafn_xfer(p) / dt
            frootn_xfer_to_frootn(p) = frootn_xfer(p) / dt
            leafp_xfer_to_leafp(p)   = leafp_xfer(p) / dt
            frootp_xfer_to_frootp(p) = frootp_xfer(p) / dt
            livecrootc_xfer_to_livecrootc(p) = livecrootc_xfer(p) / dt
            livecrootn_xfer_to_livecrootn(p) = livecrootn_xfer(p) / dt
            livecrootp_xfer_to_livecrootp(p) = livecrootp_xfer(p) / dt
            if (woody(ivt(p)) >= 1.0_r8) then
               livestemc_xfer_to_livestemc(p)   = livestemc_xfer(p) / dt
               deadstemc_xfer_to_deadstemc(p)   = deadstemc_xfer(p) / dt
               deadcrootc_xfer_to_deadcrootc(p) = deadcrootc_xfer(p) / dt
               livestemn_xfer_to_livestemn(p)   = livestemn_xfer(p) / dt
               deadstemn_xfer_to_deadstemn(p)   = deadstemn_xfer(p) / dt
               deadcrootn_xfer_to_deadcrootn(p) = deadcrootn_xfer(p) / dt
               livestemp_xfer_to_livestemp(p)   = livestemp_xfer(p) / dt
               deadstemp_xfer_to_deadstemp(p)   = deadstemp_xfer(p) / dt
               deadcrootp_xfer_to_deadcrootp(p) = deadcrootp_xfer(p) / dt
            end if
         end if ! end if bgtr

      end do ! end pft loop

    end associate

  end subroutine CNOnsetGrowth

 !----------------------------------------------------------------------
 subroutine CNCropHarvest (num_pcropp, filter_pcropp,&
      num_soilc, filter_soilc, crop_vars, cnstate_vars)
   !
   ! !DESCRIPTION:
   ! This routine handles harvest for agriculture vegetation types, such as
   ! corn, soybean, and wheat. This routine allows harvest to be calculated
   ! instead of in the OffsetLitterfall subroutine. The harvest index is
   ! determined based on the LPJ model.
   !
   ! !ARGUMENTS:
      !$acc routine seq
   integer, intent(in) :: num_pcropp       ! number of prog crop pfts in filter
   integer, intent(in) :: filter_pcropp(:) ! filter for prognostic crop pfts
   integer, intent(in) :: num_soilc        ! number of soil columns in filter
   integer, intent(in) :: filter_soilc(:)  ! soil column filter

    type(crop_type)         , intent(inout) :: crop_vars
    type(cnstate_type)      , intent(inout) :: cnstate_vars

   ! !LOCAL VARIABLES:
   ! local pointers to implicit in scalars
   integer :: p                             ! indices
   integer :: fp                            ! lake filter pft index
   real(r8):: t1                            ! temporary variable
   real(r8):: cgrain                        ! amount of carbon in the grain
   real(r8):: dt
   !-------------------------------------------------------------------------
   associate(&
   ivt                   =>    veg_pp%itype                                   , & ! Input:  [integer (:)]  pft vegetation type
   offset_flag           =>    cnstate_vars%offset_flag_patch              , & ! Input:  [real(r8) (:) ]  offset flag
   offset_counter        =>    cnstate_vars%offset_counter_patch           , & ! Input:  [real(r8) (:) ]  offset days counter

   presharv              =>    veg_vp%presharv                         , & ! Input:  [real(r8) (:) ]  porportion of residue harvested
   fyield                =>    veg_vp%fyield                           , & ! Input:  [real(r8) (:) ]  fraction of grain actually harvested
   convfact              =>    veg_vp%convfact                         , & ! Input:  [real(r8) (:) ]  converstion factor for bu/acre

   leafc                 =>    veg_cs%leafc                , & ! Input:  [real(r8) (:) ]  (gC/m2) leaf C
   grainc                =>    veg_cs%grainc               , & ! Input:  [real(r8) (:) ]  (gC/m2) grain C
   livestemc             =>    veg_cs%livestemc            , & ! Input:  [real(r8) (:) ]  (gC/m2) livestem C
   leafn                 =>    veg_ns%leafn              , & ! Input:  [real(r8) (:) ]  (gN/m2) leaf N
   grainn                =>    veg_ns%grainn             , & ! Input:  [real(r8) (:) ]  (gN/m2) grain N
   livestemn             =>    veg_ns%livestemn          , & ! Input:  [real(r8) (:) ]  (gN/m2) livestem N
   leafp                 =>    veg_ps%leafp            , & ! Input:  [real(r8) (:) ]  (gP/m2) leaf P
   grainp                =>    veg_ps%grainp           , & ! Input:  [real(r8) (:) ]  (gP/m2) grain P
   livestemp             =>    veg_ps%livestemp        , & ! Input:  [real(r8) (:) ]  (gP/m2) livestem P
   cpool_to_grainc       =>    veg_cf%cpool_to_grainc       , & ! Input:  [real(r8) (:) ]  allocation to grain C (gC/m2/s)
   cpool_to_livestemc    =>    veg_cf%cpool_to_livestemc    , & ! Input:  [real(r8) (:) ]  allocation to live stem C (gC/m2/s)
   cpool_to_leafc        =>    veg_cf%cpool_to_leafc        , & ! Input:  [real(r8) (:) ]  allocation to leaf C (gC/m2/s)
   npool_to_leafn        =>    veg_nf%npool_to_leafn      , & ! Input:  [real(r8) (:)]  allocation to grain N (gN/m2/s)
   npool_to_livestemn    =>    veg_nf%npool_to_livestemn  , & ! Input:  [real(r8) (:)]  allocation to grain N (gN/m2/s)
   npool_to_grainn       =>    veg_nf%npool_to_grainn     , & ! Input:  [real(r8) (:)]  allocation to grain N (gN/m2/s)
   ppool_to_leafp        =>    veg_pf%ppool_to_leafp    , & ! Input:  [real(r8) (:)]  allocation to grain P (gP/m2/s)
   ppool_to_livestemp    =>    veg_pf%ppool_to_livestemp, & ! Input:  [real(r8) (:)]  allocation to grain P (gP/m2/s)
   ppool_to_grainp       =>    veg_pf%ppool_to_grainp   , & ! Input:  [real(r8) (:)]  allocation to grain P (gP/m2/s)
   hrv_leafc_to_prod1c   =>    veg_cf%hrv_leafc_to_prod1c   , & ! Input:  [real(r8) (:)] crop leafc harvested
   hrv_livestemc_to_prod1c  => veg_cf%hrv_livestemc_to_prod1c, & ! Input:  [real(r8) (:)] crop stemc harvested
   hrv_grainc_to_prod1c  =>    veg_cf%hrv_grainc_to_prod1c  , & ! Input:  [real(r8) (:)] crop grainc harvested
   hrv_leafn_to_prod1n   =>    veg_nf%hrv_leafn_to_prod1n , & ! Input:  [real(r8) (:)] crop leafn harvested
   hrv_livestemn_to_prod1n  => veg_nf%hrv_livestemn_to_prod1n, & ! Input:  [real(r8) (:)] crop stemn harvested
   hrv_grainn_to_prod1n  =>    veg_nf%hrv_grainn_to_prod1n, & ! Input:  [real(r8) (:)] crop grainn harvested
   hrv_leafp_to_prod1p   =>    veg_pf%hrv_leafp_to_prod1p , & ! Input:  [real(r8) (:)] crop leafp harvested
   hrv_livestemp_to_prod1p  => veg_pf%hrv_livestemp_to_prod1p, & ! Input:  [real(r8) (:)] crop stemp harvested
   hrv_grainp_to_prod1p  =>    veg_pf%hrv_grainp_to_prod1p, & ! Input:  [real(r8) (:)] crop grainp harvested
   crpyld                =>    crop_vars%crpyld_patch                      , & ! InOut:  [real(r8) ):)]  harvested crop (bu/acre)
   dmyield               =>    crop_vars%dmyield_patch                       & ! InOut:  [real(r8) ):)]  dry matter harvested crop (t/ha)
   )

   dt = dtime_mod
   cgrain = 0.50_r8
   do fp = 1,num_pcropp
      p = filter_pcropp(fp)
      ! only calculate during the offset period
      if (offset_flag(p) == 1._r8) then

         if (offset_counter(p) == dt) then
         t1 = 1._r8 / dt
              !calculate yield (crpyld = bu/acre and dmyield = t/ha)
              crpyld(p)    = (grainc(p)+cpool_to_grainc(p)*dt) * fyield(ivt(p)) * convfact(ivt(p)) / (cgrain * 1000)
              dmyield(p)   = (grainc(p)+cpool_to_grainc(p)*dt) * fyield(ivt(p)) * 0.01 / cgrain

              !calculate harvested carbon and nitrogen; remaining goes into litterpool
              !except for grain which goes into next years availc for growth after
              !planting
              hrv_leafc_to_prod1c(p)  = presharv(ivt(p)) * ((t1 * leafc(p)) + cpool_to_leafc(p))
              hrv_livestemc_to_prod1c(p)  =  presharv(ivt(p)) * ((t1 * livestemc(p)) + cpool_to_livestemc(p))
              hrv_grainc_to_prod1c(p) = t1 * grainc(p) + cpool_to_grainc(p)

              ! Do the same for Nitrogen
              hrv_leafn_to_prod1n(p) = presharv(ivt(p)) * ((t1 * leafn(p)) + npool_to_leafn(p))
              hrv_livestemn_to_prod1n(p) = presharv(ivt(p)) * ((t1 * livestemn(p)) + npool_to_livestemn(p))
              hrv_grainn_to_prod1n(p) = t1 * grainn(p) + npool_to_grainn(p)

              ! Do the same for Phosphorus
              hrv_leafp_to_prod1p(p) = presharv(ivt(p)) * ((t1 * leafp(p)) + ppool_to_leafp(p))
              hrv_livestemp_to_prod1p(p) = presharv(ivt(p)) * ((t1 * livestemp(p)) + ppool_to_livestemp(p))
              hrv_grainp_to_prod1p(p) = t1 * grainp(p) + ppool_to_grainp(p)

         end if ! offseddt_counter

      end if ! offset_flag
   end do

   ! gather all pft-level fluxes from harvest to the column
   ! for C and N inputs


    end associate
 end subroutine CNCropHarvest

!----------------------------------------------------------------------
 subroutine CNPerennialCropHarvest (num_ppercropp, filter_ppercropp, num_soilc, filter_soilc, &
            crop_vars, cnstate_vars)
   !
   ! !DESCRIPTION:
   ! This routine handles harvest for agriculture vegetation types, such as
   ! corn, soybean, and wheat. This routine allows harvest to be calculated
   ! instead of in the OffsetLitterfall subroutine. The harvest index is
   ! determined based on the LPJ model.
   !
   ! !USES:
   use pftvarcon        , only : nsugarcane, nsugarcaneirrig
   !
   ! !ARGUMENTS:
   integer, intent(in) :: num_ppercropp       ! number of prog perennial crop patches in filter
   integer, intent(in) :: filter_ppercropp(:) ! filter for prognostic perennial crop patches
   integer, intent(in) :: num_soilc           ! number of soil columns in filter
   integer, intent(in) :: filter_soilc(:)     ! soil column filter

    type(crop_type)         ,  intent(inout) :: crop_vars
    type(cnstate_type)      ,  intent(inout) :: cnstate_vars
   !
   ! !LOCAL VARIABLES:
   ! local pointers to implicit in scalars
   integer :: p                             ! indices
   integer :: fp                            ! lake filter pft index
   real(r8):: t1                            ! temporary variable
   real(r8):: cgrain                        ! amount of carbon in the grain
   real(r8):: dt
   !-------------------------------------------------------------------------
   associate(&
   ivt                      => veg_pp%itype                     , & ! Input: [integer (:)]  pft vegetation type
   offset_flag              => cnstate_vars%offset_flag_patch   , & ! Input: [real(r8) (:)] offset flag
   offset_counter           => cnstate_vars%offset_counter_patch, & ! Input: [real(r8) (:)] offset days counter

   presharv                 => veg_vp%presharv                  , & ! Input: [real(r8) (:)] proportion of residue harvested
   fyield                   => veg_vp%fyield                    , & ! Input: [real(r8) (:)] fraction of grain actually harvested
   convfact                 => veg_vp%convfact                  , & ! Input: [real(r8) (:)] conversation factor from gC/m2 to bu/acre

   leafc                    => veg_cs%leafc                     , & ! Input: [real(r8) (:)] leaf C (gC/m2)
   livestemc                => veg_cs%livestemc                 , & ! Input: [real(r8) (:)] livestem C (gC/m2)
   grainc                   => veg_cs%grainc                    , & ! Input: [real(r8) (:)] grain C (gC/m2)
   leafn                    => veg_ns%leafn                     , & ! Input: [real(r8) (:)] leaf N (gN/m2)
   livestemn                => veg_ns%livestemn                 , & ! Input: [real(r8) (:)] livestem N (gN/m2)
   grainn                   => veg_ns%grainn                    , & ! Input: [real(r8) (:)] grain N (gN/m2)
   leafp                    => veg_ps%leafp                     , & ! Input: [real(r8) (:)] leaf P (gP/m2)
   livestemp                => veg_ps%livestemp                 , & ! Input: [real(r8) (:)] livestem P (gP/m2)
   grainp                   => veg_ps%grainp                    , & ! Input: [real(r8) (:)] grain P (gP/m2)
   cpool_to_grainc          => veg_cf%cpool_to_grainc           , & ! Input: [real(r8) (:)] allocation to grain C (gC/m2/s)
   cpool_to_livestemc       => veg_cf%cpool_to_livestemc        , & ! Input: [real(r8) (:)] allocation to live stem C (gC/m2/s)
   cpool_to_leafc           => veg_cf%cpool_to_leafc            , & ! Input: [real(r8) (:)] allocation to leaf C (gC/m2/s)
   npool_to_grainn          => veg_nf%npool_to_grainn           , & ! Input: [real(r8) (:)] allocation to grain N (gN/m2/s)
   npool_to_leafn           => veg_nf%npool_to_leafn            , & ! Input: [real(r8) (:)] allocation to leaf N (gN/m2/s)
   npool_to_livestemn       => veg_nf%npool_to_livestemn        , & ! Input: [real(r8) (:)] allocation to live stem N (gN/m2/s)
   ppool_to_grainp          => veg_pf%ppool_to_grainp           , & ! Input: [real(r8) (:)] allocation to grain P (gP/m2/s)
   ppool_to_leafp           => veg_pf%ppool_to_leafp            , & ! Input: [real(r8) (:)] allocation to leaf P (gP/m2/s)
   ppool_to_livestemp       => veg_pf%ppool_to_livestemp        , & ! Input: [real(r8) (:)] allocation to live stem P (gP/m2/s)
   hrv_leafc_to_prod1c      => veg_cf%hrv_leafc_to_prod1c       , & ! Input: [real(r8) (:)] crop leaf C harvested
   hrv_livestemc_to_prod1c  => veg_cf%hrv_livestemc_to_prod1c   , & ! Input: [real(r8) (:)] crop live stem C harvested
   hrv_grainc_to_prod1c     => veg_cf%hrv_grainc_to_prod1c      , & ! Input: [real(r8) (:)] crop grainc harvested
   hrv_leafn_to_prod1n      => veg_nf%hrv_leafn_to_prod1n       , & ! Input: [real(r8) (:)] crop leaf N harvested
   hrv_livestemn_to_prod1n  => veg_nf%hrv_livestemn_to_prod1n   , & ! Input: [real(r8) (:)] crop live stem N harvested
   hrv_grainn_to_prod1n     => veg_nf%hrv_grainn_to_prod1n      , & ! Input: [real(r8) (:)] crop grainn harvested
   hrv_leafp_to_prod1p      => veg_pf%hrv_leafp_to_prod1p       , & ! Input: [real(r8) (:)] crop leaf P harvested
   hrv_livestemp_to_prod1p  => veg_pf%hrv_livestemp_to_prod1p   , & ! Input: [real(r8) (:)] crop live stem P harvested
   hrv_grainp_to_prod1p     => veg_pf%hrv_grainp_to_prod1p      , & ! Input: [real(r8) (:)] crop grainp harvested
   crpyld                   => crop_vars%crpyld_patch           , & ! InOut: [real(r8) ):)] harvested crop (bu/acre)
   dmyield                  => crop_vars%dmyield_patch            & ! InOut: [real(r8) ):)] dry matter harvested crop (t/ha)
   )

   dt = dtime_mod
   cgrain = 0.447_r8 ! Source: Zeri et al., 2013
   do fp = 1, num_ppercropp
      p = filter_ppercropp(fp)
      ! only calculate during the offset period
      if (offset_flag(p) == 1._r8) then

         if (offset_counter(p) == dt) then
         t1 = 1._r8 / dt
              ! calculate yield (crpyld = bu/acre and dmyield = t/ha)
              if (ivt(p)==nsugarcane .or. ivt(p)==nsugarcaneirrig) then
                   crpyld(p)    = (grainc(p)+cpool_to_grainc(p)*dt) * fyield(ivt(p)) * convfact(ivt(p)) / (cgrain * 1000)
                   dmyield(p)   = (grainc(p)+cpool_to_grainc(p)*dt) * fyield(ivt(p)) * 0.01 / cgrain
              else
                   ! for perennial bioenergy grass yield comes from leaf and stem harvest
                   crpyld(p)  = presharv(ivt(p)) * (leafc(p) + cpool_to_leafc(p)*dt + &
                           livestemc(p) + cpool_to_livestemc(p)*dt) * convfact(ivt(p)) / (cgrain * 1000)
                   dmyield(p) = presharv(ivt(p)) * (leafc(p) + cpool_to_leafc(p)*dt + &
                           livestemc(p) + cpool_to_livestemc(p)*dt) * 0.01 /cgrain
              end if

              !calculate harvested carbon and nitrogen; remaining goes into litterpool
              hrv_leafc_to_prod1c(p)  = presharv(ivt(p)) * ((t1 * leafc(p)) + cpool_to_leafc(p))
              hrv_livestemc_to_prod1c(p)  =  presharv(ivt(p)) * ((t1 * livestemc(p)) + cpool_to_livestemc(p))

              ! Do the same for Nitrogen
              hrv_leafn_to_prod1n(p) = presharv(ivt(p)) * ((t1 * leafn(p)) + npool_to_leafn(p))
              hrv_livestemn_to_prod1n(p) = presharv(ivt(p)) * ((t1 * livestemn(p)) + npool_to_livestemn(p))

              ! Do the same for Phosphorus
              hrv_leafp_to_prod1p(p) = presharv(ivt(p)) * ((t1 * leafp(p)) + ppool_to_leafp(p))
              hrv_livestemp_to_prod1p(p) = presharv(ivt(p)) * ((t1 * livestemp(p)) + ppool_to_livestemp(p))

              if (ivt(p)==nsugarcane .or. ivt(p)==nsugarcaneirrig) then
                  hrv_grainc_to_prod1c(p) = t1 * grainc(p) + cpool_to_grainc(p)
                  hrv_grainn_to_prod1n(p) = t1 * grainn(p) + npool_to_grainn(p)
                  hrv_grainp_to_prod1p(p) = t1 * grainp(p) + ppool_to_grainp(p)
              end if
         end if ! offseddt_counter

      end if ! offset_flag
   end do

   ! gather all pft-level fluxes from harvest to the column
   ! for C and N inputs

    end associate
 end subroutine CNPerennialCropHarvest

  !-----------------------------------------------------------------------
  subroutine CNOffsetLitterfall (num_soilp, filter_soilp, &
       cnstate_vars)
    !
    ! !DESCRIPTION:
    ! Determines the flux of C and N from displayed pools to litter
    ! pools during the phenological offset period.
    !
    ! !USES:
      !$acc routine seq
    use pftvarcon , only : iscft
    !
    ! !ARGUMENTS:
    integer                 , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                 , intent(in)    :: filter_soilp(:) ! filter for soil patches
    type(cnstate_type)      , intent(inout) :: cnstate_vars

    !
    ! !LOCAL VARIABLES:
    integer :: p, c         ! indices
    integer :: fp           ! lake filter pft index
    real(r8):: t1           ! temporary variable
    real(r8):: dt
    !-----------------------------------------------------------------------

    associate(                                                                     &
         ivt                   =>    veg_pp%itype                                   , & ! Input:  [integer  (:) ]  pft vegetation type

         leafcn                =>    veg_vp%leafcn                           , & ! Input:  [real(r8) (:) ]  leaf C:N (gC/gN)
         lflitcn               =>    veg_vp%lflitcn                          , & ! Input:  [real(r8) (:) ]  leaf litter C:N (gC/gN)
         frootcn               =>    veg_vp%frootcn                          , & ! Input:  [real(r8) (:) ]  fine root C:N (gC/gN)
         livewdcn              =>    veg_vp%livewdcn                         , & ! Input:  [real(r8) (:) ]  live wood C:N (gC/gN)
         graincn               =>    veg_vp%graincn                          , & ! Input:  [real(r8) (:) ]  grain C:N (gC/gN)
         presharv              =>    veg_vp%presharv                         , & ! Input:  [real(r8) (:) ]  porportion of residue harvested

         leafcp                =>    veg_vp%leafcp                           , & ! Input:  [real(r8) (:) ]  leaf C:P (gC/gP)
         lflitcp               =>    veg_vp%lflitcp                          , & ! Input:  [real(r8) (:) ]  leaf litter C:P (gC/gP)
         frootcp               =>    veg_vp%frootcp                          , & ! Input:  [real(r8) (:) ]  fine root C:P (gC/gP)
         livewdcp              =>    veg_vp%livewdcp                         , & ! Input:  [real(r8) (:) ]  live wood C:P (gC/gP)
         graincp               =>    veg_vp%graincp                          , & ! Input:  [real(r8) (:) ]  grain C:P (gC/gP)

         offset_flag           =>    cnstate_vars%offset_flag_patch              , & ! Input:  [real(r8) (:) ]  offset flag
         offset_counter        =>    cnstate_vars%offset_counter_patch           , & ! Input:  [real(r8) (:) ]  offset days counter

         leafc                 =>    veg_cs%leafc                , & ! Input:  [real(r8) (:) ]  (gC/m2) leaf C
         frootc                =>    veg_cs%frootc               , & ! Input:  [real(r8) (:) ]  (gC/m2) fine root C
         grainc                =>    veg_cs%grainc               , & ! Input:  [real(r8) (:) ]  (gC/m2) grain C
         livestemc             =>    veg_cs%livestemc            , & ! Input:  [real(r8) (:) ]  (gC/m2) livestem C

         cpool_to_grainc       =>    veg_cf%cpool_to_grainc       , & ! Input:  [real(r8) (:) ]  allocation to grain C (gC/m2/s)
         cpool_to_livestemc    =>    veg_cf%cpool_to_livestemc    , & ! Input:  [real(r8) (:) ]  allocation to live stem C (gC/m2/s)
         cpool_to_leafc        =>    veg_cf%cpool_to_leafc        , & ! Input:  [real(r8) (:) ]  allocation to leaf C (gC/m2/s)
         cpool_to_frootc       =>    veg_cf%cpool_to_frootc       , & ! Input:  [real(r8) (:) ]  allocation to fine root C (gC/m2/s)
         prev_leafc_to_litter  =>    veg_cf%prev_leafc_to_litter  , & ! Output: [real(r8) (:) ]  previous timestep leaf C litterfall flux (gC/m2/s)
         prev_frootc_to_litter =>    veg_cf%prev_frootc_to_litter , & ! Output: [real(r8) (:) ]  previous timestep froot C litterfall flux (gC/m2/s)
         leafc_to_litter       =>    veg_cf%leafc_to_litter       , & ! Output: [real(r8) (:) ]  leaf C litterfall (gC/m2/s)
         frootc_to_litter      =>    veg_cf%frootc_to_litter      , & ! Output: [real(r8) (:) ]  fine root C litterfall (gC/m2/s)
         livestemc_to_litter   =>    veg_cf%livestemc_to_litter   , & ! Output: [real(r8) (:) ]  live stem C litterfall (gC/m2/s)
         grainc_to_food        =>    veg_cf%grainc_to_food        , & ! Output: [real(r8) (:) ]  grain C to food (gC/m2/s)

         livestemn_to_litter   =>    veg_nf%livestemn_to_litter , & ! Output: [real(r8) (:) ]  livestem N to litter (gN/m2/s)
         grainn_to_food        =>    veg_nf%grainn_to_food      , & ! Output: [real(r8) (:) ]  grain N to food (gN/m2/s)
         leafn_to_litter       =>    veg_nf%leafn_to_litter     , & ! Output: [real(r8) (:) ]  leaf N litterfall (gN/m2/s)
         leafn_to_retransn     =>    veg_nf%leafn_to_retransn   , & ! Output: [real(r8) (:) ]  leaf N to retranslocated N pool (gN/m2/s)
         frootn_to_litter      =>    veg_nf%frootn_to_litter    , & ! Output: [real(r8) (:) ]  fine root N litterfall (gN/m2/s)

         livestemp_to_litter   =>    veg_pf%livestemp_to_litter , & ! Output: [real(r8) (:) ]  livestem P to litter (gP/m2/s)
         grainp_to_food        =>    veg_pf%grainp_to_food      , & ! Output: [real(r8) (:) ]  grain P to food (gP/m2/s)
         leafp_to_litter       =>    veg_pf%leafp_to_litter     , & ! Output: [real(r8) (:) ]  leaf P litterfall (gP/m2/s)
         leafp_to_retransp     =>    veg_pf%leafp_to_retransp   , & ! Output: [real(r8) (:) ]  leaf P to retranslocated P pool (gP/m2/s)
         frootp_to_litter      =>    veg_pf%frootp_to_litter    , & ! Output: [real(r8) (:) ]  fine root P litterfall (gP/m2/s)

         prev_leafn_to_litter  =>    veg_nf%prev_leafn_to_litter    , & ! Output: [real(r8) (:) ]  previous timestep leaf N litterfall flux (gN/m2/s)
         prev_frootn_to_litter =>    veg_nf%prev_frootn_to_litter   , & ! Output: [real(r8) (:) ]  previous timestep froot N litterfall flux (gN/m2/s)
         prev_leafp_to_litter  =>    veg_pf%prev_leafp_to_litter  , & ! Output: [real(r8) (:) ]  previous timestep leaf P litterfall flux (gP/m2/s)
         prev_frootp_to_litter =>    veg_pf%prev_frootp_to_litter , & ! Output: [real(r8) (:) ]  previous timestep froot P litterfall flux (gP/m2/s)
         leafn                 =>    veg_ns%leafn                  , & ! Input:  [real(r8) (:) ]  (gN/m2) leaf N
         frootn                =>    veg_ns%frootn                 , & ! Input:  [real(r8) (:) ]  (gN/m2) fine root N
         livestemn             =>    veg_ns%livestemn              , & ! Input:  [real(r8) (:) ]  (gN/m2) livestem N
         leafp                 =>    veg_ps%leafp                , & ! Input:  [real(r8) (:) ]  (gP/m2) leaf P
         frootp                =>    veg_ps%frootp               , & ! Input:  [real(r8) (:) ]  (gP/m2) fine root P
         livestemp             =>    veg_ps%livestemp            , & ! Input:  [real(r8) (:) ]  (gP/m2) livestem P
         npool_to_leafn        =>    veg_nf%npool_to_leafn          , &
         npool_to_frootn       =>    veg_nf%npool_to_frootn         , &
         npool_to_livestemn    =>    veg_nf%npool_to_livestemn      , &
         ppool_to_leafp        =>    veg_pf%ppool_to_leafp        , &
         ppool_to_frootp       =>    veg_pf%ppool_to_frootp       , &
         ppool_to_livestemp    =>    veg_pf%ppool_to_livestemp    , &
         hrv_leafc_to_prod1c   =>    veg_cf%hrv_leafc_to_prod1c       , & ! Input:  [real(r8) (:)] crop leafc harvested
         hrv_livestemc_to_prod1c  => veg_cf%hrv_livestemc_to_prod1c   , & ! Input:  [real(r8) (:)] crop stemc harvested
         hrv_leafn_to_prod1n   =>    veg_nf%hrv_leafn_to_prod1n     , & ! Input:  [real(r8) (:)] crop leafn harvested
         hrv_livestemn_to_prod1n  => veg_nf%hrv_livestemn_to_prod1n , & ! Input:  [real(r8) (:)] crop stemn harvested
         hrv_leafp_to_prod1p   =>    veg_pf%hrv_leafp_to_prod1p   , & ! Input:  [real(r8) (:)] crop leafp harvested
         hrv_livestemp_to_prod1p  => veg_pf%hrv_livestemp_to_prod1p & ! Input:  [real(r8) (:)] crop stemp harvested
         )

      ! The litterfall transfer rate starts at 0.0 and increases linearly
      ! over time, with displayed growth going to 0.0 on the last day of litterfall
      dt = dtime_mod
      do fp = 1,num_soilp
         p = filter_soilp(fp)

         ! only calculate fluxes during offset period
         if (offset_flag(p) == 1._r8) then

            ! Treat a positive remainder shorter than this timestep as the final step.
            if (offset_counter(p) <= dt) then
               t1 = 1.0_r8 / dt
               if (iscft(ivt(p))) then
               ! this assumes crop offsets are one-timestep events
               ! if this were ever changed, we'd need to add code to the "else"
                  if (use_cropman) then
                     ! Negative litterfall can create negative residue pools and
                     ! surface residue cover.  The original ELM can tolerate
                     ! negative litterfall, so keep this clamp in the cropman
                     ! path rather than changing the baseline calculation.
                     leafc_to_litter(p) = max(0._r8, (1.0_r8 - presharv(ivt(p))) * ((t1 * leafc(p)) + cpool_to_leafc(p)) )
                     frootc_to_litter(p) = max(0._r8, t1 * frootc(p) + cpool_to_frootc(p) )
                     livestemc_to_litter(p) = max(0._r8, (1.0_r8 - presharv(ivt(p))) * ((t1 * livestemc(p)) + cpool_to_livestemc(p)) )
                  else
                     leafc_to_litter(p) = (1.0_r8 - presharv(ivt(p))) * ((t1 * leafc(p)) + cpool_to_leafc(p))
                     frootc_to_litter(p) = t1 * frootc(p) + cpool_to_frootc(p)
                     livestemc_to_litter(p) = (1.0_r8 - presharv(ivt(p))) * ((t1 * livestemc(p)) + cpool_to_livestemc(p))
                  end if
               else
                  if (use_cropman) then
                     leafc_to_litter(p)  = max(0._r8, t1 * leafc(p)  + cpool_to_leafc(p) )
                     frootc_to_litter(p) = max(0._r8, t1 * frootc(p) + cpool_to_frootc(p) )
                  else
                     leafc_to_litter(p)  = t1 * leafc(p)  + cpool_to_leafc(p)
                     frootc_to_litter(p) = t1 * frootc(p) + cpool_to_frootc(p)
                  end if
               end if
            else
               t1 = min(dt * 2.0_r8 / (offset_counter(p) * offset_counter(p)), 1.0_r8 / dt)
               if (use_cropman) then
                  leafc_to_litter(p)  = max(0._r8, prev_leafc_to_litter(p)  + t1*(leafc(p)  - prev_leafc_to_litter(p)*offset_counter(p)) )
                  frootc_to_litter(p) = max(0._r8, prev_frootc_to_litter(p) + t1*(frootc(p) - prev_frootc_to_litter(p)*offset_counter(p)) )
               else
                  leafc_to_litter(p)  = prev_leafc_to_litter(p)  + t1*(leafc(p)  - prev_leafc_to_litter(p)*offset_counter(p))
                  frootc_to_litter(p) = prev_frootc_to_litter(p) + t1*(frootc(p) - prev_frootc_to_litter(p)*offset_counter(p))
               end if
            end if

            if ( nu_com .eq. 'RD') then
               if (iscft(ivt(p))) then
                  if (offset_counter(p) <= dt) then
                      t1 = 1.0_r8 / dt

                     ! this assumes crop offsets are one-timestep events
                     ! if this were ever changed, we'd need to add code to the
                     ! "else"
                     leafn_to_litter(p) = (t1 * leafn(p) + npool_to_leafn(p)) - hrv_leafn_to_prod1n(p)
                     leafp_to_litter(p) = (t1 * leafp(p) + ppool_to_leafp(p)) - hrv_leafp_to_prod1p(p)

                     frootn_to_litter(p) = t1 * frootn(p) + npool_to_frootn(p)
                     frootp_to_litter(p) = t1 * frootp(p) + ppool_to_frootp(p)

                     livestemn_to_litter(p) = (t1 * livestemn(p) + npool_to_livestemn(p)) - hrv_livestemn_to_prod1n(p)
                     livestemp_to_litter(p) = (t1 * livestemp(p) + ppool_to_livestemp(p)) - hrv_livestemp_to_prod1p(p)
                  end if
               else
                  ! calculate the leaf N litterfall and retranslocation
                  leafn_to_litter(p)   = leafc_to_litter(p)  / lflitcn(ivt(p))
                  leafn_to_retransn(p) = (leafc_to_litter(p) / leafcn(ivt(p))) - leafn_to_litter(p)

                  ! calculate fine root N litterfall (no retranslocation of fine root N)
                  frootn_to_litter(p) = frootc_to_litter(p) / frootcn(ivt(p))

                  ! calculate the leaf P litterfall and retranslocation
                  leafp_to_litter(p)   = leafc_to_litter(p)  / lflitcp(ivt(p))
                  leafp_to_retransp(p) = (leafc_to_litter(p) / leafcp(ivt(p))) - leafp_to_litter(p)

                  ! calculate fine root P litterfall (no retranslocation of fine root N)
                  frootp_to_litter(p) = frootc_to_litter(p) / frootcp(ivt(p))
               end if
            else
               if (offset_counter(p) <= dt) then
                  t1 = 1.0_r8 / dt
                  if (iscft(ivt(p))) then
                     ! this assumes crop offsets are one-timestep events
                     ! if this were ever changed, we'd need to add code to the "else"
                     leafn_to_litter(p) = (1.0_r8 - presharv(ivt(p))) * ((t1 * leafn(p)) + npool_to_leafn(p))
                     leafp_to_litter(p) = (1.0_r8 - presharv(ivt(p))) * ((t1 * leafp(p)) + ppool_to_leafp(p))

                     frootn_to_litter(p) = t1 * frootn(p) + npool_to_frootn(p)
                     frootp_to_litter(p) = t1 * frootp(p) + ppool_to_frootp(p)

                     livestemn_to_litter(p) = (1.0_r8 - presharv(ivt(p))) * ((t1 * livestemn(p)) + npool_to_livestemn(p))
                     livestemp_to_litter(p) = (1.0_r8 - presharv(ivt(p))) * ((t1 * livestemp(p)) + ppool_to_livestemp(p))

                  else
                     leafn_to_litter(p)   = (max(t1 * leafn(p),0._r8) + npool_to_leafn(p))*0.38_r8
                     leafn_to_retransn(p) = (max(t1 * leafn(p),0._r8) + npool_to_leafn(p))*0.62_r8
                     frootn_to_litter(p)  = max(t1 * frootn(p),0._r8) + npool_to_frootn(p)

                     leafp_to_litter(p)   = (max(t1 * leafp(p),0._r8) + ppool_to_leafp(p))*0.35_r8
                     leafp_to_retransp(p) = (max(t1 * leafp(p),0._r8) + ppool_to_leafp(p))*0.65_r8
                     frootp_to_litter(p)  = max(t1 * frootp(p),0._r8) + ppool_to_frootp(p)
                  end if
               else
                  leafn_to_litter(p)   = max(min(leafc_to_litter(p) / max(leafc(p), 1.e-20_r8) * leafn(p), t1 * leafn(p)),0._r8)* 0.38_r8
                  leafn_to_retransn(p) = max(min(leafc_to_litter(p) / max(leafc(p), 1.e-20_r8) * leafn(p), t1 * leafn(p)),0._r8) * 0.62_r8
                  frootn_to_litter(p)  = max(min(frootc_to_litter(p)/max(frootc(p), 1.e-20_r8) * frootn(p),t1 * frootn(p)),0._r8)

                  leafp_to_litter(p)   = max(min(leafc_to_litter(p) / max(leafc(p), 1.e-20_r8) * leafp(p), t1 * leafp(p)),0._r8) * 0.35_r8
                  leafp_to_retransp(p) = max(min(leafc_to_litter(p) / max(leafc(p), 1.e-20_r8) * leafp(p), t1 * leafp(p)),0._r8) * 0.65_r8
                  frootp_to_litter(p)  = max(min(frootc_to_litter(p)/max(frootc(p), 1.e-20_r8) * frootp(p), t1 * frootp(p)),0._r8)
               end if
            end if

            ! save the current litterfall fluxes
            prev_leafc_to_litter(p)  = leafc_to_litter(p)
            prev_frootc_to_litter(p) = frootc_to_litter(p)

         end if ! end if offset period

      end do ! end pft loop

    end associate

  end subroutine CNOffsetLitterfall

  !-----------------------------------------------------------------------
  subroutine CNBackgroundLitterfall (num_soilp, filter_soilp, &
       cnstate_vars)
    !
    ! !DESCRIPTION:
    ! Determines the flux of C and N from displayed pools to litter
    ! pools as the result of background litter fall.
    !
    ! !ARGUMENTS:
      !$acc routine seq
    integer                 , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                 , intent(in)    :: filter_soilp(:) ! filter for soil patches
    type(cnstate_type)      , intent(in)    :: cnstate_vars

    ! !LOCAL VARIABLES:
    integer :: p            ! indices
    integer :: fp           ! lake filter pft index
    !-----------------------------------------------------------------------

    associate(                                                               &
         ivt               =>    veg_pp%itype                                 , & ! Input:  [integer  (:) ]  pft vegetation type

         leafcn            =>    veg_vp%leafcn                         , & ! Input:  [real(r8) (:) ]  leaf C:N (gC/gN)
         lflitcn           =>    veg_vp%lflitcn                        , & ! Input:  [real(r8) (:) ]  leaf litter C:N (gC/gN)
         frootcn           =>    veg_vp%frootcn                        , & ! Input:  [real(r8) (:) ]  fine root C:N (gC/gN)

         leafcp            =>    veg_vp%leafcp                         , & ! Input:  [real(r8) (:) ]  leaf C:P (gC/gP)
         lflitcp           =>    veg_vp%lflitcp                        , & ! Input:  [real(r8) (:) ]  leaf litter C:P (gC/gP)
         frootcp           =>    veg_vp%frootcp                        , & ! Input:  [real(r8) (:) ]  fine root C:P (gC/gP)

         bglfr_leaf        =>    cnstate_vars%bglfr_leaf_patch            , & ! Input:  [real(r8) (:) ]  background leaf litterfall rate (1/s)
         bglfr_froot       =>    cnstate_vars%bglfr_froot_patch           , & ! Input:  [real(r8) (:) ]  background fine root litterfall rate (1/s)

         leafc             =>    veg_cs%leafc              , & ! Input:  [real(r8) (:) ]  (gC/m2) leaf C
         frootc            =>    veg_cs%frootc             , & ! Input:  [real(r8) (:) ]  (gC/m2) fine root C

         leafc_to_litter   =>    veg_cf%leafc_to_litter     , & ! Output: [real(r8) (:) ]
         frootc_to_litter  =>    veg_cf%frootc_to_litter    , & ! Output: [real(r8) (:) ]

         leafn_to_litter   =>    veg_nf%leafn_to_litter   , & ! Output: [real(r8) (:) ]
         leafn_to_retransn =>    veg_nf%leafn_to_retransn , & ! Output: [real(r8) (:) ]
         frootn_to_litter  =>    veg_nf%frootn_to_litter  , & ! Output: [real(r8) (:) ]

         leafp_to_litter   =>    veg_pf%leafp_to_litter   , & ! Output: [real(r8) (:) ]
         leafp_to_retransp =>    veg_pf%leafp_to_retransp , & ! Output: [real(r8) (:) ]
         frootp_to_litter  =>    veg_pf%frootp_to_litter  , & ! Output: [real(r8) (:) ]

         leafn             =>    veg_ns%leafn              , &
         frootn            =>    veg_ns%frootn             , &
         leafp             =>    veg_ps%leafp            , &
         frootp            =>    veg_ps%frootp             &
         )


      ! patch loop
      do fp = 1,num_soilp
         p = filter_soilp(fp)

         ! only calculate these fluxes if the background litterfall rate is non-zero
         if (bglfr_leaf(p) > 0._r8) then
            ! units for bglfr are already 1/s
            if (use_cropman) then
               leafc_to_litter(p)  = max(0._r8, bglfr_leaf(p) * leafc(p) )
               frootc_to_litter(p) = max(0._r8, bglfr_froot(p) * frootc(p) )
            else
               leafc_to_litter(p)  = bglfr_leaf(p) * leafc(p)
               frootc_to_litter(p) = bglfr_froot(p) * frootc(p)
            end if

            if ( nu_com .eq. 'RD') then
               ! calculate the leaf N litterfall and retranslocation
               leafn_to_litter(p)   = leafc_to_litter(p)  / lflitcn(ivt(p))
               leafn_to_retransn(p) = (leafc_to_litter(p) / leafcn(ivt(p))) - leafn_to_litter(p)

               ! calculate fine root N litterfall (no retranslocation of fine root N)
               frootn_to_litter(p) = frootc_to_litter(p) / frootcn(ivt(p))

               ! calculate the leaf P litterfall and retranslocation
               leafp_to_litter(p)   = leafc_to_litter(p)  / lflitcp(ivt(p))
               leafp_to_retransp(p) = (leafc_to_litter(p) / leafcp(ivt(p))) - leafp_to_litter(p)

               ! calculate fine root P litterfall (no retranslocation of fine root P)
               frootp_to_litter(p) = frootc_to_litter(p) / frootcp(ivt(p))
            else
               ! calculate the leaf N litterfall and retranslocation
               leafn_to_litter(p)   = bglfr_leaf(p) * leafn(p) * 0.38_r8 ! 62% N resorption rate; LEONARDUS VERGUTZ 2012 Ecological Monographs 82(2) 205-220.
               leafn_to_retransn(p) = bglfr_leaf(p) * leafn(p) - leafn_to_litter(p)

               ! calculate fine root N litterfall (no retranslocation of fine root N)
               frootn_to_litter(p) = bglfr_froot(p) * frootn(p)

               ! calculate the leaf P litterfall and retranslocation
               leafp_to_litter(p)   = bglfr_leaf(p) * leafp(p) * 0.35_r8 ! 65% P resorption rate; LEONARDUS VERGUTZ 2012 Ecological Monographs 82(2) 205-220.
               leafp_to_retransp(p) = bglfr_leaf(p) * leafp(p) - leafp_to_litter(p)

               ! calculate fine root P litterfall (no retranslocation of fine root P)
               frootp_to_litter(p) = bglfr_froot(p) * frootp(p) ! fine root P retranslocation occur (but not N retranslocation), why not include it here
            end if
         end if
      end do

    end associate

  end subroutine CNBackgroundLitterfall

  !-----------------------------------------------------------------------
  subroutine CNLivewoodTurnover (num_soilp, filter_soilp)
    !
    ! !DESCRIPTION:
    ! Determines the flux of C and N from live wood to
    ! dead wood pools, for stem and coarse root.
    ! add phosphorus flux - X.YANG
    use elm_varcon       , only : secspday
    use elm_time_manager , only : get_days_per_year
    !
    ! !ARGUMENTS:
      !$acc routine seq
    integer                  , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                  , intent(in)    :: filter_soilp(:) ! filter for soil patches
    !
    ! !LOCAL VARIABLES:
    integer :: p            ! indices
    integer :: fp           ! lake filter pft index
    real(r8):: ctovr        ! temporary variable for carbon turnover
    real(r8):: ntovr        ! temporary variable for nitrogen turnover
    real(r8):: ptovr        ! temporary variable for phosphorus turnover
    real(r8):: dayspyr      ! days per year
    !-----------------------------------------------------------------------

    associate(                                                                             &
         ivt                      =>    veg_pp%itype                                        , & ! Input:  [integer  (:) ]  pft vegetation type

         woody                    =>    veg_vp%woody                                 , & ! Input:  [real(r8) (:) ]  woody lifeform flag (0 = non-woody, 1 = tree, 2 = shrub)
         livewdcn                 =>    veg_vp%livewdcn                              , & ! Input:  [real(r8) (:) ]  live wood (phloem and ray parenchyma) C:N (gC/gN)
         deadwdcn                 =>    veg_vp%deadwdcn                              , & ! Input:  [real(r8) (:) ]  dead wood (xylem and heartwood) C:N (gC/gN)

         livestemc                =>    veg_cs%livestemc                 , & ! Input:  [real(r8) (:) ]  (gC/m2) live stem C
         livecrootc               =>    veg_cs%livecrootc                , & ! Input:  [real(r8) (:) ]  (gC/m2) live coarse root C

         rhizome_long             =>    veg_vp%rhizome_long             , & ! Input:  [real(r8) (:) ]  rhizome longevity (yrs)                              

         livestemn                =>    veg_ns%livestemn               , & ! Input:  [real(r8) (:) ]  (gN/m2) live stem N
         livecrootn               =>    veg_ns%livecrootn              , & ! Input:  [real(r8) (:) ]  (gN/m2) live coarse root N

         livestemp                =>    veg_ps%livestemp               , & ! Input:  [real(r8) (:) ]  (gN/m2) live stem N
         livecrootp               =>    veg_ps%livecrootp              , & ! Input:  [real(r8) (:) ]  (gN/m2) live coarse root N

         livestemc_to_deadstemc   =>    veg_cf%livestemc_to_deadstemc     , & ! Output: [real(r8) (:) ]
         livecrootc_to_deadcrootc =>    veg_cf%livecrootc_to_deadcrootc   , & ! Output: [real(r8) (:) ]
         livecrootc_to_litter     =>    veg_cf%livecrootc_to_litter   , & ! Output: [real(r8) (:) ] 

         livestemn_to_deadstemn   =>    veg_nf%livestemn_to_deadstemn   , & ! Output: [real(r8) (:) ]
         livestemn_to_retransn    =>    veg_nf%livestemn_to_retransn    , & ! Output: [real(r8) (:) ]
         livecrootn_to_deadcrootn =>    veg_nf%livecrootn_to_deadcrootn , & ! Output: [real(r8) (:) ]
         livecrootn_to_retransn   =>    veg_nf%livecrootn_to_retransn   , & ! Output: [real(r8) (:) ]
         livecrootn_to_litter     =>    veg_nf%livecrootn_to_litter   , & ! Output: [real(r8) (:) ] 

         livewdcp                 =>    veg_vp%livewdcp                              , & ! Input:  [real(r8) (:) ]  live wood (phloem and ray parenchyma) C:P (gC/gP)
         deadwdcp                 =>    veg_vp%deadwdcp                              , & ! Input:  [real(r8) (:) ]  dead wood (xylem and heartwood) C:P (gC/gP)
         livestemp_to_deadstemp   =>    veg_pf%livestemp_to_deadstemp   , & ! Output: [real(r8) (:) ]
         livestemp_to_retransp    =>    veg_pf%livestemp_to_retransp    , & ! Output: [real(r8) (:) ]
         livecrootp_to_deadcrootp =>    veg_pf%livecrootp_to_deadcrootp , & ! Output: [real(r8) (:) ]
         livecrootp_to_retransp   =>    veg_pf%livecrootp_to_retransp   , & ! Output: [real(r8) (:) ]
         livecrootp_to_litter     =>    veg_pf%livecrootp_to_litter     & ! Output: [real(r8) (:) ] 
         )

      
      dayspyr = get_days_per_year()

      ! patch loop
      do fp = 1,num_soilp
         p = filter_soilp(fp)

         ! only calculate these fluxes for woody types
         if (woody(ivt(p)) >= 1.0_r8) then
            ! These are only used for nonwoody rhizomes
            livecrootc_to_litter(p) = 0.0_r8
            livecrootn_to_litter(p) = 0.0_r8
            livecrootp_to_litter(p) = 0.0_r8
            
            if ( nu_com .eq. 'RD') then
               ! live stem to dead stem turnover

               ctovr = livestemc(p) * lwtop
               ntovr = ctovr / livewdcn(ivt(p))
               ptovr = ctovr / livewdcp(ivt(p))

               livestemc_to_deadstemc(p) = ctovr
               livestemn_to_deadstemn(p) = ctovr / deadwdcn(ivt(p))
               livestemn_to_retransn(p)  = ntovr - livestemn_to_deadstemn(p)

               livestemp_to_deadstemp(p) = ctovr / deadwdcp(ivt(p))
               livestemp_to_retransp(p)  = ptovr - livestemp_to_deadstemp(p)
               ! live coarse root to dead coarse root turnover

               ctovr = livecrootc(p) * lwtop
               ntovr = ctovr / livewdcn(ivt(p))
               ptovr = ctovr / livewdcp(ivt(p))

               livecrootc_to_deadcrootc(p) = ctovr
               livecrootn_to_deadcrootn(p) = ctovr / deadwdcn(ivt(p))
               livecrootn_to_retransn(p)  = ntovr - livecrootn_to_deadcrootn(p)

               livecrootp_to_deadcrootp(p) = ctovr / deadwdcp(ivt(p))
               livecrootp_to_retransp(p)  = ptovr - livecrootp_to_deadcrootp(p)
            else
               ! live stem to dead stem turnover

               ctovr = livestemc(p) * lwtop
               ntovr = livestemn(p) * lwtop
               ptovr = livestemp(p) * lwtop

               livestemc_to_deadstemc(p) = ctovr
               livestemn_to_deadstemn(p) = ntovr * livewdcn(ivt(p))/deadwdcn(ivt(p)) ! N retranslocation
               livestemn_to_retransn(p)  = ntovr - livestemn_to_deadstemn(p)

               livestemp_to_deadstemp(p) = ptovr*  livewdcp(ivt(p))/deadwdcp(ivt(p)) ! P retranslocation
               livestemp_to_retransp(p)  = ptovr - livestemp_to_deadstemp(p)
               ! live coarse root to dead coarse root turnover

               ctovr = livecrootc(p) * lwtop
               ntovr = livecrootn(p) * lwtop
               ptovr = livecrootp(p) * lwtop

               livecrootc_to_deadcrootc(p) = ctovr
               livecrootn_to_deadcrootn(p) = ntovr * livewdcn(ivt(p))/deadwdcn(ivt(p)) ! N retranslocation
               livecrootn_to_retransn(p)  = ntovr - livecrootn_to_deadcrootn(p)

               livecrootp_to_deadcrootp(p) = ptovr *  livewdcp(ivt(p))/deadwdcp(ivt(p)) ! P retranslocation
               livecrootp_to_retransp(p)  = ptovr - livecrootp_to_deadcrootp(p)
            end if

         else  ! If not woody, do rhizome turnover
           if ( nu_com .eq. 'RD') then
               if(rhizome_long(ivt(p))>0.0_r8) then
                 ctovr = livecrootc(p) / (rhizome_long(ivt(p))*dayspyr*secspday)
                 ntovr = livecrootn(p) / (rhizome_long(ivt(p))*dayspyr*secspday)
                 ptovr = livecrootp(p) / (rhizome_long(ivt(p))*dayspyr*secspday)
               else
                 ctovr = 0.0_r8
                 ntovr = 0.0_r8
                 ptovr = 0.0_r8
               endif

               livecrootc_to_litter(p) = ctovr
               livecrootn_to_litter(p) = ntovr ! This assumes no retranslocation
               livecrootn_to_retransn(p)  = 0.0_r8
               
               livecrootp_to_litter(p) = ptovr
               livecrootp_to_retransp(p)  = 0.0_r8
               
           end if
         end if

      end do

    end associate

  end subroutine CNLivewoodTurnover

  !-----------------------------------------------------------------------
  subroutine CNLitterToColumn (num_soilp, filter_soilp, &
       cnstate_vars)
    !
    ! !DESCRIPTION:
    ! called at the end of cn_phenology to gather all pft-level litterfall fluxes
    ! to the column level and assign them to the three litter pools
    !
    ! !USES:
      !$acc routine seq
    use elm_varpar , only : max_patch_per_col, nlevdecomp
    use pftvarcon  , only : iscft
    use elm_varctl , only : use_cropman
    !
    ! !ARGUMENTS:
    integer                 , intent(in)    :: num_soilp       ! number of soil columns in filter
    integer                 , intent(in)    :: filter_soilp(:) ! filter for soil columns
    type(cnstate_type)      , intent(in)    :: cnstate_vars

    ! !LOCAL VARIABLES:
    integer :: fp,c,p,j       ! indices
    real(r8):: wt_col
    !-----------------------------------------------------------------------

    associate(                                                                                       &
         ivt                                 =>    veg_pp%itype                                       , & ! Input:  [integer  (:)   ]  pft vegetation type
         wtcol                               =>    veg_pp%wtcol                                       , & ! Input:  [real(r8) (:)   ]  weight (relative to column) for this pft (0-1)

         lf_flab                             =>    veg_vp%lf_flab                              , & ! Input:  [real(r8) (:)   ]  leaf litter labile fraction
         lf_fcel                             =>    veg_vp%lf_fcel                              , & ! Input:  [real(r8) (:)   ]  leaf litter cellulose fraction
         lf_flig                             =>    veg_vp%lf_flig                              , & ! Input:  [real(r8) (:)   ]  leaf litter lignin fraction
         fr_flab                             =>    veg_vp%fr_flab                              , & ! Input:  [real(r8) (:)   ]  fine root litter labile fraction
         fr_fcel                             =>    veg_vp%fr_fcel                              , & ! Input:  [real(r8) (:)   ]  fine root litter cellulose fraction
         fr_flig                             =>    veg_vp%fr_flig                              , & ! Input:  [real(r8) (:)   ]  fine root litter lignin fraction

         leaf_prof                           =>    cnstate_vars%leaf_prof_patch                    , & ! Input:  [real(r8) (:,:) ]  (1/m) profile of leaves
         froot_prof                          =>    cnstate_vars%froot_prof_patch                   , & ! Input:  [real(r8) (:,:) ]  (1/m) profile of fine roots
         croot_prof                          =>    cnstate_vars%croot_prof_patch                   , & ! Input:  [real(r8) (:,:) ]  (1/m) profile of coarse roots                     

         leafc_to_litter                     =>    veg_cf%leafc_to_litter           , & ! Input:  [real(r8) (:)   ]  leaf C litterfall (gC/m2/s)
         frootc_to_litter                    =>    veg_cf%frootc_to_litter          , & ! Input:  [real(r8) (:)   ]  fine root N litterfall (gN/m2/s)
         livestemc_to_litter                 =>    veg_cf%livestemc_to_litter       , & ! Input:  [real(r8) (:)   ]  live stem C litterfall (gC/m2/s)
         livecrootc_to_litter                 =>    veg_cf%livecrootc_to_litter       , & ! Input:  [real(r8) (:)   ]  live coarse root/rhizome C litterfall (gC/m2/s)  
!         grainc_to_food                      =>    veg_cf%grainc_to_food            , & ! Input:  [real(r8) (:)   ]  grain C to food (gC/m2/s)
         phenology_c_to_litr_met_c           =>    col_cf%phenology_c_to_litr_met_c   , & ! Output: [real(r8) (:,:) ]  C fluxes associated with phenology (litterfall and crop) to litter metabolic pool (gC/m3/s)
         phenology_c_to_litr_cel_c           =>    col_cf%phenology_c_to_litr_cel_c   , & ! Output: [real(r8) (:,:) ]  C fluxes associated with phenology (litterfall and crop) to litter cellulose pool (gC/m3/s)
         phenology_c_to_litr_lig_c           =>    col_cf%phenology_c_to_litr_lig_c   , & ! Output: [real(r8) (:,:) ]  C fluxes associated with phenology (litterfall and crop) to litter lignin pool (gC/m3/s)
         phenology_c_to_residue_met_c        =>    col_cf%phenology_c_to_residue_met_c, & ! Output: [real(r8) (:) ] C fluxes associated with phenology (litterfall and crop) to residue metabolic pool (gC/m2/s)
         phenology_c_to_residue_cel_c        =>    col_cf%phenology_c_to_residue_cel_c, & ! Output: [real(r8) (:) ] C fluxes associated with phenology (litterfall and crop) to residue cellulos pool (gC/m2/s)
         phenology_c_to_residue_lig_c        =>    col_cf%phenology_c_to_residue_lig_c, & ! Output: [real(r8) (:) ] C fluxes associated with phenology (litterfall and crop) to residue lignin pool (gC/m2/s)

         livestemn_to_litter                 =>    veg_nf%livestemn_to_litter     , & ! Input:  [real(r8) (:)   ]  livestem N to litter (gN/m2/s)
         livecrootn_to_litter                 =>  veg_nf%livecrootn_to_litter     , & ! Input:  [real(r8) (:)   ]  livecroot/rhizome N to litter (gN/m2/s)             
!         grainn_to_food                      =>    veg_nf%grainn_to_food          , & ! Input:  [real(r8) (:)   ]  grain N to food (gN/m2/s)
         leafn_to_litter                     =>    veg_nf%leafn_to_litter         , & ! Input:  [real(r8) (:)   ]  leaf N litterfall (gN/m2/s)
         frootn_to_litter                    =>    veg_nf%frootn_to_litter        , & ! Input:  [real(r8) (:)   ]  fine root N litterfall (gN/m2/s)
         phenology_n_to_litr_met_n           =>    col_nf%phenology_n_to_litr_met_n , & ! Output: [real(r8) (:,:) ]  N fluxes associated with phenology (litterfall and crop) to litter metabolic pool (gN/m3/s)
         phenology_n_to_litr_cel_n           =>    col_nf%phenology_n_to_litr_cel_n , & ! Output: [real(r8) (:,:) ]  N fluxes associated with phenology (litterfall and crop) to litter cellulose pool (gN/m3/s)
         phenology_n_to_litr_lig_n           =>    col_nf%phenology_n_to_litr_lig_n , & ! Output: [real(r8) (:,:) ]  N fluxes associated with phenology (litterfall and crop) to litter lignin pool (gN/m3/s)
         phenology_n_to_residue_met_n        =>    col_nf%phenology_n_to_residue_met_n, & ! Output: [real(r8) (:) ] N fluxes associated with phenology (litterfall and crop) to residue metabolic pool (gN/m2/s)
         phenology_n_to_residue_cel_n        =>    col_nf%phenology_n_to_residue_cel_n, & ! Output: [real(r8) (:) ] N fluxes associated with phenology (litterfall and crop) to residue cellulos pool (gN/m2/s)
         phenology_n_to_residue_lig_n        =>    col_nf%phenology_n_to_residue_lig_n, & ! Output: [real(r8) (:) ] N fluxes associated with phenology (litterfall and crop) to residue lignin pool (gN/m2/s)

         livestemp_to_litter                 =>    veg_pf%livestemp_to_litter     , & ! Input:  [real(r8) (:)   ]  livestem P to litter (gP/m2/s)
         livecrootp_to_litter                 =>    veg_pf%livecrootp_to_litter     , & ! Input:  [real(r8) (:)   ]  livecroot/rhizome P to litter (gP/m2/s)    
!         grainp_to_food                      =>    veg_pf%grainp_to_food          , & ! Input:  [real(r8) (:)   ]  grain P to food (gP/m2/s)
         leafp_to_litter                     =>    veg_pf%leafp_to_litter         , & ! Input:  [real(r8) (:)   ]  leaf P litterfall (gP/m2/s)
         frootp_to_litter                    =>    veg_pf%frootp_to_litter        , & ! Input:  [real(r8) (:)   ]  fine root P litterfall (gP/m2/s)
         phenology_p_to_litr_met_p           =>    col_pf%phenology_p_to_litr_met_p , & ! Output: [real(r8) (:,:) ]  P fluxes associated with phenology (litterfall and crop) to litter metabolic pool (gP/m3/s)
         phenology_p_to_litr_cel_p           =>    col_pf%phenology_p_to_litr_cel_p , & ! Output: [real(r8) (:,:) ]  P fluxes associated with phenology (litterfall and crop) to litter cellulose pool (gP/m3/s)
         phenology_p_to_litr_lig_p           =>    col_pf%phenology_p_to_litr_lig_p , & ! Output: [real(r8) (:,:) ]  P fluxes associated with phenology (litterfall and crop) to litter lignin pool (gP/m3/s)
         phenology_p_to_residue_met_p        =>    col_pf%phenology_p_to_residue_met_p, & ! Output: [real(r8) (:) ] P fluxes associated with phenology (litterfall and crop) to residue metabolic pool (gP/m2/s)
         phenology_p_to_residue_cel_p        =>    col_pf%phenology_p_to_residue_cel_p, & ! Output: [real(r8) (:) ] P fluxes associated with phenology (litterfall and crop) to residue cellulos pool (gP/m2/s)
         phenology_p_to_residue_lig_p        =>    col_pf%phenology_p_to_residue_lig_p  & ! Output: [real(r8) (:) ] P fluxes associated with phenology (litterfall and crop) to residue lignin pool (gP/m2/s)
         )

      if (use_cropman) then
         do fp = 1,num_soilp
            p = filter_soilp(fp)
            c = veg_pp%column(p)
            wt_col = wtcol(p)

            ! leaf litter carbon fluxes
            phenology_c_to_residue_met_c(c) = phenology_c_to_residue_met_c(c) &
                + leafc_to_litter(p) * lf_flab(ivt(p)) * wt_col
            phenology_c_to_residue_cel_c(c) = phenology_c_to_residue_cel_c(c) &
                + leafc_to_litter(p) * lf_fcel(ivt(p)) * wt_col
            phenology_c_to_residue_lig_c(c) = phenology_c_to_residue_lig_c(c) &
                + leafc_to_litter(p) * lf_flig(ivt(p)) * wt_col

            ! leaf litter nitrogen fluxes
            phenology_n_to_residue_met_n(c) = phenology_n_to_residue_met_n(c) &
                 + leafn_to_litter(p) * lf_flab(ivt(p)) * wt_col
            phenology_n_to_residue_cel_n(c) = phenology_n_to_residue_cel_n(c) &
                 + leafn_to_litter(p) * lf_fcel(ivt(p)) * wt_col
            phenology_n_to_residue_lig_n(c) = phenology_n_to_residue_lig_n(c) &
                 + leafn_to_litter(p) * lf_flig(ivt(p)) * wt_col

            ! leaf litter phosphorus fluxes
            phenology_p_to_residue_met_p(c) = phenology_p_to_residue_met_p(c) &
                 + leafp_to_litter(p) * lf_flab(ivt(p)) * wt_col
            phenology_p_to_residue_cel_p(c) = phenology_p_to_residue_cel_p(c) &
                 + leafp_to_litter(p) * lf_fcel(ivt(p)) * wt_col
            phenology_p_to_residue_lig_p(c) = phenology_p_to_residue_lig_p(c) &
                 + leafp_to_litter(p) * lf_flig(ivt(p)) * wt_col

            ! agroibis puts crop stem litter together with leaf litter
            ! so I've used the leaf lf_f* parameters instead of making
            ! new ones for now (slevis)
            ! The food is now directed to the product pools (BDrewniak)

            if (iscft(ivt(p))) then ! add livestemc to litter
               ! stem litter carbon fluxes
               phenology_c_to_residue_met_c(c) = phenology_c_to_residue_met_c(c) &
                    + livestemc_to_litter(p) * lf_flab(ivt(p)) * wt_col
               phenology_c_to_residue_cel_c(c) = phenology_c_to_residue_cel_c(c) &
                    + livestemc_to_litter(p) * lf_fcel(ivt(p)) * wt_col
               phenology_c_to_residue_lig_c(c) = phenology_c_to_residue_lig_c(c) &
                    + livestemc_to_litter(p) * lf_flig(ivt(p)) * wt_col

               ! stem litter nitrogen fluxes
               phenology_n_to_residue_met_n(c) = phenology_n_to_residue_met_n(c) &
                    + livestemn_to_litter(p) * lf_flab(ivt(p)) * wt_col
               phenology_n_to_residue_cel_n(c) = phenology_n_to_residue_cel_n(c) &
                    + livestemn_to_litter(p) * lf_fcel(ivt(p)) * wt_col
               phenology_n_to_residue_lig_n(c) = phenology_n_to_residue_lig_n(c) &
                    + livestemn_to_litter(p) * lf_flig(ivt(p)) * wt_col

               ! stem litter phosphorus fluxes
               phenology_p_to_residue_met_p(c) = phenology_p_to_residue_met_p(c) &
                    + livestemp_to_litter(p) * lf_flab(ivt(p)) * wt_col
               phenology_p_to_residue_cel_p(c) = phenology_p_to_residue_cel_p(c) &
                    + livestemp_to_litter(p) * lf_fcel(ivt(p)) * wt_col
               phenology_p_to_residue_lig_p(c) = phenology_p_to_residue_lig_p(c) &
                    + livestemp_to_litter(p) * lf_flig(ivt(p)) * wt_col

            end if

         end do
      end if

      if (use_cropman) then
         do j = 1, nlevdecomp
               do fp = 1,num_soilp
                  p = filter_soilp(fp)
                  c = veg_pp%column(p)
                  wt_col = wtcol(p)

                  ! fine root litter carbon fluxes
                  phenology_c_to_litr_met_c(c,j) = phenology_c_to_litr_met_c(c,j) &
                       + frootc_to_litter(p) * fr_flab(ivt(p)) * wt_col * froot_prof(p,j)
                  phenology_c_to_litr_cel_c(c,j) = phenology_c_to_litr_cel_c(c,j) &
                       + frootc_to_litter(p) * fr_fcel(ivt(p)) * wt_col * froot_prof(p,j)
                  phenology_c_to_litr_lig_c(c,j) = phenology_c_to_litr_lig_c(c,j) &
                       + frootc_to_litter(p) * fr_flig(ivt(p)) * wt_col * froot_prof(p,j)

                  ! fine root litter nitrogen fluxes
                  phenology_n_to_litr_met_n(c,j) = phenology_n_to_litr_met_n(c,j) &
                       + frootn_to_litter(p) * fr_flab(ivt(p)) * wt_col * froot_prof(p,j)
                  phenology_n_to_litr_cel_n(c,j) = phenology_n_to_litr_cel_n(c,j) &
                       + frootn_to_litter(p) * fr_fcel(ivt(p)) * wt_col * froot_prof(p,j)
                  phenology_n_to_litr_lig_n(c,j) = phenology_n_to_litr_lig_n(c,j) &
                       + frootn_to_litter(p) * fr_flig(ivt(p)) * wt_col * froot_prof(p,j)

                  ! fine root litter phosphorus fluxes
                  phenology_p_to_litr_met_p(c,j) = phenology_p_to_litr_met_p(c,j) &
                       + frootp_to_litter(p) * fr_flab(ivt(p)) * wt_col * froot_prof(p,j)
                  phenology_p_to_litr_cel_p(c,j) = phenology_p_to_litr_cel_p(c,j) &
                       + frootp_to_litter(p) * fr_fcel(ivt(p)) * wt_col * froot_prof(p,j)
                  phenology_p_to_litr_lig_p(c,j) = phenology_p_to_litr_lig_p(c,j) &
                       + frootp_to_litter(p) * fr_flig(ivt(p)) * wt_col * froot_prof(p,j)

                  ! Rhizome litter carbon fluxes. Assume similar to fine roots 
                  phenology_c_to_litr_met_c(c,j) = phenology_c_to_litr_met_c(c,j) &
                       + livecrootc_to_litter(p) * fr_flab(ivt(p)) * wtcol(p) * croot_prof(p,j)
                  phenology_c_to_litr_cel_c(c,j) = phenology_c_to_litr_cel_c(c,j) &
                       + livecrootc_to_litter(p) * fr_fcel(ivt(p)) * wtcol(p) * croot_prof(p,j)
                  phenology_c_to_litr_lig_c(c,j) = phenology_c_to_litr_lig_c(c,j) &
                       + livecrootc_to_litter(p) * fr_flig(ivt(p)) * wtcol(p) * croot_prof(p,j)


                  ! Rhizome litter nitrogen fluxes
                  phenology_n_to_litr_met_n(c,j) = phenology_n_to_litr_met_n(c,j) &
                       + livecrootn_to_litter(p) * fr_flab(ivt(p)) * wtcol(p) * croot_prof(p,j)
                  phenology_n_to_litr_cel_n(c,j) = phenology_n_to_litr_cel_n(c,j) &
                       + livecrootn_to_litter(p) * fr_fcel(ivt(p)) * wtcol(p) * croot_prof(p,j)
                  phenology_n_to_litr_lig_n(c,j) = phenology_n_to_litr_lig_n(c,j) &
                       + livecrootn_to_litter(p) * fr_flig(ivt(p)) * wtcol(p) * croot_prof(p,j)

                  ! Rhizome litter phosphorus fluxes
                  phenology_p_to_litr_met_p(c,j) = phenology_p_to_litr_met_p(c,j) &
                       + livecrootp_to_litter(p) * fr_flab(ivt(p)) * wtcol(p) * croot_prof(p,j)
                  phenology_p_to_litr_cel_p(c,j) = phenology_p_to_litr_cel_p(c,j) &
                       + livecrootp_to_litter(p) * fr_fcel(ivt(p)) * wtcol(p) * croot_prof(p,j)
                  phenology_p_to_litr_lig_p(c,j) = phenology_p_to_litr_lig_p(c,j) &
                       + livecrootp_to_litter(p) * fr_flig(ivt(p)) * wtcol(p) * croot_prof(p,j)

            end do
         end do
      else
         do j = 1, nlevdecomp
               do fp = 1,num_soilp
                  p = filter_soilp(fp)
                  c = veg_pp%column(p)
                  wt_col = wtcol(p)
                  ! leaf litter carbon fluxes
                  phenology_c_to_litr_met_c(c,j) = phenology_c_to_litr_met_c(c,j) &
                      + leafc_to_litter(p) * lf_flab(ivt(p)) * wt_col * leaf_prof(p,j)
                  phenology_c_to_litr_cel_c(c,j) = phenology_c_to_litr_cel_c(c,j) &
                      + leafc_to_litter(p) * lf_fcel(ivt(p)) * wt_col * leaf_prof(p,j)
                  phenology_c_to_litr_lig_c(c,j) = phenology_c_to_litr_lig_c(c,j) &
                      + leafc_to_litter(p) * lf_flig(ivt(p)) * wt_col * leaf_prof(p,j)

                        ! leaf litter nitrogen fluxes
                        phenology_n_to_litr_met_n(c,j) = phenology_n_to_litr_met_n(c,j) &
                             + leafn_to_litter(p) * lf_flab(ivt(p)) * wt_col * leaf_prof(p,j)
                        phenology_n_to_litr_cel_n(c,j) = phenology_n_to_litr_cel_n(c,j) &
                             + leafn_to_litter(p) * lf_fcel(ivt(p)) * wt_col * leaf_prof(p,j)
                        phenology_n_to_litr_lig_n(c,j) = phenology_n_to_litr_lig_n(c,j) &
                             + leafn_to_litter(p) * lf_flig(ivt(p)) * wt_col * leaf_prof(p,j)

                        ! leaf litter phosphorus fluxes
                        phenology_p_to_litr_met_p(c,j) = phenology_p_to_litr_met_p(c,j) &
                             + leafp_to_litter(p) * lf_flab(ivt(p)) * wt_col * leaf_prof(p,j)
                        phenology_p_to_litr_cel_p(c,j) = phenology_p_to_litr_cel_p(c,j) &
                             + leafp_to_litter(p) * lf_fcel(ivt(p)) * wt_col * leaf_prof(p,j)
                        phenology_p_to_litr_lig_p(c,j) = phenology_p_to_litr_lig_p(c,j) &
                             + leafp_to_litter(p) * lf_flig(ivt(p)) * wt_col * leaf_prof(p,j)

                        ! fine root litter carbon fluxes
                        phenology_c_to_litr_met_c(c,j) = phenology_c_to_litr_met_c(c,j) &
                             + frootc_to_litter(p) * fr_flab(ivt(p)) * wt_col * froot_prof(p,j)
                        phenology_c_to_litr_cel_c(c,j) = phenology_c_to_litr_cel_c(c,j) &
                             + frootc_to_litter(p) * fr_fcel(ivt(p)) * wt_col * froot_prof(p,j)
                        phenology_c_to_litr_lig_c(c,j) = phenology_c_to_litr_lig_c(c,j) &
                             + frootc_to_litter(p) * fr_flig(ivt(p)) * wt_col * froot_prof(p,j)

                        ! fine root litter nitrogen fluxes
                        phenology_n_to_litr_met_n(c,j) = phenology_n_to_litr_met_n(c,j) &
                             + frootn_to_litter(p) * fr_flab(ivt(p)) * wt_col * froot_prof(p,j)
                        phenology_n_to_litr_cel_n(c,j) = phenology_n_to_litr_cel_n(c,j) &
                             + frootn_to_litter(p) * fr_fcel(ivt(p)) * wt_col * froot_prof(p,j)
                        phenology_n_to_litr_lig_n(c,j) = phenology_n_to_litr_lig_n(c,j) &
                             + frootn_to_litter(p) * fr_flig(ivt(p)) * wt_col * froot_prof(p,j)


                        ! fine root litter phosphorus fluxes
                        phenology_p_to_litr_met_p(c,j) = phenology_p_to_litr_met_p(c,j) &
                             + frootp_to_litter(p) * fr_flab(ivt(p)) * wt_col * froot_prof(p,j)
                        phenology_p_to_litr_cel_p(c,j) = phenology_p_to_litr_cel_p(c,j) &
                             + frootp_to_litter(p) * fr_fcel(ivt(p)) * wt_col * froot_prof(p,j)
                        phenology_p_to_litr_lig_p(c,j) = phenology_p_to_litr_lig_p(c,j) &
                             + frootp_to_litter(p) * fr_flig(ivt(p)) * wt_col * froot_prof(p,j)

                        ! Rhizome litter carbon fluxes. Assume similar to fine roots 
                        phenology_c_to_litr_met_c(c,j) = phenology_c_to_litr_met_c(c,j) &
                             + livecrootc_to_litter(p) * fr_flab(ivt(p)) * wtcol(p) * croot_prof(p,j)
                        phenology_c_to_litr_cel_c(c,j) = phenology_c_to_litr_cel_c(c,j) &
                             + livecrootc_to_litter(p) * fr_fcel(ivt(p)) * wtcol(p) * croot_prof(p,j)
                        phenology_c_to_litr_lig_c(c,j) = phenology_c_to_litr_lig_c(c,j) &
                             + livecrootc_to_litter(p) * fr_flig(ivt(p)) * wtcol(p) * croot_prof(p,j)


                        ! Rhizome litter nitrogen fluxes
                        phenology_n_to_litr_met_n(c,j) = phenology_n_to_litr_met_n(c,j) &
                             + livecrootn_to_litter(p) * fr_flab(ivt(p)) * wtcol(p) * croot_prof(p,j)
                        phenology_n_to_litr_cel_n(c,j) = phenology_n_to_litr_cel_n(c,j) &
                             + livecrootn_to_litter(p) * fr_fcel(ivt(p)) * wtcol(p) * croot_prof(p,j)
                        phenology_n_to_litr_lig_n(c,j) = phenology_n_to_litr_lig_n(c,j) &
                             + livecrootn_to_litter(p) * fr_flig(ivt(p)) * wtcol(p) * croot_prof(p,j)

                        ! Rhizome litter phosphorus fluxes
                        phenology_p_to_litr_met_p(c,j) = phenology_p_to_litr_met_p(c,j) &
                             + livecrootp_to_litter(p) * fr_flab(ivt(p)) * wtcol(p) * croot_prof(p,j)
                        phenology_p_to_litr_cel_p(c,j) = phenology_p_to_litr_cel_p(c,j) &
                             + livecrootp_to_litter(p) * fr_fcel(ivt(p)) * wtcol(p) * croot_prof(p,j)
                        phenology_p_to_litr_lig_p(c,j) = phenology_p_to_litr_lig_p(c,j) &
                             + livecrootp_to_litter(p) * fr_flig(ivt(p)) * wtcol(p) * croot_prof(p,j)

                        ! agroibis puts crop stem litter together with leaf litter
                        ! so I've used the leaf lf_f* parameters instead of making
                        ! new ones for now (slevis)
                        ! The food is now directed to the product pools (BDrewniak)

                        if (iscft(ivt(p))) then ! add livestemc to litter
                           ! stem litter carbon fluxes
                           phenology_c_to_litr_met_c(c,j) = phenology_c_to_litr_met_c(c,j) &
                                + livestemc_to_litter(p) * lf_flab(ivt(p)) * wt_col * leaf_prof(p,j)
                           phenology_c_to_litr_cel_c(c,j) = phenology_c_to_litr_cel_c(c,j) &
                                + livestemc_to_litter(p) * lf_fcel(ivt(p)) * wt_col * leaf_prof(p,j)
                           phenology_c_to_litr_lig_c(c,j) = phenology_c_to_litr_lig_c(c,j) &
                                + livestemc_to_litter(p) * lf_flig(ivt(p)) * wt_col * leaf_prof(p,j)

                           ! stem litter nitrogen fluxes
                           phenology_n_to_litr_met_n(c,j) = phenology_n_to_litr_met_n(c,j) &
                                + livestemn_to_litter(p) * lf_flab(ivt(p)) * wt_col * leaf_prof(p,j)
                           phenology_n_to_litr_cel_n(c,j) = phenology_n_to_litr_cel_n(c,j) &
                                + livestemn_to_litter(p) * lf_fcel(ivt(p)) * wt_col * leaf_prof(p,j)
                           phenology_n_to_litr_lig_n(c,j) = phenology_n_to_litr_lig_n(c,j) &
                                + livestemn_to_litter(p) * lf_flig(ivt(p)) * wt_col * leaf_prof(p,j)

                           ! stem litter phosphorus fluxes
                           phenology_p_to_litr_met_p(c,j) = phenology_p_to_litr_met_p(c,j) &
                                + livestemp_to_litter(p) * lf_flab(ivt(p)) * wt_col * leaf_prof(p,j)
                           phenology_p_to_litr_cel_p(c,j) = phenology_p_to_litr_cel_p(c,j) &
                                + livestemp_to_litter(p) * lf_fcel(ivt(p)) * wt_col * leaf_prof(p,j)
                           phenology_p_to_litr_lig_p(c,j) = phenology_p_to_litr_lig_p(c,j) &
                                + livestemp_to_litter(p) * lf_flig(ivt(p)) * wt_col * leaf_prof(p,j)

                        end if

            end do
         end do
      end if

    end associate

  end subroutine CNLitterToColumn

 !-----------------------------------------------------------------------
 subroutine CNCropHarvestPftToColumn (num_soilc, filter_soilc, &
            cnstate_vars)
   !
   ! !DESCRIPTION:
   ! called at the end of CNCropHarvest to gather all pft-level harvest fluxes
   ! to the column level and assign them to a product pools
   !
   ! !USES:
      !$acc routine seq
   use elm_varpar, only : maxpatch_pft
   type(cnstate_type)       , intent(in)    :: cnstate_vars
   !
   ! !ARGUMENTS:
   integer, intent(in) :: num_soilc       ! number of soil columns in filter
   integer, intent(in) :: filter_soilc(:) ! soil column filter
   ! !LOCAL VARIABLES:
   integer :: fc,c,pi,p                   ! indices
   !-----------------------------------------------------------------------

   associate(&
   ivt                                 =>   veg_pp%itype                                    , & ! Input:  [integer (:)]  pft vegetation type
   wtcol                               =>   veg_pp%wtcol                                    , & ! Input:  [real(r8) (:)]  pft weight relative to column (0-1)
   phrv_leafc_to_prod1c                =>   veg_cf%hrv_leafc_to_prod1c    , & ! Input:  [real(r8) (:)] crop leafc harvested
   phrv_livestemc_to_prod1c            =>   veg_cf%hrv_livestemc_to_prod1c, & ! Input:  [real(r8) (:)] crop stemc harvested
   phrv_grainc_to_prod1c               =>   veg_cf%hrv_grainc_to_prod1c   , & ! Input:  [real(r8) (:)] crop grainc harvested
   phrv_cropc_to_prod1c                =>   veg_cf%hrv_cropc_to_prod1c    , & ! InOut:  [real(r8) (:)] crop carbon harvested
   phrv_leafn_to_prod1n                =>   veg_nf%hrv_leafn_to_prod1n    , & ! Input:  [real(r8) (:)] crop leafn harvested
   phrv_livestemn_to_prod1n            =>   veg_nf%hrv_livestemn_to_prod1n, & ! Input:  [real(r8) (:)] crop stemn harvested
   phrv_grainn_to_prod1n               =>   veg_nf%hrv_grainn_to_prod1n   , & ! Input:  [real(r8) (:)] crop grainn harvested
   phrv_cropn_to_prod1n                =>   veg_nf%hrv_cropn_to_prod1n    , & ! InOut:  [real(r8) (:)] crop grainn harvested
   phrv_leafp_to_prod1p                =>   veg_pf%hrv_leafp_to_prod1p  , & ! InOut:  [real(r8) (:)] crop grainp harvested
   phrv_livestemp_to_prod1p            =>   veg_pf%hrv_livestemp_to_prod1p, & ! InOut:  [real(r8) (:)] column level crop carbon harvested
   phrv_grainp_to_prod1p               =>   veg_pf%hrv_grainp_to_prod1p , & ! InOut:  [real(r8) (:)] column level crop nitrogen harvested
   phrv_cropp_to_prod1p                =>   veg_pf%hrv_cropp_to_prod1p  , & ! InOut:  [real(r8) (:)] column level crop phosphorus harvested
   chrv_cropc_to_prod1c                =>   col_cf%hrv_cropc_to_prod1c        , & ! InOut:  [real(r8) (:)] column level crop carbon harvested
   chrv_cropn_to_prod1n                =>   col_nf%hrv_cropn_to_prod1n      , & ! InOut:  [real(r8) (:)] column level crop nitrogen harvested
   chrv_cropp_to_prod1p                =>   col_pf%hrv_cropp_to_prod1p      & ! InOut:  [real(r8) (:)] column level crop phosphorus harvested
   )

   do pi = 1,maxpatch_pft
      do fc = 1,num_soilc
         c = filter_soilc(fc)

         if (pi <=  col_pp%npfts(c)) then
            p = col_pp%pfti(c) + pi - 1

            if (veg_pp%active(p)) then

                phrv_cropc_to_prod1c(p) = phrv_leafc_to_prod1c(p) + phrv_livestemc_to_prod1c(p) + &
                                         phrv_grainc_to_prod1c(p)

                chrv_cropc_to_prod1c(c) = chrv_cropc_to_prod1c(c) + phrv_cropc_to_prod1c(p) * wtcol(p)

                phrv_cropn_to_prod1n(p) = phrv_leafn_to_prod1n(p) + phrv_livestemn_to_prod1n(p) + &
                                         phrv_grainn_to_prod1n(p)

                chrv_cropn_to_prod1n(c) = chrv_cropn_to_prod1n(c) + phrv_cropn_to_prod1n(p) * wtcol(p)

                phrv_cropp_to_prod1p(p) = phrv_leafp_to_prod1p(p) + phrv_livestemp_to_prod1p(p) + &
                                         phrv_grainp_to_prod1p(p)

                chrv_cropp_to_prod1p(c) = chrv_cropp_to_prod1p(c) + phrv_cropp_to_prod1p(p) * wtcol(p)

            end if
         end if

      end do

   end do
  end associate
  end subroutine CNCropHarvestPftToColumn

end module PhenologyMod
