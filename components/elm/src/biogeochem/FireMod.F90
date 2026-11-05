module FireMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! module for fire dynamics
  ! created in Nov, 2012  and revised in Apr, 2013 by F. Li and S. Levis
  ! based on Li et al. (2012a,b; 2013)
  ! revised in Apr, 2014 according Li et al.(2014)
  ! Fire-related parameters were calibrated or tuned in Apr, 2013 based on the
  ! 20th Century transient simulations at f19_g16 with (newfire05_clm45sci15_clm4_0_58)
  ! a CLM4.5 version, Qian et al. (2006) atmospheric forcing, and
  ! climatological lightning data.
  !
  ! !USES:
  use shr_kind_mod           , only : r8 => shr_kind_r8, CL => shr_kind_CL
  use shr_const_mod          , only : SHR_CONST_PI,SHR_CONST_TKFRZ
  use shr_infnan_mod         , only : shr_infnan_isnan
  use shr_strdata_mod        , only : shr_strdata_type, shr_strdata_create, shr_strdata_print
  use shr_strdata_mod        , only : shr_strdata_advance
  use shr_log_mod            , only : errMsg => shr_log_errMsg
  use elm_varctl             , only : iulog
  use elm_varpar             , only : nlevdecomp, ndecomp_pools
  use elm_varcon             , only : dzsoi_decomp
  use pftvarcon              , only : fsr_pft, fd_pft, noveg
  use spmdMod                , only : masterproc, mpicom, comp_id
  use fileutils              , only : getavu, relavu
  use controlMod             , only : NLFilename
  use decompMod              , only : gsmap_lnd_gdc2glo
  use domainMod              , only : ldomain
  use abortutils             , only : endrun
  use decompMod              , only : bounds_type
  use subgridAveMod          , only : p2c
  use CNDecompCascadeConType , only : decomp_cascade_con
  use VegetationPropertiesType         , only : veg_vp
  use atm2lndType            , only : atm2lnd_type
  use CNStateType            , only : cnstate_type
  use EnergyFluxType         , only : energyflux_type
  use SoilHydrologyType      , only : soilhydrology_type
  use GridcellType           , only : grc_pp
  use TopounitDataType       , only : top_as, top_af ! atmospheric state and flux variables
  use ColumnType             , only : col_pp
  use ColumnDataType         , only : col_es, col_ws, col_cs, col_cf, col_ns, col_nf
  use ColumnDataType         , only : col_ps, col_pf
  use VegetationType         , only : veg_pp
  use VegetationDataType     , only : veg_cs, veg_cf, veg_ns, veg_nf
  use VegetationDataType     , only : veg_ps, veg_pf
  use mct_mod
  use elm_varctl             , only : nu_com
  use elm_varctl             , only : use_firenet2, firenet2_diag_only
  use timeInfoMod
  !
  implicit none
  save
  private
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: FireInit    ! Initialization of CNFire
  public :: FireInterp  ! Interpolate fire data
  public :: FireArea    ! Calculate fire area
  public :: FireFluxes  ! Calculate fire fluxes
  public :: FireNet2    ! FireNet2 AI burned area (daily potential x sub-daily fire-weather kernel)
  public :: FireNet2Restart ! FireNet2 daily accumulators on the restart file
  !
  ! !PRIVATE MEMBER FUNCTIONS:
  private :: hdm_init    ! position datasets for dynamic human population density
  private :: hdm_interp  ! interpolates between two years of human pop. density file data
  private :: lnfm_init   ! position datasets for Lightning
  private :: lnfm_interp ! interpolates between two years of Lightning file data
  private :: firenet2_init     ! read FireNet2 parameters and allocate its state
  private :: firenet2_potential ! FireNet2 MLP: daily fire potential P_d
  private :: firenet2_tf_potential ! FireNet2-TF transformer: daily fire potential P_d
  private :: fn2t_layernorm     ! LayerNorm of one token

  ! !PRIVATE MEMBER DATA:
  real(r8), pointer     :: forc_lnfm(:)        ! Lightning frequency
  real(r8), public, pointer :: forc_hdm(:)     ! Human population density
  !$acc declare create(forc_lnfm)
  !$acc declare create(forc_hdm )
  real(r8), parameter   :: secsphr = 3600._r8  ! Seconds in an hour
  real(r8), parameter   :: borealat = 40._r8   ! Latitude for boreal peat fires
  !$acc declare copyin(secsphr )
  !$acc declare copyin(borealat)

 type(shr_strdata_type) :: sdat_hdm    ! Human population density input data stream
 type(shr_strdata_type) :: sdat_lnfm   ! Lightning input data stream

  ! FireNet2: farea_burned(t) = P_d * g(x_t) / secspday, so that the daily burned fraction is
  ! BF_d = P_d * mean_{t in day d}(g). P_d is computed once a day (first step of the day) by an MLP
  ! from the previous day's weather statistics, the current land state, human/lightning/land cover
  ! inputs and the GFED basis region. g is evaluated every step from the current forcing.
  integer , parameter   :: fn2_nfeat_elm = 29      ! features from the ELM state (see FireNet2)
  integer , parameter   :: fn2_nfeat_lc  = 35      ! + 6 LUH2-GCB land-cover features (FN2_* drivers)
  integer               :: fn2_nfeat = fn2_nfeat_elm ! number of input features, set by the weights
  integer , parameter   :: fn2_nstat = 10          ! accumulated daily weather statistics
  integer               :: fn2_nhid, fn2_nlay, fn2_nemb, fn2_nreg
  real(r8), allocatable :: fn2_xmean(:), fn2_xstd(:)   ! feature normalization (nfeat)
  real(r8), allocatable :: fn2_emb(:,:)                ! region embedding (nemb, nreg)
  real(r8), allocatable :: fn2_win(:,:), fn2_bin(:)    ! input layer (nhid, nfeat+nemb), (nhid)
  real(r8), allocatable :: fn2_whid(:,:,:)             ! hidden layers (nhid, nhid, nlay-1)
  real(r8), allocatable :: fn2_bhid(:,:)               ! hidden biases (nhid, nlay-1)
  real(r8), allocatable :: fn2_wout(:,:,:)             ! region heads (2, nhid, nreg)
  real(r8), allocatable :: fn2_bout(:,:)               ! region head biases (2, nreg)
  integer , allocatable :: fn2_region(:)               ! GFED basis region per gridcell (0 = unknown)
  real(r8), pointer     :: fn2_acc(:,:)                ! weather statistics of the current day (col, nstat)
  real(r8), pointer     :: fn2_pday(:)                 ! daily fire potential P_d (fraction/day)
  real(r8), pointer     :: fn2_g(:)                    ! sub-daily fire-weather kernel g (0-1)
  real(r8), pointer     :: fn2_feat(:,:)               ! input features of the current day (col, nfeat)
  real(r8), pointer     :: fn2_wtg(:)                  ! column weight on gridcell (for training targets)
  ! FireNet2 architecture, chosen by the weights on file: MLP on today's features (fn2_* variables)
  ! or transformer FireNet2-TF on the last fn2t_L days of features (fn2t_* variables). The TF shares
  ! fn2_xmean, fn2_xstd, fn2_emb (d, nreg), fn2_wout (2, d, nreg), fn2_bout and fn2_nreg with the MLP.
  integer , parameter   :: fn2_arch_mlp = 1, fn2_arch_tf = 2
  integer               :: fn2_arch = 0
  integer               :: fn2t_L, fn2t_d, fn2t_nhead, fn2t_nl, fn2t_dff
  real(r8)              :: fn2t_clip                    ! clip of normalized features
  real(r8), allocatable :: fn2t_we(:,:), fn2t_be(:)     ! token embedding (d, nfeat), (d)
  real(r8), allocatable :: fn2t_pos(:,:)                ! lag position embedding (d, L), L = today
  real(r8), allocatable :: fn2t_ln1g(:,:), fn2t_ln1b(:,:), fn2t_ln2g(:,:), fn2t_ln2b(:,:)  ! (d, nl)
  real(r8), allocatable :: fn2t_wqkv(:,:,:), fn2t_bqkv(:,:)  ! attention q,k,v (3d, d, nl), (3d, nl)
  real(r8), allocatable :: fn2t_wo(:,:,:), fn2t_bo(:,:)      ! attention output (d, d, nl), (d, nl)
  real(r8), allocatable :: fn2t_w1(:,:,:), fn2t_b1(:,:)      ! FFN in (dff, d, nl), (dff, nl)
  real(r8), allocatable :: fn2t_w2(:,:,:), fn2t_b2(:,:)      ! FFN out (d, dff, nl), (d, nl)
  real(r8), allocatable :: fn2t_lnfg(:), fn2t_lnfb(:)        ! final LayerNorm (d)
  real(r8), pointer     :: fn2t_xbuf(:,:)               ! raw feature window (col, nfeat*L), oldest day
                                                        ! first; spval = empty (cold start)
  ! Knowledge-guided human factor H of FireNet2-TF (train_fn2tf.py human = "kg"/"both"), added to the
  ! log-magnitude output: y2 = y2 - sum_k beta(k,r) xn(hidx(k)) + sum_j gamma(j,r) xn(lcidx(j)) (today's
  ! normalized features; beta >= 0, so BA is non-increasing in population, GDP and crop fraction).
  integer               :: fn2t_nh = 0, fn2t_nlc = 0    ! number of human / land-cover terms (0 = no H)
  integer , allocatable :: fn2t_hidx(:), fn2t_lcidx(:)  ! their feature indices (1-based)
  real(r8), allocatable :: fn2t_hbeta(:,:)              ! (nh, nreg) human slopes
  real(r8), allocatable :: fn2t_hgamma(:,:)             ! (nlc, nreg) land-cover slopes
  ! Annual human/land-cover drivers on fsurdat (FN2_* variables on dimension fn2_year, from LUH2-GCB2025,
  ! PIK population, Kummu-2025 GDP and GLWD v2 peat, script/make_firenet2_params.py --drivers). They
  ! replace the ELM population, GDP, crop and peat features and add the land-cover features when the
  ! weights have fn2_nfeat_lc features, as in training (build_proxy_features.py --luh). Model years
  ! outside the record (e.g. spin-up years 1-200) use the nearest record year.
  logical               :: fn2_use_drv = .false.
  integer               :: fn2_drv_y0, fn2_drv_ny       ! first year and number of years on file
  real(r8), allocatable :: fn2_drv_pop(:,:)             ! (gridcell, year) population density (/km2 land)
  real(r8), allocatable :: fn2_drv_gdp(:,:)             ! GDP per capita (k constant-2021 $)
  real(r8), allocatable :: fn2_drv_crop(:,:), fn2_drv_forest(:,:), fn2_drv_grass(:,:)  ! fraction of land
  real(r8), allocatable :: fn2_drv_defor(:,:)           ! gross deforestation (fraction of land/yr)
  real(r8), allocatable :: fn2_drv_peatf(:)             ! peatland fraction
  !$acc declare create(fn2_nhid, fn2_nlay, fn2_nemb, fn2_nreg, fn2_nfeat)
  !$acc declare create(fn2_xmean, fn2_xstd, fn2_emb, fn2_win, fn2_bin, fn2_whid, fn2_bhid)
  !$acc declare create(fn2_wout, fn2_bout, fn2_region, fn2_acc, fn2_pday, fn2_g, fn2_feat, fn2_wtg)
  !$acc declare create(fn2_arch, fn2t_L, fn2t_d, fn2t_nhead, fn2t_nl, fn2t_dff, fn2t_clip)
  !$acc declare create(fn2t_we, fn2t_be, fn2t_pos, fn2t_ln1g, fn2t_ln1b, fn2t_ln2g, fn2t_ln2b)
  !$acc declare create(fn2t_wqkv, fn2t_bqkv, fn2t_wo, fn2t_bo, fn2t_w1, fn2t_b1, fn2t_w2, fn2t_b2)
  !$acc declare create(fn2t_lnfg, fn2t_lnfb, fn2t_xbuf)
  !$acc declare create(fn2t_nh, fn2t_nlc, fn2t_hidx, fn2t_lcidx, fn2t_hbeta, fn2t_hgamma)
  !$acc declare create(fn2_use_drv, fn2_drv_y0, fn2_drv_ny, fn2_drv_pop, fn2_drv_gdp, fn2_drv_crop)
  !$acc declare create(fn2_drv_forest, fn2_drv_grass, fn2_drv_defor, fn2_drv_peatf)
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  subroutine FireInit( bounds )
    !
    ! !DESCRIPTION:
    ! Initialize CN Fire module
    !
    ! !ARGUMENTS:
    type(bounds_type), intent(in) :: bounds
    !-----------------------------------------------------------------------
#ifndef CPL_BYPASS
    call hdm_init(bounds)
    call hdm_interp(bounds)
    call lnfm_init(bounds)
    call lnfm_interp(bounds)
#endif
    if (use_firenet2) call firenet2_init(bounds)
  end subroutine FireInit

  !-----------------------------------------------------------------------
  subroutine FireInterp(bounds)
    !
    ! !DESCRIPTION:
    ! Interpolate CN Fire datasets
    !
    ! !ARGUMENTS:
    type(bounds_type), intent(in) :: bounds
    !-----------------------------------------------------------------------
#ifndef CPL_BYPASS
    call hdm_interp(bounds)
    call lnfm_interp(bounds)
#endif
  end subroutine FireInterp

  !-----------------------------------------------------------------------
  subroutine FireArea (bounds, &
       num_soilc, filter_soilc, num_soilp, filter_soilp, &
       atm2lnd_vars,  energyflux_vars, soilhydrology_vars, &
       cnstate_vars )
    !
    ! !DESCRIPTION:
    ! Computes column-level burned area
    !
      !$acc routine seq
    ! !USES:
    use elm_varpar           , only: max_patch_per_col
    use elm_varcon           , only: secspday, spval
    use elm_varctl           , only: use_nofire, spinup_state, spinup_mortality_factor
    use dynSubgridControlMod , only: run_has_transient_landcover
    use pftvarcon            , only: noveg, woody, graminoid, iscft, crop
    use pftvarcon            , only: climatezone, needleleaf, evergreen
    !
    ! !ARGUMENTS:
    type(bounds_type)        , intent(in)    :: bounds
    integer                  , intent(in)    :: num_soilc       ! number of soil columns in filter
    integer                  , intent(in)    :: filter_soilc(:) ! filter for soil columns
    integer                  , intent(in)    :: num_soilp       ! number of soil patches in filter
    integer                  , intent(in)    :: filter_soilp(:) ! filter for soil patches
    type(atm2lnd_type)       , intent(in)    :: atm2lnd_vars
    type(energyflux_type)    , intent(in)    :: energyflux_vars
    type(soilhydrology_type) , intent(in)    :: soilhydrology_vars
    type(cnstate_type)       , intent(inout) :: cnstate_vars

    !!
    real(r8)  :: dt       ! time step variable (s)
    real(r8)  :: dayspyr  ! days per year
    integer  :: kyr, kmo, kda, mcsec, nstep

    !
    ! !LOCAL VARIABLES:
    real(r8), parameter  :: lfuel=75._r8    ! lower threshold of fuel mass (gC/m2) for ignition, Li et al.(2014)
    real(r8), parameter  :: ufuel=1050._r8  ! upper threshold of fuel mass(gC/m2) for ignition
    real(r8), parameter  :: g0=0.05_r8      ! g(W) when W=0 m/s
    !
    ! a1 parameter for cropland fire in (Li et. al., 2014), but changed from
    ! /timestep to /hr
    real(r8), parameter :: cropfire_a1 = 0.3_r8
    !
    ! c parameter for peatland fire in Li et. al. (2013)
    ! boreal peat fires (was different in paper),changed from /timestep to /hr
    real(r8), parameter :: boreal_peatfire_c = 4.2e-5_r8
    !
    ! non-boreal peat fires (was different in paper)
    real(r8), parameter :: non_boreal_peatfire_c = 0.001_r8
    !
    integer  :: g,t,l,c,p,pi,j,fc,fp  ! index variables
    real(r8) :: m        ! top-layer soil moisture (proportion)
    real(r8) :: cli      ! effect of climate on deforestation fires (0-1)
    real(r8), parameter ::cli_scale = 0.035_r8   !global constant for deforestation fires (/d)
    real(r8) :: cri      ! thresholds used for cli, (mm/d), see Eq.(7) in Li et al.(2013)
    real(r8) :: fb       ! availability of fuel for regs A and C
    real(r8) :: fhd      ! impact of hd on agricultural fire
    real(r8) :: fgdp     ! impact of gdp on agricultural fire
    real(r8) :: fire_m   ! combustability of fuel for fire occurrence
    real(r8) :: spread_m ! combustability of fuel for fire spread
    real(r8) :: Lb_lf    ! length-to-breadth ratio added by Lifang
    integer  :: i_cwd    ! cwd pool
    real(r8) :: lh       ! anthro. ignitions (count/km2/hr)
    real(r8) :: fs       ! hd-dependent fires suppression (0-1)
    real(r8) :: ig       ! total ignitions (count/km2/hr)
    real(r8) :: hdmlf    ! human density
    real(r8) :: btran_col(bounds%begc:bounds%endc)
    logical  :: transient_landcover  ! whether this run has any prescribed transient landcover
    !-----------------------------------------------------------------------

    associate(                                                                &
         is_cwd             =>    decomp_cascade_con%is_cwd                 , & ! Input:  [logical  (:)     ]  TRUE => pool is a cwd pool

         forc_rh            =>    top_as%rhbot                              , & ! Input:  [real(r8) (:)     ]  relative humidity
         forc_wind          =>    top_as%windbot                            , & ! Input:  [real(r8) (:)     ]  atmospheric wind speed (m/s)
         forc_t             =>    top_as%tbot                               , & ! Input:  [real(r8) (:)     ]  atmospheric temperature (Kelvin)
         forc_rain          =>    top_af%rain                               , & ! Input:  [real(r8) (:)     ]  rain rate (kg H2O/m**2/s, or mm liquid H2O/s)
         forc_snow          =>    top_af%snow                               , & ! Input:  [real(r8) (:)     ]  snow rate (kg H2O/m**2/s, or mm liquid H2O/s)
#ifdef CPL_BYPASS
         forc_hdm           =>    atm2lnd_vars%forc_hdm                     , & ! Input:  [real(r8) (:)     ]  population density
         forc_lnfm          =>    atm2lnd_vars%forc_lnfm                    , & ! Input:  [real(r8) (:)     ]  ligntning data
#endif
         prec60             =>    top_af%prec60d                            , & ! Input:  [real(r8) (:)     ]  60-day running mean of tot. precipitation, mm liquid H2O/s
         prec10             =>    top_af%prec10d                            , & ! Input:  [real(r8) (:)     ]  10-day running mean of tot. precipitation, mm liquid H2O/s

         tsoi17             =>    col_es%t_soi17cm            , & ! Input:  [real(r8) (:)     ]  soil T for top 0.17 m

         btran2             =>    energyflux_vars%btran2_patch              , & ! Input:  [real(r8) (:)     ]  root zone soil wetness

         fsat               =>    soilhydrology_vars%fsat_col               , & ! Input:  [real(r8) (:)     ]  fractional area with water table at surface

         wf                 =>    col_ws%wf                    , & ! Input:  [real(r8) (:)     ]  soil water as frac. of whc for top 0.05 m
         wf2                =>    col_ws%wf2                   , & ! Input:  [real(r8) (:)     ]  soil water as frac. of whc for top 0.17 m

         lfpftd             =>    cnstate_vars%lfpftd_patch                 , & ! Input:  [real(r8) (:)     ]  decrease of pft weight (0-1) on the col. for dt
         cropf_col          =>    cnstate_vars%cropf_col                    , & ! Input:  [real(r8) (:)     ]  cropland fraction in veg column
         gdp_lf             =>    cnstate_vars%gdp_lf_col                   , & ! Input:  [real(r8) (:)     ]  gdp data
         peatf_lf           =>    cnstate_vars%peatf_lf_col                 , & ! Input:  [real(r8) (:)     ]  peatland fraction data
         abm_lf             =>    cnstate_vars%abm_lf_col                   , & ! Input:  [integer  (:)     ]  prescribed crop fire time
         baf_crop           =>    cnstate_vars%baf_crop_col                 , & ! Output: [real(r8) (:)     ]  burned area fraction for cropland (/sec)
         baf_peatf          =>    cnstate_vars%baf_peatf_col                , & ! Output: [real(r8) (:)     ]  burned area fraction for peatland (/sec)
         burndate           =>    cnstate_vars%burndate_patch               , & ! Output: [integer  (:)     ]  burn date for crop
         fbac               =>    cnstate_vars%fbac_col                     , & ! Output: [real(r8) (:)     ]  total burned area out of conversion (/sec)
         fbac1              =>    cnstate_vars%fbac1_col                    , & ! Output: [real(r8) (:)     ]  burned area out of conversion region due to land use fire
         farea_burned       =>    cnstate_vars%farea_burned_col             , & ! Output: [real(r8) (:)     ]  total fractional area burned (/sec)
         nfire              =>    cnstate_vars%nfire_col                    , & ! Output: [real(r8) (:)     ]  fire counts (count/km2/sec), valid only in Reg. C
         fsr_col            =>    cnstate_vars%fsr_col                      , & ! Output: [real(r8) (:)     ]  fire spread rate at column level
         fd_col             =>    cnstate_vars%fd_col                       , & ! Output: [real(r8) (:)     ]  fire duration rate at column level
         lgdp_col           =>    cnstate_vars%lgdp_col                     , & ! Output: [real(r8) (:)     ]  gdp limitation factor for nfire
         lgdp1_col          =>    cnstate_vars%lgdp1_col                    , & ! Output: [real(r8) (:)     ]  gdp limitation factor for baf per fire
         lpop_col           =>    cnstate_vars%lpop_col                     , & ! Output: [real(r8) (:)     ]  pop limitation factor for baf per fire
         lfwt               =>    cnstate_vars%lfwt_col                     , & ! Output: [real(r8) (:)     ]  fractional coverage of non-crop and non-bare-soil Patches
         trotr1_col         =>    cnstate_vars%trotr1_col                   , & ! Output: [real(r8) (:)     ]  pft weight of BET on the gridcell (0-1)
         trotr2_col         =>    cnstate_vars%trotr2_col                   , & ! Output: [real(r8) (:)     ]  pft weight of BDT on the gridcell (0-1)
         dtrotr_col         =>    cnstate_vars%dtrotr_col                   , & ! Output: [real(r8) (:)     ]  decreased frac. coverage of BET+BDT on grid for dt
         lfc                =>    cnstate_vars%lfc_col                      , & ! Output: [real(r8) (:)     ]  conversion area frac. of BET+BDT that haven't burned before
         wtlf               =>    cnstate_vars%wtlf_col                     , & ! Output: [real(r8) (:)     ]  fractional coverage of non-crop Patches

         deadcrootc         =>    veg_cs%deadcrootc         , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead coarse root C
         deadcrootc_storage =>    veg_cs%deadcrootc_storage , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead coarse root C storage
         deadcrootc_xfer    =>    veg_cs%deadcrootc_xfer    , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead coarse root C transfer
         frootc             =>    veg_cs%frootc             , & ! Input:  [real(r8) (:)     ]  (gC/m2) fine root C
         frootc_storage     =>    veg_cs%frootc_storage     , & ! Input:  [real(r8) (:)     ]  (gC/m2) fine root C storage
         frootc_xfer        =>    veg_cs%frootc_xfer        , & ! Input:  [real(r8) (:)     ]  (gC/m2) fine root C transfer
         livecrootc         =>    veg_cs%livecrootc         , & ! Input:  [real(r8) (:)     ]  (gC/m2) live coarse root C
         livecrootc_storage =>    veg_cs%livecrootc_storage , & ! Input:  [real(r8) (:)     ]  (gC/m2) live coarse root C storage
         livecrootc_xfer    =>    veg_cs%livecrootc_xfer    , & ! Input:  [real(r8) (:)     ]  (gC/m2) live coarse root C transfer
         totvegc            =>    veg_cs%totvegc            , & ! Input:  [real(r8) (:)     ]  (gC/m2) total vegetation carbon, excluding cpool
         leafc              =>    veg_cs%leafc              , & ! Input:  [real(r8) (:)     ]  (gC/m2) leaf C
         leafc_storage      =>    veg_cs%leafc_storage      , & ! Input:  [real(r8) (:)     ]  (gC/m2) leaf C storage
         leafc_xfer         =>    veg_cs%leafc_xfer         , & ! Input:  [real(r8) (:)     ]  (gC/m2) leaf C transfer
         deadstemc          =>    veg_cs%deadstemc          , & ! Input:[real(r8) (:)       ]  (gC/m2) dead stem C
         totlitc            =>    col_cs%totlitc              , & ! Input:  [real(r8) (:)     ]  (gC/m2) total lit C (column-level mean)
         decomp_cpools_vr   =>    col_cs%decomp_cpools_vr     , & ! Input:  [real(r8) (:,:,:) ]  (gC/m3)  VR decomp. (litter, cwd, soil)
         rootc_col          =>    col_cs%rootc                , & ! Output: [real(r8) (:)     ]  root carbon
         totvegc_col        =>    col_cs%totvegc              , & ! Output: [real(r8) (:)     ]  totvegc at column level
         leafc_col          =>    col_cs%leafc                , & ! Output: [real(r8) (:)     ]  leaf carbon at column level
         deadstemc_col      =>    col_cs%deadstemc            , & ! Output: [real(r8) (:)     ] dead stem carbon at column level
         fuelc              =>    col_cs%fuelc                , & ! Output: [real(r8) (:)     ]  fuel avalability factor for Reg.C
         fuelc_crop         =>    col_cs%fuelc_crop             & ! Output: [real(r8) (:)     ]  fuel avalability factor for Reg.A
         )

      transient_landcover = run_has_transient_landcover()

      !pft to column average
      call p2c(bounds, num_soilc, filter_soilc, &
           totvegc(bounds%begp:bounds%endp), &
           totvegc_col(bounds%begc:bounds%endc))

      call p2c(bounds, num_soilc, filter_soilc, &
           leafc(bounds%begp:bounds%endp), &
           leafc_col(bounds%begc:bounds%endc))

      call p2c(bounds, num_soilc, filter_soilc, &
           deadstemc(bounds%begp:bounds%endp), &
           deadstemc_col(bounds%begc:bounds%endc))

      dt = dtime_mod        ! time step variable (s)
      dayspyr = dayspyr_mod ! days per year
      kyr = year_curr   ; kmo   = mon_curr;
      kda = day_curr    ; mcsec = secs_curr;
      nstep = nstep_mod

     !
     ! On first time-step, just set area burned to zero and exit
     !
     if ( nstep == 0 )then
        do fc = 1,num_soilc
           c = filter_soilc(fc)
           farea_burned(c) = 0._r8
           baf_crop(c)     = 0._r8
           baf_peatf(c)    = 0._r8
           fbac(c)         = 0._r8
           fbac1(c)        = 0._r8
           cropf_col(c)    = 0._r8
        end do
        return
     end if
     !
     ! Calculate fraction of crop (cropf_col) and non-crop and non-bare-soil
     ! vegetation (lfwt) in vegetated column
     !
     do fc = 1,num_soilc
        c = filter_soilc(fc)
        cropf_col(c) = 0._r8
        lfwt(c)      = 0._r8
     end do
     do pi = 1,max_patch_per_col
        do fc = 1,num_soilc
           c = filter_soilc(fc)
           if (pi <=  col_pp%npfts(c)) then
              p = col_pp%pfti(c) + pi - 1
              ! For crop veg types
              if( crop(veg_pp%itype(p)) == 1 .or. iscft(veg_pp%itype(p)))then
                 cropf_col(c) = cropf_col(c) + veg_pp%wtcol(p)
              end if
              ! For natural vegetation (non-crop and non-bare-soil)
              if( veg_pp%itype(p) /= noveg .and. &
                  (crop(veg_pp%itype(p)) == 0 .and. .not. iscft(veg_pp%itype(p))) )then
                 lfwt(c) = lfwt(c) + veg_pp%wtcol(p)
              end if
           end if
        end do
     end do
     !
     ! Calculate crop fuel
     !
     do fc = 1,num_soilc
        c = filter_soilc(fc)
        fuelc_crop(c)=0._r8
     end do
     do pi = 1,max_patch_per_col
        do fc = 1,num_soilc
           c = filter_soilc(fc)
           if (pi <=  col_pp%npfts(c)) then
              p = col_pp%pfti(c) + pi - 1
              ! For crop PFTs, fuel load includes leaf and litter; only
              ! column-level litter carbon
              ! is available, so we use leaf carbon to estimate the
              ! litter carbon for crop PFTs
              if( (crop(veg_pp%itype(p)) == 1 .or. iscft(veg_pp%itype(p))) .and. &
                  veg_pp%wtcol(p) > 0._r8 .and. leafc_col(c) > 0._r8 )then
                 fuelc_crop(c)=fuelc_crop(c) + (leafc(p) + leafc_storage(p) + &
                      leafc_xfer(p))*veg_pp%wtcol(p)/cropf_col(c)     + &
                      totlitc(c)*leafc(p)/leafc_col(c)*veg_pp%wtcol(p)/cropf_col(c)
              end if
           end if
        end do
     end do
     !
     ! Calculate noncrop column variables
     ! 5/22/2018, PET: switched the use of column-weight-on-gridcell, to column-weight-on-topounit
     ! in the calculation of summed weight for tropical trees
     !
     do fc = 1,num_soilc
        c = filter_soilc(fc)
        fsr_col(c)   = 0._r8
        fd_col(c)    = 0._r8
        rootc_col(c) = 0._r8
        lgdp_col(c)  = 0._r8
        lgdp1_col(c) = 0._r8
        lpop_col(c)  = 0._r8
        btran_col(c) = 0._r8
        wtlf(c)      = 0._r8
        trotr1_col(c)= 0._r8
        trotr2_col(c)= 0._r8
        if (transient_landcover) then    !true when landuse data is used
           dtrotr_col(c)=0._r8
        end if
     end do
     do pi = 1,max_patch_per_col
        do fc = 1,num_soilc
           c = filter_soilc(fc)
           g = col_pp%gridcell(c)
           if (pi <=  col_pp%npfts(c)) then
              p = col_pp%pfti(c) + pi - 1

              ! For non-crop -- natural vegetation and bare-soil
              if( (crop(veg_pp%itype(p)) == 0 .and. .not. iscft(veg_pp%itype(p))) .and. &
                  cropf_col(c)  <  1.0_r8 ) then

                 !Exit if btrans2(p) is NaN or Inf
                 if (shr_infnan_isnan(btran2(p))) call endrun(msg='ERROR: Invalid value detected in btran2(p), NaN or Inf: '//errMsg(__FILE__, __LINE__))

                 if(btran2(p) .ne. spval) then
                    if (btran2(p)  <=  1._r8 ) then
                       btran_col(c) = btran_col(c)+btran2(p)*veg_pp%wtcol(p)
                       wtlf(c)      = wtlf(c)+veg_pp%wtcol(p)
                    end if
                 end if
                 ! broadleaf evergreen tropical tree
                 if( (needleleaf(veg_pp%itype(p)) == 0 .and. &
                      evergreen(veg_pp%itype(p)) == 1 .and. &
                      climatezone(veg_pp%itype(p)) == 1 .and. &
                      woody(veg_pp%itype(p)) == 1.0_r8) .and. &
                     veg_pp%wtcol(p)  >  0._r8 )then
                    trotr1_col(c)=trotr1_col(c)+veg_pp%wtcol(p)*col_pp%wttopounit(c)
                 end if
                 ! broadleaf deciduous tropical tree
                 if( (needleleaf(veg_pp%itype(p)) == 0 .and. &
                      evergreen(veg_pp%itype(p)) == 0 .and. &
                      climatezone(veg_pp%itype(p)) == 1 .and. &
                      woody(veg_pp%itype(p)) == 1.0_r8) .and. &
                     veg_pp%wtcol(p)  >  0._r8 ) then
                    trotr2_col(c)=trotr2_col(c)+veg_pp%wtcol(p)*col_pp%wttopounit(c)
                 end if
                 if (transient_landcover) then    !true when landuse data is used
                    ! broadleaf tropical tree
                    if(needleleaf(veg_pp%itype(p)) == 0 .and. &
                       climatezone(veg_pp%itype(p)) == 1 .and. &
                       woody(veg_pp%itype(p)) == 1.0_r8)then
                       if(lfpftd(p) > 0._r8)then
                          dtrotr_col(c)=dtrotr_col(c)+lfpftd(p)*col_pp%wttopounit(c)
                       end if
                    end if
                 end if
                 rootc_col(c) = rootc_col(c) + (frootc(p) + frootc_storage(p) + &
                      frootc_xfer(p) + deadcrootc(p) +                &
                      deadcrootc_storage(p) + deadcrootc_xfer(p) +    &
                      livecrootc(p)+livecrootc_storage(p) +           &
                      livecrootc_xfer(p))*veg_pp%wtcol(p)

                 fsr_col(c) = fsr_col(c) + fsr_pft(veg_pp%itype(p))*veg_pp%wtcol(p)/(1.0_r8-cropf_col(c))

                 if( lfwt(c)  /=  0.0_r8 )then
                    hdmlf=forc_hdm(g)

                    ! all these constants are in Li et al. BG (2012a,b;2013)

                    if( hdmlf  >  0.1_r8 )then
                       ! For NOT bare-soil
                       if( veg_pp%itype(p)  /=  noveg )then
                          ! For shrub and grass (crop already excluded above)
                          if( woody(veg_pp%itype(p)) == 2.0_r8 .or. &
                              graminoid(veg_pp%itype(p)) == 1 )then      !for shurb and grass
                             lgdp_col(c)  = lgdp_col(c) + (0.1_r8 + 0.9_r8*    &
                                  exp(-1._r8*SHR_CONST_PI* &
                                  (gdp_lf(c)/8._r8)**0.5_r8))*veg_pp%wtcol(p) &
                                  /(1.0_r8 - cropf_col(c))
                             lgdp1_col(c) = lgdp1_col(c) + (0.2_r8 + 0.8_r8*   &
                                  exp(-1._r8*SHR_CONST_PI* &
                                  (gdp_lf(c)/7._r8)))*veg_pp%wtcol(p)/lfwt(c)
                             lpop_col(c)  = lpop_col(c) + (0.2_r8 + 0.8_r8*    &
                                  exp(-1._r8*SHR_CONST_PI* &
                                  (hdmlf/450._r8)**0.5_r8))*veg_pp%wtcol(p)/lfwt(c)
                          else if (woody(veg_pp%itype(p)) == 1.0_r8) then  ! for trees
                             if( gdp_lf(c)  >  20._r8 )then
                                lgdp_col(c)  =lgdp_col(c)+0.39_r8*veg_pp%wtcol(p)/(1.0_r8 - cropf_col(c))
                             else
                                lgdp_col(c) = lgdp_col(c)+veg_pp%wtcol(p)/(1.0_r8 - cropf_col(c))
                             end if
                             if( gdp_lf(c)  >  20._r8 )then
                                lgdp1_col(c) = lgdp1_col(c)+0.62_r8*veg_pp%wtcol(p)/lfwt(c)
                             else
                                if( gdp_lf(c)  >  8._r8 ) then
                                   lgdp1_col(c)=lgdp1_col(c)+0.83_r8*veg_pp%wtcol(p)/lfwt(c)
                                else
                                   lgdp1_col(c)=lgdp1_col(c)+veg_pp%wtcol(p)/lfwt(c)
                                end if
                             end if
                             lpop_col(c) = lpop_col(c) + (0.4_r8 + 0.6_r8*    &
                                  exp(-1._r8*SHR_CONST_PI* &
                                  (hdmlf/125._r8)))*veg_pp%wtcol(p)/lfwt(c)
                          end if
                       end if
                    else
                       lgdp_col(c)  = lgdp_col(c)+veg_pp%wtcol(p)/(1.0_r8 - cropf_col(c))
                       lgdp1_col(c) = lgdp1_col(c)+veg_pp%wtcol(p)/lfwt(c)
                       lpop_col(c)  = lpop_col(c)+veg_pp%wtcol(p)/lfwt(c)
                    end if
                 end if

                 fd_col(c) = fd_col(c) + fd_pft(veg_pp%itype(p)) * veg_pp%wtcol(p) * secsphr / (1.0_r8-cropf_col(c))
              end if
           end if
        end do
     end do

     ! estimate annual decreased fractional coverage of BET+BDT
     ! land cover conversion in CLM4.5 is the same for each timestep except for the beginning

     if (transient_landcover) then    !true when landuse data is used
        do fc = 1,num_soilc
           c = filter_soilc(fc)
           if( dtrotr_col(c)  >  0._r8 )then
              if( kmo == 1 .and. kda == 1 .and. mcsec == 0)then
                 lfc(c) = 0._r8
              end if
              if( kmo == 1 .and. kda == 1 .and. mcsec == dt)then
                 lfc(c) = dtrotr_col(c)*dayspyr*secspday/dt
              end if
           else
              lfc(c)=0._r8
           end if
        end do
     end if
     !
     ! calculate burned area fraction in cropland
     !
     do fc = 1,num_soilc
        c = filter_soilc(fc)
        baf_crop(c)=0._r8
     end do

     do fp = 1,num_soilp
        p = filter_soilp(fp)
        if( kmo == 1 .and. kda == 1 .and. mcsec == 0 )then
           burndate(p) = 10000 ! init. value; actual range [0 365]
        end if
     end do

     do pi = 1,max_patch_per_col
        do fc = 1,num_soilc
           c = filter_soilc(fc)
           g = col_pp%gridcell(c)
           t = col_pp%topounit(c)
           hdmlf=forc_hdm(g)
           if (pi <=  col_pp%npfts(c)) then
              p = col_pp%pfti(c) + pi - 1
              ! For crop
              if( forc_t(t)  >=  SHR_CONST_TKFRZ .and. &
                  (crop(veg_pp%itype(p)) == 1 .or. iscft(veg_pp%itype(p))) .and.  &
                   kmo == abm_lf(c) .and. forc_rain(t)+forc_snow(t) == 0._r8  .and. &
                   burndate(p) >= 999 .and. veg_pp%wtcol(p)  >  0._r8 )then ! catch  crop burn time

                 ! calculate human density impact on ag. fire
                 fhd = 0.04_r8+0.96_r8*exp(-1._r8*SHR_CONST_PI*(hdmlf/350._r8)**0.5_r8)

                 ! calculate impact of GDP on ag. fire
                 fgdp = 0.01_r8+0.99_r8*exp(-1._r8*SHR_CONST_PI*(gdp_lf(c)/10._r8))

                 ! calculate burned area
                 fb   = max(0.0_r8,min(1.0_r8,(fuelc_crop(c)-lfuel)/(ufuel-lfuel)))

                 ! crop fire only for generic crop types at this time
                 ! managed crops are treated as grasses if crop model is turned on
                 baf_crop(c) = baf_crop(c) + cropfire_a1/secsphr*fb*fhd*fgdp*veg_pp%wtcol(p)
                 if( fb*fhd*fgdp*veg_pp%wtcol(p)  >  0._r8)then
                    burndate(p)=kda
                 end if
              end if
           end if
        end do
     end do
     !
     ! calculate peatland fire
     !
     do fc = 1, num_soilc
        c = filter_soilc(fc)
        t = col_pp%topounit(c)
        g = col_pp%gridcell(c)
        if(grc_pp%latdeg(g) < borealat )then
           baf_peatf(c) = non_boreal_peatfire_c/secsphr*max(0._r8, &
                min(1._r8,(4.0_r8-prec60(t)*secspday)/ &
                4.0_r8))**2*peatf_lf(c)*(1._r8-fsat(c))
        else
           baf_peatf(c) = boreal_peatfire_c/secsphr*exp(-SHR_CONST_PI*(max(wf2(c),0._r8)/0.3_r8))* &
                max(0._r8,min(1._r8,(tsoi17(c)-SHR_CONST_TKFRZ)/10._r8))*peatf_lf(c)* &
                (1._r8-fsat(c))
        end if
     end do
     !
     ! calculate other fires
     !

     ! Set the number of timesteps for e-folding.
     ! When the simulation has run fewer than this number of steps,
     ! re-scale the e-folding time to get a stable early estimate.

     ! find which pool is the cwd pool
     i_cwd = 0
     do l = 1, ndecomp_pools
        if ( is_cwd(l) ) then
           i_cwd = l
        endif
     end do

     !
     ! begin column loop to calculate fractional area affected by fire
     !
     do fc = 1, num_soilc
        c = filter_soilc(fc)
        g = col_pp%gridcell(c)
        t = col_pp%topounit(c)
        hdmlf=forc_hdm(g)
        if( cropf_col(c)  <  1.0 )then
           if (trotr1_col(c)+trotr2_col(c)>0.6_r8) then
              farea_burned(c)=min(1.0_r8,baf_crop(c)+baf_peatf(c))
           else
              fuelc(c) = totlitc(c)+totvegc_col(c)-rootc_col(c)-fuelc_crop(c)*cropf_col(c)
              if (spinup_state == 1) fuelc(c) = fuelc(c) + ((spinup_mortality_factor - 1._r8)*deadstemc_col(c))
              do j = 1, nlevdecomp
                if (spinup_state == 1 .and. kyr < 40) then
                  fuelc(c) = fuelc(c)+decomp_cpools_vr(c,j,i_cwd) *dzsoi_decomp(j) * &
                    decomp_cascade_con%spinup_factor(i_cwd)
                else if (spinup_state == 1 .and. kyr >= 40) then
                  fuelc(c) = fuelc(c)+decomp_cpools_vr(c,j,i_cwd) *dzsoi_decomp(j) * &
                    decomp_cascade_con%spinup_factor(i_cwd) / cnstate_vars%scalaravg_col(c,j)
                else
                  fuelc(c) = fuelc(c)+decomp_cpools_vr(c,j,i_cwd) * dzsoi_decomp(j)
                end if
              end do
              fuelc(c) = fuelc(c)/(1._r8-cropf_col(c))
              fb       = max(0.0_r8,min(1.0_r8,(fuelc(c)-lfuel)/(ufuel-lfuel)))
              m        = max(0._r8,wf(c))
              fire_m   = exp(-SHR_CONST_PI *(m/0.69_r8)**2)*(1.0_r8 - max(0._r8, &
                   min(1._r8,(forc_rh(t)-30._r8)/(80._r8-30._r8))))*  &
                   min(1._r8,exp(SHR_CONST_PI*(forc_t(t)-SHR_CONST_TKFRZ)/10._r8))
              lh       = 0.0035_r8*6.8_r8*hdmlf**(0.43_r8)/30._r8/24._r8
              fs       = 1._r8-(0.01_r8+0.98_r8*exp(-0.025_r8*hdmlf))
              ig       = (lh+forc_lnfm(g)/(5.16_r8+2.16_r8*cos(3._r8*grc_pp%lat(g)))*0.25_r8)*(1._r8-fs)*(1._r8-cropf_col(c))
              nfire(c) = ig/secsphr*fb*fire_m*lgdp_col(c) !fire counts/km2/sec
              Lb_lf    = 1._r8+10.0_r8*(1._r8-EXP(-0.06_r8*forc_wind(t)))
              if ( wtlf(c) > 0.0_r8 )then
                 spread_m = (1.0_r8 - max(0._r8,min(1._r8,(btran_col(c)/wtlf(c)-0.3_r8)/ &
                      (0.7_r8-0.3_r8))))*(1.0_r8-max(0._r8, &
                      min(1._r8,(forc_rh(t)-30._r8)/(80._r8-30._r8))))
              else
                 spread_m = 0.0_r8
              end if
              farea_burned(c) = min(1._r8,(g0*spread_m*fsr_col(c)* &
                   fd_col(c)/1000._r8)**2*lgdp1_col(c)* &
                   lpop_col(c)*nfire(c)*SHR_CONST_PI*Lb_lf+ &
                   baf_crop(c)+baf_peatf(c))  ! fraction (0-1) per sec
           end if
           !
           ! if landuse change data is used, calculate deforestation fires and
           ! add it in the total of burned area fraction
           !
           if (transient_landcover) then    !true when landuse change data is used
              if( trotr1_col(c)+trotr2_col(c) > 0.6_r8 )then
                 if(( kmo == 1 .and. kda == 1 .and. mcsec == 0) .or. &
                      dtrotr_col(c) <=0._r8 )then
                    fbac1(c)        = 0._r8
                    farea_burned(c) = baf_crop(c)+baf_peatf(c)
                 else
                    cri = (4.0_r8*trotr1_col(c)+1.8_r8*trotr2_col(c))/(trotr1_col(c)+trotr2_col(c))
                    cli = (max(0._r8,min(1._r8,(cri-prec60(t)*secspday)/cri))**0.5)* &
                         (max(0._r8,min(1._r8,(cri-prec10(t)*secspday)/cri))**0.5)* &
                         max(0.0005_r8,min(1._r8,19._r8*dtrotr_col(c)*dayspyr*secspday/dt-0.001_r8))* &
                         max(0._r8,min(1._r8,(0.25_r8-(forc_rain(t)+forc_snow(t))*secsphr)/0.25_r8))
                    farea_burned(c) = cli*(cli_scale/secspday)+baf_crop(c)+baf_peatf(c)
                    ! burned area out of conversion region due to land use fire
                    fbac1(c) = max(0._r8,cli*(cli_scale/secspday) - 2.0_r8*lfc(c)/dt)
                 end if
                 ! total burned area out of conversion
                 fbac(c) = fbac1(c)+baf_crop(c)+baf_peatf(c)
              else
                 fbac(c) = farea_burned(c)
              end if
           end if

        else
           farea_burned(c) = min(1._r8,baf_crop(c)+baf_peatf(c))
        end if

        if (use_nofire) then
           ! zero out the fire area if NOFIRE flag is on

           farea_burned(c) = 0._r8
           baf_crop(c)     = 0._r8
           baf_peatf(c)    = 0._r8
           fbac(c)         = 0._r8
           fbac1(c)        = 0._r8
           ! with NOFIRE, tree carbon is still removed in landuse change regions by the
           ! landuse code
        end if

     end do  ! end of column loop

     if (use_firenet2 .and. .not. use_nofire) then
#ifdef CPL_BYPASS
        call FireNet2(bounds, num_soilc, filter_soilc, btran_col, fsat(bounds%begc:bounds%endc), &
             atm2lnd_vars%forc_hdm(bounds%begg:bounds%endg), atm2lnd_vars%forc_lnfm(bounds%begg:bounds%endg), &
             cnstate_vars)
#else
        call FireNet2(bounds, num_soilc, filter_soilc, btran_col, fsat(bounds%begc:bounds%endc), &
             forc_hdm(bounds%begg:bounds%endg), forc_lnfm(bounds%begg:bounds%endg), cnstate_vars)
#endif
     end if

   end associate

 end subroutine FireArea

 !-----------------------------------------------------------------------
 subroutine FireNet2 (bounds, num_soilc, filter_soilc, btran_col, fsat, hdm, lnfm, cnstate_vars)
   !
   ! !DESCRIPTION:
   ! FireNet2 AI burned area. Overwrites the ELM-Li total burned fraction computed in FireArea:
   !
   !   farea_burned(t) = P_d * g(x_t) / secspday                           [fraction s-1]
   !   g(x_t) = (1 - rh_term) * min(1, exp(pi*(T-Tf)/10)) * Lb(wind)/11 * dry(precip)
   !
   ! P_d (fraction day-1 per unit mean g) comes from firenet2_potential (MLP), evaluated at the first
   ! step of each day on the previous day's weather statistics and the current land state, or from
   ! firenet2_tf_potential (transformer) on the window of the last fn2t_L such daily feature vectors.
   ! The ELM-Li crop, peat and deforestation terms are kept as partition shares and rescaled to
   ! the FireNet2 total, so FireFluxes is unchanged. With firenet2_diag_only the features, P_d
   ! and g are computed and saved for history output, and the ELM-Li burned area is kept.
   ! Features 1-29 come from the ELM state (make_firenet2_params.py:FEATURES). With 35-feature weights,
   ! population (x18), GDP (x20), crop fraction (x21) and peat (x24) come from the annual FN2_* drivers
   ! instead, plus x30-35 = forest, grass, their and the crop 1-yr changes, and gross deforestation.
   !
   !$acc routine seq
   ! !USES:
   use elm_varcon     , only : secspday, spval
   use timeinfoMod    , only : dtime_mod, secs_curr, thiscalday_mod, dayspyr_mod, year_curr
   !
   ! !ARGUMENTS:
   type(bounds_type)  , intent(in)    :: bounds
   integer            , intent(in)    :: num_soilc       ! number of soil columns in filter
   integer            , intent(in)    :: filter_soilc(:) ! filter for soil columns
   real(r8)           , intent(in)    :: btran_col(bounds%begc:) ! root zone wetness of non-crop patches (col)
   real(r8)           , intent(in)    :: fsat(bounds%begc:)      ! fractional area with water table at surface
   real(r8)           , intent(in)    :: hdm(bounds%begg:)  ! population density (counts/km2)
   real(r8)           , intent(in)    :: lnfm(bounds%begg:) ! lightning frequency (counts/km2/hr)
   type(cnstate_type) , intent(inout) :: cnstate_vars
   !
   ! !LOCAL VARIABLES:
   real(r8), parameter :: dry_prec = 0.25_r8 / secsphr  ! precip threshold for a dry step (mm/s)
   integer  :: fc, c, g, t, l, nb, iy
   logical  :: day_start      ! first step of a new day
   logical  :: new_day        ! compute P_d for this column now
   real(r8) :: dt, rh_term, lb, dry, n, elm_tot, ai_tot, r
   real(r8) :: stat(fn2_nstat-1)
   real(r8) :: x(fn2_nfeat)
   !-----------------------------------------------------------------------

   associate(                                                       &
        forc_rh      => top_as%rhbot                              , & ! Input:  relative humidity (%)
        forc_wind    => top_as%windbot                            , & ! Input:  wind speed (m/s)
        forc_t       => top_as%tbot                               , & ! Input:  air temperature (K)
        forc_rain    => top_af%rain                               , & ! Input:  rain rate (mm/s)
        forc_snow    => top_af%snow                               , & ! Input:  snow rate (mm/s)
        prec60       => top_af%prec60d                            , & ! Input:  60-day mean precip (mm/s)
        prec10       => top_af%prec10d                            , & ! Input:  10-day mean precip (mm/s)
        tsoi17       => col_es%t_soi17cm                          , & ! Input:  soil T top 0.17 m (K)
        wf           => col_ws%wf                                 , & ! Input:  soil water frac. of whc top 0.05 m
        wf2          => col_ws%wf2                                , & ! Input:  soil water frac. of whc top 0.17 m
        fuelc        => col_cs%fuelc                              , & ! Input:  fuel load (gC/m2)
        cropf_col    => cnstate_vars%cropf_col                    , & ! Input:  cropland fraction in veg column
        lfwt         => cnstate_vars%lfwt_col                     , & ! Input:  non-crop, non-bare-soil fraction
        wtlf         => cnstate_vars%wtlf_col                     , & ! Input:  non-crop fraction
        trotr1_col   => cnstate_vars%trotr1_col                   , & ! Input:  BET weight on gridcell
        trotr2_col   => cnstate_vars%trotr2_col                   , & ! Input:  BDT weight on gridcell
        gdp_lf       => cnstate_vars%gdp_lf_col                   , & ! Input:  GDP (k 1995US$/capita)
        peatf_lf     => cnstate_vars%peatf_lf_col                 , & ! Input:  peatland fraction
        fsr_col      => cnstate_vars%fsr_col                      , & ! Input:  fire spread rate (m/s)
        fd_col       => cnstate_vars%fd_col                       , & ! Input:  fire duration (s)
        farea_burned => cnstate_vars%farea_burned_col             , & ! InOut:  total burned fraction (/s)
        baf_crop     => cnstate_vars%baf_crop_col                 , & ! InOut:  cropland burned fraction (/s)
        baf_peatf    => cnstate_vars%baf_peatf_col                , & ! InOut:  peatland burned fraction (/s)
        fbac         => cnstate_vars%fbac_col                     , & ! InOut:  burned fraction out of conversion (/s)
        fbac1        => cnstate_vars%fbac1_col                      & ! InOut:  conversion-region LU fire part (/s)
        )

     dt        = dtime_mod
     day_start = (secs_curr == nint(dt))
     ! driver record index of the current year; the previous year (land-cover change) is iy-1
     if (fn2_use_drv) iy = min(max(year_curr - fn2_drv_y0 + 1, 2), fn2_drv_ny)

     do fc = 1, num_soilc
        c = filter_soilc(fc)
        g = col_pp%gridcell(c)
        t = col_pp%topounit(c)

        ! sub-daily fire-weather kernel from the current forcing (ELM-Li fire terms)
        rh_term  = max(0._r8, min(1._r8, (forc_rh(t)-30._r8)/(80._r8-30._r8)))
        lb       = 1._r8 + 10.0_r8*(1._r8 - exp(-0.06_r8*forc_wind(t)))
        dry      = merge(1._r8, 0._r8, forc_rain(t)+forc_snow(t) < dry_prec)
        fn2_g(c) = (1._r8 - rh_term) * min(1._r8, exp(SHR_CONST_PI*(forc_t(t)-SHR_CONST_TKFRZ)/10._r8)) &
                   * lb/11._r8 * dry

        ! also start a column that has no accumulated steps yet (first step of the run)
        new_day = day_start .or. fn2_acc(c,fn2_nstat) == 0._r8
        if (new_day) then
           ! previous-day weather statistics (current step if no full day accumulated yet)
           n = fn2_acc(c,fn2_nstat)
           if (n > 0._r8) then
              stat(1) = fn2_acc(c,1)/n - SHR_CONST_TKFRZ       ! Tmean (degC)
              stat(2) = fn2_acc(c,2) - SHR_CONST_TKFRZ         ! Tmax (degC)
              stat(3) = fn2_acc(c,3)                           ! RHmin (%)
              stat(4) = fn2_acc(c,4)/n                         ! RHmean (%)
              stat(5) = fn2_acc(c,5)/n                         ! wind mean (m/s)
              stat(6) = fn2_acc(c,6)                           ! wind max (m/s)
              stat(7) = fn2_acc(c,7)/n*secspday                ! precip (mm/day)
              stat(8) = fn2_acc(c,8)/n                         ! dry-step fraction
              stat(9) = fn2_acc(c,9)/n                         ! mean g
           else
              stat(1:2) = forc_t(t) - SHR_CONST_TKFRZ
              stat(3:4) = forc_rh(t)
              stat(5:6) = forc_wind(t)
              stat(7)   = (forc_rain(t)+forc_snow(t))*secspday
              stat(8)   = dry
              stat(9)   = fn2_g(c)
           end if

           ! feature vector; order must match script/make_firenet2_params.py:FEATURES
           x(1:9) = stat(1:9)
           x(10)  = prec10(t)*secspday
           x(11)  = prec60(t)*secspday
           x(12)  = max(0._r8, wf(c))
           x(13)  = max(0._r8, wf2(c))
           if (wtlf(c) > 0._r8) then
              x(14) = btran_col(c)/wtlf(c)
           else
              x(14) = 0._r8
           end if
           x(15)  = fsat(c)
           x(16)  = tsoi17(c) - SHR_CONST_TKFRZ
           if (fuelc(c) < 1.e10_r8) then   ! fuelc is spval in columns FireArea skips
              x(17) = log(1._r8 + max(0._r8, fuelc(c)))
           else
              x(17) = 0._r8
           end if
           x(18)  = log(1._r8 + max(0._r8, hdm(g)))
           x(19)  = lnfm(g)
           x(20)  = log(1._r8 + max(0._r8, gdp_lf(c)))
           x(21)  = cropf_col(c)
           x(22)  = lfwt(c)
           x(23)  = trotr1_col(c) + trotr2_col(c)
           x(24)  = peatf_lf(c)
           x(25)  = fsr_col(c)
           x(26)  = fd_col(c)/secsphr
           x(27)  = sin(2._r8*SHR_CONST_PI*thiscalday_mod/dayspyr_mod)
           x(28)  = cos(2._r8*SHR_CONST_PI*thiscalday_mod/dayspyr_mod)
           x(29)  = grc_pp%latdeg(g)/90._r8
           if (fn2_use_drv) then
              ! LUH2-GCB / PIK / Kummu / GLWD drivers as in training (build_proxy_features.py --luh)
              x(18) = log(1._r8 + max(0._r8, fn2_drv_pop(g,iy)))
              x(20) = log(1._r8 + max(0._r8, fn2_drv_gdp(g,iy)))
              x(21) = fn2_drv_crop(g,iy)
              x(24) = fn2_drv_peatf(g)
              x(30) = fn2_drv_forest(g,iy)
              x(31) = fn2_drv_grass(g,iy)
              x(32) = fn2_drv_crop(g,iy)   - fn2_drv_crop(g,iy-1)
              x(33) = fn2_drv_forest(g,iy) - fn2_drv_forest(g,iy-1)
              x(34) = fn2_drv_grass(g,iy)  - fn2_drv_grass(g,iy-1)
              x(35) = fn2_drv_defor(g,iy)
           end if

           fn2_feat(c,:) = x(:)
           if (fn2_arch == fn2_arch_tf) then
              ! push today's features into the window (cold start: repeat them over the window)
              nb = fn2_nfeat*fn2t_L
              if (fn2t_xbuf(c,1) == spval) then
                 do l = 1, fn2t_L
                    fn2t_xbuf(c,(l-1)*fn2_nfeat+1:l*fn2_nfeat) = x(:)
                 end do
              else
                 fn2t_xbuf(c,1:nb-fn2_nfeat)    = fn2t_xbuf(c,fn2_nfeat+1:nb)
                 fn2t_xbuf(c,nb-fn2_nfeat+1:nb) = x(:)
              end if
              fn2_pday(c) = firenet2_tf_potential(fn2t_xbuf(c,:), fn2_region(g))
           else
              fn2_pday(c) = firenet2_potential(x, fn2_region(g))
           end if

           fn2_acc(c,:) = 0._r8
           fn2_acc(c,2) = -huge(1._r8)
           fn2_acc(c,3) =  huge(1._r8)
           fn2_acc(c,6) = -huge(1._r8)
        end if

        ! accumulate the current step into today's statistics
        fn2_acc(c,1)  = fn2_acc(c,1) + forc_t(t)
        fn2_acc(c,2)  = max(fn2_acc(c,2), forc_t(t))
        fn2_acc(c,3)  = min(fn2_acc(c,3), forc_rh(t))
        fn2_acc(c,4)  = fn2_acc(c,4) + forc_rh(t)
        fn2_acc(c,5)  = fn2_acc(c,5) + forc_wind(t)
        fn2_acc(c,6)  = max(fn2_acc(c,6), forc_wind(t))
        fn2_acc(c,7)  = fn2_acc(c,7) + forc_rain(t) + forc_snow(t)
        fn2_acc(c,8)  = fn2_acc(c,8) + dry
        fn2_acc(c,9)  = fn2_acc(c,9) + fn2_g(c)
        fn2_acc(c,10) = fn2_acc(c,10) + 1._r8
        fn2_wtg(c)    = col_pp%wtgcell(c)

        if (firenet2_diag_only) cycle

        ! FireNet2 total burned fraction; rescale ELM-Li partition terms to it
        elm_tot = farea_burned(c)
        ai_tot  = min(1._r8, fn2_pday(c)*fn2_g(c)/secspday)
        if (elm_tot > 0._r8) then
           r         = ai_tot/elm_tot
           baf_crop(c)  = baf_crop(c)*r
           baf_peatf(c) = baf_peatf(c)*r
           fbac(c)      = fbac(c)*r
           fbac1(c)     = fbac1(c)*r
        else
           baf_crop(c)  = 0._r8
           baf_peatf(c) = 0._r8
           fbac(c)      = ai_tot
           fbac1(c)     = 0._r8
        end if
        farea_burned(c) = ai_tot
     end do

   end associate

 end subroutine FireNet2

 !-----------------------------------------------------------------------
 function firenet2_potential(x, region) result(pday)
   !
   ! !DESCRIPTION:
   ! FireNet2 MLP: P_d = sigmoid(y1) * exp(min(y2, 0)), y = head_r(silu(...silu(W_in [xn; emb_r])))
   !
   !$acc routine seq
   ! !ARGUMENTS:
   real(r8), intent(in) :: x(fn2_nfeat)  ! raw features
   integer , intent(in) :: region        ! GFED basis region (0 = unknown)
   real(r8)             :: pday          ! daily fire potential (fraction/day per unit mean g)
   !
   ! !LOCAL VARIABLES:
   integer  :: l, ir
   real(r8) :: h0(fn2_nfeat+fn2_nemb), a(fn2_nhid), z(fn2_nhid), y(2)
   !-----------------------------------------------------------------------

   ir = max(0, min(fn2_nreg-1, region)) + 1
   h0(1:fn2_nfeat)  = (x - fn2_xmean)/fn2_xstd
   h0(fn2_nfeat+1:) = fn2_emb(:,ir)
   z = matmul(fn2_win, h0) + fn2_bin
   a = z/(1._r8 + exp(-max(z, -50._r8)))
   do l = 1, fn2_nlay-1
      z = matmul(fn2_whid(:,:,l), a) + fn2_bhid(:,l)
      a = z/(1._r8 + exp(-max(z, -50._r8)))
   end do
   y = matmul(fn2_wout(:,:,ir), a) + fn2_bout(:,ir)
   pday = exp(max(-50._r8, min(y(2), 0._r8)))/(1._r8 + exp(-max(y(1), -50._r8)))

 end function firenet2_potential

 !-----------------------------------------------------------------------
 function firenet2_tf_potential(xwin, region) result(pday)
   !
   ! !DESCRIPTION:
   ! FireNet2-TF: pre-LayerNorm transformer over the window of the last L daily feature vectors
   ! (model/firenet2/train_fn2tf.py:FireTF, reference numpy_forward). Token l (l = L is today):
   !   h_l = W_e clip((x_l - mean)/std) + b_e + pos_l + emb_r
   ! then nl blocks h = h + Attn(LN1(h)); h = h + FFN(LN2(h)) with multi-head attention over all L
   ! tokens and FFN = W_2 silu(W_1 . + b_1) + b_2; the last block is evaluated for today only.
   ! P_d = sigmoid(y1) * exp(min(y2 + log H, 0)), y = head_r(LN_f(h_L)), with the human factor
   ! log H = - sum_k beta(k,r) xn_L(hidx(k)) + sum_j gamma(j,r) xn_L(lcidx(j)) if the weights have one.
   !
   !$acc routine seq
   ! !ARGUMENTS:
   real(r8), intent(in) :: xwin(fn2_nfeat*fn2t_L)  ! raw features, oldest day first, today last
   integer , intent(in) :: region                  ! GFED basis region (0 = unknown)
   real(r8)             :: pday                    ! daily fire potential (fraction/day per unit mean g)
   !
   ! !LOCAL VARIABLES:
   integer  :: ir, i, l, lq, m, hd, j0, dh, d
   real(r8) :: xn(fn2_nfeat), h(fn2t_d,fn2t_L), z(fn2t_d,fn2t_L), kk(fn2t_d,fn2t_L), vv(fn2t_d,fn2t_L)
   real(r8) :: q(fn2t_d), o(fn2t_d), u(fn2t_d), s(fn2t_L), f(fn2t_dff), y(2)
   !-----------------------------------------------------------------------

   d  = fn2t_d
   dh = d/fn2t_nhead
   ir = max(0, min(fn2_nreg-1, region)) + 1
   do l = 1, fn2t_L
      xn = max(-fn2t_clip, min(fn2t_clip, (xwin((l-1)*fn2_nfeat+1:l*fn2_nfeat) - fn2_xmean)/fn2_xstd))
      h(:,l) = matmul(fn2t_we, xn) + fn2t_be + fn2t_pos(:,l) + fn2_emb(:,ir)
   end do

   do i = 1, fn2t_nl
      do l = 1, fn2t_L
         z(:,l)  = fn2t_layernorm(h(:,l), fn2t_ln1g(:,i), fn2t_ln1b(:,i), d)
         kk(:,l) = matmul(fn2t_wqkv(d+1:2*d,:,i), z(:,l)) + fn2t_bqkv(d+1:2*d,i)
         vv(:,l) = matmul(fn2t_wqkv(2*d+1:3*d,:,i), z(:,l)) + fn2t_bqkv(2*d+1:3*d,i)
      end do
      ! queries: all tokens, last block today only; h(:,lq) is only needed for its own residual
      do lq = merge(fn2t_L, 1, i == fn2t_nl), fn2t_L
         q = matmul(fn2t_wqkv(1:d,:,i), z(:,lq)) + fn2t_bqkv(1:d,i)
         do hd = 1, fn2t_nhead
            j0 = (hd-1)*dh
            do m = 1, fn2t_L
               s(m) = dot_product(q(j0+1:j0+dh), kk(j0+1:j0+dh,m))/sqrt(real(dh, r8))
            end do
            s = exp(s - maxval(s))
            s = s/sum(s)
            o(j0+1:j0+dh) = matmul(vv(j0+1:j0+dh,:), s)
         end do
         u = h(:,lq) + matmul(fn2t_wo(:,:,i), o) + fn2t_bo(:,i)
         f = matmul(fn2t_w1(:,:,i), fn2t_layernorm(u, fn2t_ln2g(:,i), fn2t_ln2b(:,i), d)) + fn2t_b1(:,i)
         f = f/(1._r8 + exp(-max(f, -50._r8)))
         h(:,lq) = u + matmul(fn2t_w2(:,:,i), f) + fn2t_b2(:,i)
      end do
   end do

   u = fn2t_layernorm(h(:,fn2t_L), fn2t_lnfg, fn2t_lnfb, d)
   y = matmul(fn2_wout(:,:,ir), u) + fn2_bout(:,ir)
   ! xn holds today's (l = L) normalized features
   if (fn2t_nh > 0)  y(2) = y(2) - dot_product(fn2t_hbeta(:,ir), xn(fn2t_hidx))
   if (fn2t_nlc > 0) y(2) = y(2) + dot_product(fn2t_hgamma(:,ir), xn(fn2t_lcidx))
   pday = exp(max(-50._r8, min(y(2), 0._r8)))/(1._r8 + exp(-max(y(1), -50._r8)))

 end function firenet2_tf_potential

 !-----------------------------------------------------------------------
 function fn2t_layernorm(x, gam, bet, n) result(z)
   ! LayerNorm (eps 1e-5, biased variance) as torch.nn.LayerNorm
   !$acc routine seq
   integer , intent(in) :: n
   real(r8), intent(in) :: x(n), gam(n), bet(n)
   real(r8)             :: z(n)
   real(r8)             :: mu, var
   mu  = sum(x)/n
   var = sum((x - mu)**2)/n
   z   = (x - mu)/sqrt(var + 1.e-5_r8)*gam + bet
 end function fn2t_layernorm

 !-----------------------------------------------------------------------
 subroutine firenet2_init(bounds)
   !
   ! !DESCRIPTION:
   ! Read FireNet2 parameters and the GFED basis region map, allocate state, add history fields.
   ! Weights are read from fsurdat unless firenet2_paramfile is set: fn2t_* variables select the
   ! transformer FireNet2-TF, else fn2_* the MLP. The region map (FN2_GFED_REGION, 0 = unknown,
   ! 1-14 = GFED basis regions) is always read from fsurdat.
   !
   ! !USES:
   use elm_varctl   , only : fsurdat, firenet2_paramfile
   use elm_varcon   , only : spval, grlnd
   use fileutils    , only : getfil
   use ncdio_pio    , only : file_desc_t, ncd_pio_openfile, ncd_pio_closefile, ncd_io, ncd_inqdlen, ncd_inqdid
   use histFileMod  , only : hist_addfld1d
   !
   ! !ARGUMENTS:
   type(bounds_type), intent(in) :: bounds
   !
   ! !LOCAL VARIABLES:
   type(file_desc_t)  :: ncid
   character(len=256) :: locfn, srcfile
   character(len=8)   :: fname
   integer            :: dimid, nin, nhl, k
   logical            :: readv
   real(r8), pointer  :: region_r(:)
   real(r8), pointer  :: p1(:), p2(:,:)   ! FN2_* driver read buffers
   real(r8), pointer  :: ptr(:)
   !-----------------------------------------------------------------------

   if (len_trim(firenet2_paramfile) > 0) then
      srcfile = firenet2_paramfile
   else
      srcfile = fsurdat
   end if
   if (masterproc) write(iulog,*) 'FireNet2: reading weights from ', trim(srcfile)

   call getfil(srcfile, locfn, 0)
   call ncd_pio_openfile(ncid, trim(locfn), 0)
   call ncd_inqdid(ncid, 'fn2t_L', dimid, dimexist=readv)
   if (readv) then
      call firenet2_tf_read()
   else
      call firenet2_mlp_read()
   end if
   call ncd_pio_closefile(ncid)
   if (any(fn2_xstd <= 0._r8)) call endrun(msg='ERROR: FireNet2 x_std <= 0'//errMsg(__FILE__, __LINE__))

   ! annual human/land-cover drivers (required by, and only used with, the land-cover feature set)
   fn2_use_drv = (fn2_nfeat == fn2_nfeat_lc)
   if (fn2_use_drv) call firenet2_drivers_read()

   ! GFED basis region per gridcell (0 = unknown)
   allocate(fn2_region(bounds%begg:bounds%endg))
   allocate(region_r(bounds%begg:bounds%endg))
   call getfil(fsurdat, locfn, 0)
   call ncd_pio_openfile(ncid, trim(locfn), 0)
   call ncd_io('FN2_GFED_REGION', region_r, 'gridcell', 'read', ncid, readvar=readv)
   call ncd_pio_closefile(ncid)
   if (readv) then
      fn2_region(:) = nint(region_r(:))
   else
      fn2_region(:) = 0
      if (masterproc) write(iulog,*) 'FireNet2: WARNING FN2_GFED_REGION not on fsurdat, using region 0'
   end if
   deallocate(region_r)

   allocate(fn2_acc(bounds%begc:bounds%endc, fn2_nstat)); fn2_acc(:,:)  = 0._r8
   allocate(fn2_pday(bounds%begc:bounds%endc));           fn2_pday(:)   = spval
   allocate(fn2_g(bounds%begc:bounds%endc));              fn2_g(:)      = spval
   allocate(fn2_wtg(bounds%begc:bounds%endc));            fn2_wtg(:)    = spval
   allocate(fn2_feat(bounds%begc:bounds%endc, fn2_nfeat)); fn2_feat(:,:) = spval
   if (fn2_arch == fn2_arch_tf) then
      allocate(fn2t_xbuf(bounds%begc:bounds%endc, fn2_nfeat*fn2t_L)); fn2t_xbuf(:,:) = spval
   end if

   !$acc update device(fn2_nhid, fn2_nlay, fn2_nemb, fn2_nreg, fn2_xmean, fn2_xstd, fn2_emb, &
   !$acc    fn2_win, fn2_bin, fn2_whid, fn2_bhid, fn2_wout, fn2_bout, fn2_region, fn2_acc, fn2_pday, &
   !$acc    fn2_g, fn2_feat, fn2_wtg, fn2_arch, fn2_nfeat)
   if (fn2_arch == fn2_arch_tf) then
      !$acc update device(fn2t_L, fn2t_d, fn2t_nhead, fn2t_nl, fn2t_dff, fn2t_clip, fn2t_we, fn2t_be, &
      !$acc    fn2t_pos, fn2t_ln1g, fn2t_ln1b, fn2t_ln2g, fn2t_ln2b, fn2t_wqkv, fn2t_bqkv, fn2t_wo, fn2t_bo, &
      !$acc    fn2t_w1, fn2t_b1, fn2t_w2, fn2t_b2, fn2t_lnfg, fn2t_lnfb, fn2t_xbuf)
      !$acc update device(fn2t_nh, fn2t_nlc, fn2t_hidx, fn2t_lcidx, fn2t_hbeta, fn2t_hgamma)
   end if

   call hist_addfld1d (fname='FIRENET2_PDAY', units='fraction/day', &
        avgflag='A', long_name='FireNet2 daily fire potential (BF_d = PDAY * mean g)', &
        ptr_col=fn2_pday, l2g_scale_type='veg', default='inactive')
   call hist_addfld1d (fname='FIRENET2_G', units='unitless', &
        avgflag='A', long_name='FireNet2 sub-daily fire-weather kernel g', &
        ptr_col=fn2_g, l2g_scale_type='veg', default='inactive')
   call hist_addfld1d (fname='FN2_WTG', units='unitless', &
        avgflag='A', long_name='FireNet2 vegetated column weight on gridcell', &
        ptr_col=fn2_wtg, l2g_scale_type='veg', default='inactive')
   do k = 1, fn2_nfeat
      write(fname,'(a,i2.2)') 'FN2_X', k
      ptr(bounds%begc:bounds%endc) => fn2_feat(:,k)
      call hist_addfld1d (fname=trim(fname), units='see make_firenet2_params.py:FEATURES', &
           avgflag='A', long_name='FireNet2 daily input feature (constant within each day)', &
           ptr_col=ptr, l2g_scale_type='veg', default='inactive')
   end do

   if (masterproc) then
      if (fn2_arch == fn2_arch_tf) then
         write(iulog,*) 'FireNet2-TF: nfeat=', fn2_nfeat, ' L=', fn2t_L, ' d=', fn2t_d, ' nhead=', fn2t_nhead, &
              ' nl=', fn2t_nl, ' dff=', fn2t_dff, ' nreg=', fn2_nreg, ' diag_only=', firenet2_diag_only
         write(iulog,*) 'FireNet2-TF: human factor terms nh=', fn2t_nh, ' nlc=', fn2t_nlc
         if (fn2_use_drv) write(iulog,*) 'FireNet2: FN2_* drivers ', fn2_drv_y0, '-', fn2_drv_y0+fn2_drv_ny-1
      else
         write(iulog,*) 'FireNet2: nfeat=', fn2_nfeat, ' nemb=', fn2_nemb, &
              ' nhid=', fn2_nhid, ' nlay=', fn2_nlay, ' nreg=', fn2_nreg, ' diag_only=', firenet2_diag_only
      end if
   end if

 contains

   subroutine firenet2_tf_read()
     ! FireNet2-TF weights (fn2t_* variables, script/make_firenet2_params.py --arch fn2tf)
     fn2_arch = fn2_arch_tf
     call ncd_inqdlen(ncid, dimid, fn2t_L,     name='fn2t_L')
     call ncd_inqdlen(ncid, dimid, nin,        name='fn2t_nfeat')
     call ncd_inqdlen(ncid, dimid, fn2t_d,     name='fn2t_d')
     call ncd_inqdlen(ncid, dimid, fn2t_nhead, name='fn2t_nhead')
     call ncd_inqdlen(ncid, dimid, fn2t_nl,    name='fn2t_nl')
     call ncd_inqdlen(ncid, dimid, fn2t_dff,   name='fn2t_dff')
     call ncd_inqdlen(ncid, dimid, fn2_nreg,   name='fn2t_nreg')
     if (nin /= fn2_nfeat_elm .and. nin /= fn2_nfeat_lc) &
          call endrun(msg='ERROR: FireNet2 fn2t_nfeat on file not 29 or 35'//errMsg(__FILE__, __LINE__))
     fn2_nfeat = nin
     if (mod(fn2t_d, fn2t_nhead) /= 0) call endrun(msg='ERROR: FireNet2 fn2t_d not a multiple of fn2t_nhead'// &
          errMsg(__FILE__, __LINE__))
     fn2_nemb = fn2t_d
     fn2_nhid = 0
     fn2_nlay = 0

     allocate(fn2_xmean(fn2_nfeat), fn2_xstd(fn2_nfeat), fn2_emb(fn2t_d,fn2_nreg))
     allocate(fn2_wout(2,fn2t_d,fn2_nreg), fn2_bout(2,fn2_nreg))
     allocate(fn2t_we(fn2t_d,fn2_nfeat), fn2t_be(fn2t_d), fn2t_pos(fn2t_d,fn2t_L))
     allocate(fn2t_ln1g(fn2t_d,fn2t_nl), fn2t_ln1b(fn2t_d,fn2t_nl), fn2t_ln2g(fn2t_d,fn2t_nl), fn2t_ln2b(fn2t_d,fn2t_nl))
     allocate(fn2t_wqkv(3*fn2t_d,fn2t_d,fn2t_nl), fn2t_bqkv(3*fn2t_d,fn2t_nl))
     allocate(fn2t_wo(fn2t_d,fn2t_d,fn2t_nl), fn2t_bo(fn2t_d,fn2t_nl))
     allocate(fn2t_w1(fn2t_dff,fn2t_d,fn2t_nl), fn2t_b1(fn2t_dff,fn2t_nl))
     allocate(fn2t_w2(fn2t_d,fn2t_dff,fn2t_nl), fn2t_b2(fn2t_d,fn2t_nl))
     allocate(fn2t_lnfg(fn2t_d), fn2t_lnfb(fn2t_d))

     call ncd_io('fn2t_clip',   fn2t_clip, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_clip')
     call ncd_io('fn2t_x_mean', fn2_xmean, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_x_mean')
     call ncd_io('fn2t_x_std',  fn2_xstd,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_x_std')
     call ncd_io('fn2t_w_e',    fn2t_we,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_w_e')
     call ncd_io('fn2t_b_e',    fn2t_be,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_b_e')
     call ncd_io('fn2t_pos',    fn2t_pos,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_pos')
     call ncd_io('fn2t_emb',    fn2_emb,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_emb')
     call ncd_io('fn2t_ln1_g',  fn2t_ln1g, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_ln1_g')
     call ncd_io('fn2t_ln1_b',  fn2t_ln1b, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_ln1_b')
     call ncd_io('fn2t_ln2_g',  fn2t_ln2g, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_ln2_g')
     call ncd_io('fn2t_ln2_b',  fn2t_ln2b, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_ln2_b')
     call ncd_io('fn2t_w_qkv',  fn2t_wqkv, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_w_qkv')
     call ncd_io('fn2t_b_qkv',  fn2t_bqkv, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_b_qkv')
     call ncd_io('fn2t_w_o',    fn2t_wo,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_w_o')
     call ncd_io('fn2t_b_o',    fn2t_bo,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_b_o')
     call ncd_io('fn2t_w_ff1',  fn2t_w1,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_w_ff1')
     call ncd_io('fn2t_b_ff1',  fn2t_b1,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_b_ff1')
     call ncd_io('fn2t_w_ff2',  fn2t_w2,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_w_ff2')
     call ncd_io('fn2t_b_ff2',  fn2t_b2,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_b_ff2')
     call ncd_io('fn2t_lnf_g',  fn2t_lnfg, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_lnf_g')
     call ncd_io('fn2t_lnf_b',  fn2t_lnfb, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_lnf_b')
     call ncd_io('fn2t_w_out',  fn2_wout,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_w_out')
     call ncd_io('fn2t_b_out',  fn2_bout,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_b_out')

     ! optional knowledge-guided human factor
     call ncd_inqdid(ncid, 'fn2t_nh', dimid, dimexist=readv)
     if (readv) then
        call ncd_inqdlen(ncid, dimid, fn2t_nh, name='fn2t_nh')
        allocate(fn2t_hidx(fn2t_nh), fn2t_hbeta(fn2t_nh,fn2_nreg))
        call ncd_io('fn2t_h_idx',  fn2t_hidx,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_h_idx')
        call ncd_io('fn2t_h_beta', fn2t_hbeta, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_h_beta')
        if (any(fn2t_hidx < 1 .or. fn2t_hidx > fn2_nfeat)) &
             call endrun(msg='ERROR: FireNet2 fn2t_h_idx out of range'//errMsg(__FILE__, __LINE__))
     end if
     call ncd_inqdid(ncid, 'fn2t_nlc', dimid, dimexist=readv)
     if (readv) then
        call ncd_inqdlen(ncid, dimid, fn2t_nlc, name='fn2t_nlc')
        allocate(fn2t_lcidx(fn2t_nlc), fn2t_hgamma(fn2t_nlc,fn2_nreg))
        call ncd_io('fn2t_lc_idx',  fn2t_lcidx,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_lc_idx')
        call ncd_io('fn2t_h_gamma', fn2t_hgamma, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2t_h_gamma')
        if (any(fn2t_lcidx < 1 .or. fn2t_lcidx > fn2_nfeat)) &
             call endrun(msg='ERROR: FireNet2 fn2t_lc_idx out of range'//errMsg(__FILE__, __LINE__))
     end if
   end subroutine firenet2_tf_read

   subroutine firenet2_drivers_read()
     ! FN2_* annual drivers (fn2_year, lsmlat, lsmlon) and static FN2_PEATF from fsurdat
     integer, allocatable :: years(:)
     call getfil(fsurdat, locfn, 0)
     call ncd_pio_openfile(ncid, trim(locfn), 0)
     call ncd_inqdid(ncid, 'fn2_year', dimid, dimexist=readv)
     if (.not. readv) call endrun(msg='ERROR: FireNet2 weights with land-cover features need the FN2_* '// &
          'drivers on fsurdat (make_firenet2_params.py --drivers)'//errMsg(__FILE__, __LINE__))
     call ncd_inqdlen(ncid, dimid, fn2_drv_ny, name='fn2_year')
     if (fn2_drv_ny < 2) call endrun(msg='ERROR: FireNet2 fn2_year < 2'//errMsg(__FILE__, __LINE__))
     allocate(years(fn2_drv_ny))
     call ncd_io('FN2_YEAR', years, 'read', ncid, readvar=readv); call fn2_check(readv, 'FN2_YEAR')
     fn2_drv_y0 = years(1)
     if (any(years /= fn2_drv_y0 + (/(k, k = 0, fn2_drv_ny-1)/))) &
          call endrun(msg='ERROR: FireNet2 FN2_YEAR not consecutive'//errMsg(__FILE__, __LINE__))
     allocate(fn2_drv_pop(bounds%begg:bounds%endg, fn2_drv_ny), fn2_drv_gdp(bounds%begg:bounds%endg, fn2_drv_ny))
     allocate(fn2_drv_crop(bounds%begg:bounds%endg, fn2_drv_ny), fn2_drv_forest(bounds%begg:bounds%endg, fn2_drv_ny))
     allocate(fn2_drv_grass(bounds%begg:bounds%endg, fn2_drv_ny), fn2_drv_defor(bounds%begg:bounds%endg, fn2_drv_ny))
     allocate(fn2_drv_peatf(bounds%begg:bounds%endg))
     allocate(p2(bounds%begg:bounds%endg, fn2_drv_ny), p1(bounds%begg:bounds%endg))
     call drv2('FN2_POP', fn2_drv_pop)
     call drv2('FN2_GDP', fn2_drv_gdp)
     call drv2('FN2_CROP', fn2_drv_crop)
     call drv2('FN2_FOREST', fn2_drv_forest)
     call drv2('FN2_GRASS', fn2_drv_grass)
     call drv2('FN2_DEFOR', fn2_drv_defor)
     call ncd_io(ncid=ncid, varname='FN2_PEATF', flag='read', data=p1, dim1name=grlnd, readvar=readv)
     call fn2_check(readv, 'FN2_PEATF')
     fn2_drv_peatf(:) = p1(:)
     deallocate(p1, p2)
     call ncd_pio_closefile(ncid)
     deallocate(years)
     !$acc update device(fn2_use_drv, fn2_drv_y0, fn2_drv_ny, fn2_drv_pop, fn2_drv_gdp, fn2_drv_crop, &
     !$acc    fn2_drv_forest, fn2_drv_grass, fn2_drv_defor, fn2_drv_peatf)
   end subroutine firenet2_drivers_read

   subroutine drv2(name, dat)
     ! (fn2_year, lsmlat, lsmlon) driver field into dat(gridcell, year), via the pointer buffer p2
     character(len=*), intent(in)  :: name
     real(r8)        , intent(out) :: dat(bounds%begg:, :)
     call ncd_io(ncid=ncid, varname=name, flag='read', data=p2, dim1name=grlnd, readvar=readv)
     call fn2_check(readv, name)
     dat(:,:) = p2(:,:)
   end subroutine drv2

   subroutine firenet2_mlp_read()
     ! MLP weights (fn2_* variables, script/make_firenet2_params.py)
     fn2_arch = fn2_arch_mlp
     call ncd_inqdid(ncid, 'fn2_nin', dimid, dimexist=readv)
     if (.not. readv) call endrun(msg='ERROR: FireNet2 weights (fn2_* or fn2t_*) not found on '// &
          trim(srcfile)//errMsg(__FILE__, __LINE__))
     call ncd_inqdlen(ncid, dimid, nin,      name='fn2_nin')
     call ncd_inqdlen(ncid, dimid, fn2_nhid, name='fn2_nhid')
     call ncd_inqdlen(ncid, dimid, nhl,      name='fn2_nhidlay')
     call ncd_inqdlen(ncid, dimid, fn2_nemb, name='fn2_nemb')
     call ncd_inqdlen(ncid, dimid, fn2_nreg, name='fn2_nreg')
     if (nin /= fn2_nfeat) call endrun(msg='ERROR: FireNet2 fn2_nin on file /= fn2_nfeat'//errMsg(__FILE__, __LINE__))

     allocate(fn2_xmean(fn2_nfeat), fn2_xstd(fn2_nfeat), fn2_emb(fn2_nemb,fn2_nreg))
     allocate(fn2_win(fn2_nhid,fn2_nfeat+fn2_nemb), fn2_bin(fn2_nhid))
     allocate(fn2_whid(fn2_nhid,fn2_nhid,nhl), fn2_bhid(fn2_nhid,nhl))
     allocate(fn2_wout(2,fn2_nhid,fn2_nreg), fn2_bout(2,fn2_nreg))

     call ncd_io('fn2_nlay',   fn2_nlay,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_nlay')
     call ncd_io('fn2_x_mean', fn2_xmean, 'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_x_mean')
     call ncd_io('fn2_x_std',  fn2_xstd,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_x_std')
     call ncd_io('fn2_emb',    fn2_emb,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_emb')
     call ncd_io('fn2_w_in',   fn2_win,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_w_in')
     call ncd_io('fn2_b_in',   fn2_bin,   'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_b_in')
     call ncd_io('fn2_w_hid',  fn2_whid,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_w_hid')
     call ncd_io('fn2_b_hid',  fn2_bhid,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_b_hid')
     call ncd_io('fn2_w_out',  fn2_wout,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_w_out')
     call ncd_io('fn2_b_out',  fn2_bout,  'read', ncid, readvar=readv); call fn2_check(readv, 'fn2_b_out')
     if (fn2_nlay < 1 .or. fn2_nlay-1 > nhl) call endrun(msg='ERROR: FireNet2 nlay'//errMsg(__FILE__, __LINE__))
   end subroutine firenet2_mlp_read

   subroutine fn2_check(readv, name)
     logical         , intent(in) :: readv
     character(len=*), intent(in) :: name
     if (.not. readv) call endrun(msg='ERROR: FireNet2 variable '//trim(name)//' not found on '// &
          trim(srcfile)//errMsg(__FILE__, __LINE__))
   end subroutine fn2_check

 end subroutine firenet2_init

 !-----------------------------------------------------------------------
 subroutine FireNet2Restart(bounds, ncid, flag)
   !
   ! !DESCRIPTION:
   ! Write/read the FireNet2 weather accumulators of the current day, so that the first day after a
   ! restart sees the same previous-day statistics as a continuous run, and for FireNet2-TF the
   ! feature window (FN2T_XBUF; missing or of another window length -> cold start).
   !
   ! !USES:
   use ncdio_pio  , only : file_desc_t, ncd_double, ncd_defdim, ncd_inqdid, ncd_inqdlen
   use restUtilMod, only : restartvar
   use elm_varcon , only : spval
   !
   ! !ARGUMENTS:
   type(bounds_type), intent(in)    :: bounds
   type(file_desc_t), intent(inout) :: ncid
   character(len=*) , intent(in)    :: flag   ! 'define', 'write' or 'read'
   !
   ! !LOCAL VARIABLES:
   integer           :: k, dimid, nb
   logical           :: readvar
   character(len=16) :: vname
   real(r8), pointer :: ptr(:)
   real(r8), pointer :: ptr2(:,:)
   !-----------------------------------------------------------------------
   if (.not. use_firenet2) return
   do k = 1, fn2_nstat
      write(vname,'(a,i2.2)') 'FN2_ACC', k
      ptr(bounds%begc:bounds%endc) => fn2_acc(:,k)
      call restartvar(ncid=ncid, flag=flag, varname=trim(vname), xtype=ncd_double, &
           dim1name='column', long_name='FireNet2 daily weather accumulator', units='', &
           interpinic_flag='skip', readvar=readvar, data=ptr)
      if (flag == 'read' .and. .not. readvar) fn2_acc(:,:) = 0._r8   ! start a fresh day
   end do
   if (fn2_arch == fn2_arch_tf) then
      nb = fn2_nfeat*fn2t_L
      if (flag == 'define') call ncd_defdim(ncid, 'fn2t_buf', nb, dimid)
      readvar = .true.
      if (flag == 'read') then
         call ncd_inqdid(ncid, 'fn2t_buf', dimid, dimexist=readvar)
         if (readvar) then
            call ncd_inqdlen(ncid, dimid, k)
            readvar = (k == nb)
         end if
      end if
      if (readvar) then
         ptr2 => fn2t_xbuf
         call restartvar(ncid=ncid, flag=flag, varname='FN2T_XBUF', xtype=ncd_double, &
              dim1name='column', dim2name='fn2t_buf', switchdim=.true., &
              long_name='FireNet2-TF raw daily feature window (oldest day first)', units='', &
              interpinic_flag='skip', readvar=readvar, data=ptr2)
      end if
      if (flag == 'read' .and. .not. readvar) then
         fn2t_xbuf(:,:) = spval
         if (masterproc) write(iulog,*) 'FireNet2-TF: no matching FN2T_XBUF on restart, cold-start window'
      end if
   end if
   if (flag == 'read') then
      !$acc update device(fn2_acc)
      if (fn2_arch == fn2_arch_tf) then
         !$acc update device(fn2t_xbuf)
      end if
   end if
 end subroutine FireNet2Restart

 !-----------------------------------------------------------------------
 subroutine FireFluxes (num_soilc, filter_soilc, num_soilp, filter_soilp, &
      cnstate_vars )
   !
   ! !DESCRIPTION:
   ! Fire effects routine for coupled carbon-nitrogen code (CN).
   ! Relies primarily on estimate of fractional area burned, from FireArea().
   !
   ! Total fire carbon emissions (g C/m2 land area/yr)
   !  =avg(COL_FIRE_CLOSS)*seconds_per_year + avg(SOMC_FIRE)*seconds_per_year +
   !   avg(LF_CONV_CFLUX)*seconds_per_year*min(1.0,avg(LFC2)*seconds_per_year)*0.8
   ! where avg means the temporal average in a year
   ! seconds_per_year is the number of seconds in a year.
   !
   ! !USES:
      !$acc routine seq
   use pftvarcon            , only: cc_leaf,cc_lstem,cc_dstem,cc_other,fm_leaf,fm_lstem,fm_other,fm_root,fm_lroot,fm_droot
   use pftvarcon            , only: lf_flab,lf_fcel,lf_flig,fr_flab,fr_fcel,fr_flig
   use pftvarcon            , only: iscft, crop
   use elm_varpar           , only: max_patch_per_col
   use elm_varctl           , only: spinup_state, spinup_mortality_factor
   use dynSubgridControlMod , only: get_flanduse_timeseries
   use elm_varcon           , only: secspday
   use dynSubgridControlMod , only: run_has_transient_landcover
   !
   ! !ARGUMENTS:
   integer                  , intent(in)    :: num_soilc       ! number of soil columns in filter
   integer                  , intent(in)    :: filter_soilc(:) ! filter for soil columns
   integer                  , intent(in)    :: num_soilp       ! number of soil patches in filter
   integer                  , intent(in)    :: filter_soilp(:) ! filter for soil patches
   type(cnstate_type)       , intent(inout) :: cnstate_vars
   real(r8)  :: dt                   ! time step variable (s)
   real(r8)  :: dayspyr              ! days per year
   integer   :: kyr, kmo, kda, mcsec
   !
   ! !LOCAL VARIABLES:
   integer :: g,c,p,j,l,pi   ! indices
   real(r8):: m_veg                ! speedup factor for accelerated decomp
   integer :: fp,fc                ! filter indices
   real(r8):: f                    ! rate for fire effects (1/s)
   integer :: itype
   real(r8):: cc_other_sc, wt_col, baf_crop_sc,lprof_pj,fr_prof_pj,cr_prof_pj,st_prof_pj

   logical           :: transient_landcover  ! whether this run has any prescribed transient landcover

   !-----------------------------------------------------------------------

   ! NOTE: VR      = Vertically Resolved
   !       conv.   = conversion
   !       frac.   = fraction
   !       BAF     = Burned Area Fraction
   !       ann.    = annual
   !       GC      = gridcell
   !       dt      = timestep
   !       C       = Carbon
   !       N       = Nitrogen
   !       emis.   = emissions
   !       decomp. = decomposing

   associate(                                                                                                   &
        is_cwd                              =>    decomp_cascade_con%is_cwd            , & ! Input:  [logical  (:)     ]  TRUE => pool is a cwd pool
        is_litter                           =>    decomp_cascade_con%is_litter         , & ! Input:  [logical  (:)     ]  TRUE => pool is a litter pool

        cropf_col                           =>    cnstate_vars%cropf_col               , & ! Input:  [real(r8) (:)     ]  cropland fraction in veg column
        croot_prof                          =>    cnstate_vars%croot_prof_patch        , & ! Input:  [real(r8) (:,:)   ]  (1/m) profile of coarse roots
        stem_prof                           =>    cnstate_vars%stem_prof_patch         , & ! Input:  [real(r8) (:,:)   ]  (1/m) profile of stems
        froot_prof                          =>    cnstate_vars%froot_prof_patch        , & ! Input:  [real(r8) (:,:)   ]  (1/m) profile of fine roots
        leaf_prof                           =>    cnstate_vars%leaf_prof_patch         , & ! Input:  [real(r8) (:,:)   ]  (1/m) profile of leaves
        farea_burned                        =>    cnstate_vars%farea_burned_col        , & ! Input:  [real(r8) (:)     ]  fractional area burned (/sec)
        lfc                                 =>    cnstate_vars%lfc_col                 , & ! Input:  [real(r8) (:)     ]  conv. area frac. of BET+BDT that haven't burned before
        lfc2                                =>    cnstate_vars%lfc2_col                , & ! Output: [real(r8) (:)     ]  conv. area frac. of BET+BDT burned this dt (/sec)
        fbac1                               =>    cnstate_vars%fbac1_col               , & ! Input:  [real(r8) (:)     ]  burned area out of conv. region due to LU fire
        fbac                                =>    cnstate_vars%fbac_col                , & ! Input:  [real(r8) (:)     ]  total burned area out of conversion (/sec)
        baf_crop                            =>    cnstate_vars%baf_crop_col            , & ! Input:  [real(r8) (:)     ]  BAF for cropland
        baf_peatf                           =>    cnstate_vars%baf_peatf_col           , & ! Input:  [real(r8) (:)     ]  BAF for peatlabd
        trotr1_col                          =>    cnstate_vars%trotr1_col              , & ! Input:  [real(r8) (:)     ]  pft weight of BET on the gridcell (0-1)
        trotr2_col                          =>    cnstate_vars%trotr2_col              , & ! Input:  [real(r8) (:)     ]  pft weight of BDT on the gridcell (0-1)
        dtrotr_col                          =>    cnstate_vars%dtrotr_col              , & ! Input:  [real(r8) (:)     ]  ann. decreased frac. coverage of BET+BDT (0-1) on GC

        decomp_cpools_vr                    =>    col_cs%decomp_cpools_vr                       , & ! Input:  [real(r8) (:,:,:) ]  (gC/m3)  VR decomp. (litter, cwd, soil)
        totsomc                             =>    col_cs%totsomc                                , & ! Input:  [real(r8) (:)     ]  (gC/m2) total soil organic matter C
        leafcmax                            =>    veg_cs%leafcmax            , & ! Output: [real(r8) (:)     ]  (gC/m2) ann max leaf C
        leafc                               =>    veg_cs%leafc               , & ! Input:  [real(r8) (:)     ]  (gC/m2) leaf C
        leafc_storage                       =>    veg_cs%leafc_storage       , & ! Input:  [real(r8) (:)     ]  (gC/m2) leaf C storage
        leafc_xfer                          =>    veg_cs%leafc_xfer          , & ! Input:  [real(r8) (:)     ]  (gC/m2) leaf C transfer
        livestemc                           =>    veg_cs%livestemc           , & ! Input:  [real(r8) (:)     ]  (gC/m2) live stem C
        livestemc_storage                   =>    veg_cs%livestemc_storage   , & ! Input:  [real(r8) (:)     ]  (gC/m2) live stem C storage
        livestemc_xfer                      =>    veg_cs%livestemc_xfer      , & ! Input:  [real(r8) (:)     ]  (gC/m2) live stem C transfer
        deadstemc                           =>    veg_cs%deadstemc           , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead stem C
        deadstemc_storage                   =>    veg_cs%deadstemc_storage   , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead stem C storage
        deadstemc_xfer                      =>    veg_cs%deadstemc_xfer      , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead stem C transfer
        frootc                              =>    veg_cs%frootc              , & ! Input:  [real(r8) (:)     ]  (gC/m2) fine root C
        frootc_storage                      =>    veg_cs%frootc_storage      , & ! Input:  [real(r8) (:)     ]  (gC/m2) fine root C storage
        frootc_xfer                         =>    veg_cs%frootc_xfer         , & ! Input:  [real(r8) (:)     ]  (gC/m2) fine root C transfer
        livecrootc                          =>    veg_cs%livecrootc          , & ! Input:  [real(r8) (:)     ]  (gC/m2) live coarse root C
        livecrootc_storage                  =>    veg_cs%livecrootc_storage  , & ! Input:  [real(r8) (:)     ]  (gC/m2) live coarse root C storage
        livecrootc_xfer                     =>    veg_cs%livecrootc_xfer     , & ! Input:  [real(r8) (:)     ]  (gC/m2) live coarse root C transfer
        deadcrootc                          =>    veg_cs%deadcrootc          , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead coarse root C
        deadcrootc_storage                  =>    veg_cs%deadcrootc_storage  , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead coarse root C storage
        deadcrootc_xfer                     =>    veg_cs%deadcrootc_xfer     , & ! Input:  [real(r8) (:)     ]  (gC/m2) dead coarse root C transfer
        gresp_storage                       =>    veg_cs%gresp_storage       , & ! Input:  [real(r8) (:)     ]  (gC/m2) growth respiration storage
        gresp_xfer                          =>    veg_cs%gresp_xfer          , & ! Input:  [real(r8) (:)     ]  (gC/m2) growth respiration transfer
        cpool                               =>    veg_cs%cpool               , & ! Input:  [real(r8) (:)     ]  (gC/m2) C pool

        decomp_npools_vr                    =>    col_ns%decomp_npools_vr      , & ! Input:  [real(r8) (:,:,:) ]  (gC/m3)  VR decomp. (litter, cwd, soil)
        leafn                               =>    veg_ns%leafn               , & ! Input:  [real(r8) (:)     ]  (gN/m2) leaf N
        leafn_storage                       =>    veg_ns%leafn_storage       , & ! Input:  [real(r8) (:)     ]  (gN/m2) leaf N storage
        leafn_xfer                          =>    veg_ns%leafn_xfer          , & ! Input:  [real(r8) (:)     ]  (gN/m2) leaf N transfer
        livestemn                           =>    veg_ns%livestemn           , & ! Input:  [real(r8) (:)     ]  (gN/m2) live stem N
        livestemn_storage                   =>    veg_ns%livestemn_storage   , & ! Input:  [real(r8) (:)     ]  (gN/m2) live stem N storage
        livestemn_xfer                      =>    veg_ns%livestemn_xfer      , & ! Input:  [real(r8) (:)     ]  (gN/m2) live stem N transfer
        deadstemn                           =>    veg_ns%deadstemn           , & ! Input:  [real(r8) (:)     ]  (gN/m2) dead stem N
        deadstemn_storage                   =>    veg_ns%deadstemn_storage   , & ! Input:  [real(r8) (:)     ]  (gN/m2) dead stem N storage
        deadstemn_xfer                      =>    veg_ns%deadstemn_xfer      , & ! Input:  [real(r8) (:)     ]  (gN/m2) dead stem N transfer
        frootn                              =>    veg_ns%frootn              , & ! Input:  [real(r8) (:)     ]  (gN/m2) fine root N
        frootn_storage                      =>    veg_ns%frootn_storage      , & ! Input:  [real(r8) (:)     ]  (gN/m2) fine root N storage
        frootn_xfer                         =>    veg_ns%frootn_xfer         , & ! Input:  [real(r8) (:)     ]  (gN/m2) fine root N transfer
        livecrootn                          =>    veg_ns%livecrootn          , & ! Input:  [real(r8) (:)     ]  (gN/m2) live coarse root N
        livecrootn_storage                  =>    veg_ns%livecrootn_storage  , & ! Input:  [real(r8) (:)     ]  (gN/m2) live coarse root N storage
        livecrootn_xfer                     =>    veg_ns%livecrootn_xfer     , & ! Input:  [real(r8) (:)     ]  (gN/m2) live coarse root N transfer
        deadcrootn                          =>    veg_ns%deadcrootn          , & ! Input:  [real(r8) (:)     ]  (gN/m2) dead coarse root N
        deadcrootn_storage                  =>    veg_ns%deadcrootn_storage  , & ! Input:  [real(r8) (:)     ]  (gN/m2) dead coarse root N storage
        deadcrootn_xfer                     =>    veg_ns%deadcrootn_xfer     , & ! Input:  [real(r8) (:)     ]  (gN/m2) dead coarse root N transfer
        retransn                            =>    veg_ns%retransn            , & ! Input:  [real(r8) (:)     ]  (gN/m2) plant pool of retranslocated N
        npool                               =>    veg_ns%npool               , & ! Input:  [real(r8) (:)     ]  (gN/m2) plant pool of stored N
        ! add phosphorus state variables - X.YANG
        decomp_ppools_vr                    =>    col_ps%decomp_ppools_vr      , & ! Input:  [real(r8) (:,:,:) ]  (gP/m3)  VR decomp. (litter, cwd, soil)
        leafp                               =>    veg_ps%leafp               , & ! Input:  [real(r8) (:)     ]  (gP/m2) leaf P
        leafp_storage                       =>    veg_ps%leafp_storage       , & ! Input:  [real(r8) (:)     ]  (gP/m2) leaf P storage
        leafp_xfer                          =>    veg_ps%leafp_xfer          , & ! Input:  [real(r8) (:)     ]  (gP/m2) leaf P transfer
        livestemp                           =>    veg_ps%livestemp           , & ! Input:  [real(r8) (:)     ]  (gP/m2) live stem P
        livestemp_storage                   =>    veg_ps%livestemp_storage   , & ! Input:  [real(r8) (:)     ]  (gP/m2) live stem P storage
        livestemp_xfer                      =>    veg_ps%livestemp_xfer      , & ! Input:  [real(r8) (:)     ]  (gP/m2) live stem P transfer
        deadstemp                           =>    veg_ps%deadstemp           , & ! Input:  [real(r8) (:)     ]  (gP/m2) dead stem P
        deadstemp_storage                   =>    veg_ps%deadstemp_storage   , & ! Input:  [real(r8) (:)     ]  (gP/m2) dead stem P storage
        deadstemp_xfer                      =>    veg_ps%deadstemp_xfer      , & ! Input:  [real(r8) (:)     ]  (gP/m2) dead stem P transfer
        frootp                              =>    veg_ps%frootp              , & ! Input:  [real(r8) (:)     ]  (gP/m2) fine root P
        frootp_storage                      =>    veg_ps%frootp_storage      , & ! Input:  [real(r8) (:)     ]  (gP/m2) fine root P storage
        frootp_xfer                         =>    veg_ps%frootp_xfer         , & ! Input:  [real(r8) (:)     ]  (gP/m2) fine root P transfer
        livecrootp                          =>    veg_ps%livecrootp          , & ! Input:  [real(r8) (:)     ]  (gP/m2) live coarse root P
        livecrootp_storage                  =>    veg_ps%livecrootp_storage  , & ! Input:  [real(r8) (:)     ]  (gP/m2) live coarse root P storage
        livecrootp_xfer                     =>    veg_ps%livecrootp_xfer     , & ! Input:  [real(r8) (:)     ]  (gP/m2) live coarse root P transfer
        deadcrootp                          =>    veg_ps%deadcrootp          , & ! Input:  [real(r8) (:)     ]  (gP/m2) dead coarse root P
        deadcrootp_storage                  =>    veg_ps%deadcrootp_storage  , & ! Input:  [real(r8) (:)     ]  (gP/m2) dead coarse root P storage
        deadcrootp_xfer                     =>    veg_ps%deadcrootp_xfer     , & ! Input:  [real(r8) (:)     ]  (gP/m2) dead coarse root P transfer
        retransp                            =>    veg_ps%retransp            , & ! Input:  [real(r8) (:)     ]  (gP/m2) plant pool of retranslocated P
        ppool                               =>    veg_ps%ppool               , & ! Input:  [real(r8) (:)     ]  (gP/m2) plant pool of storage P

        fire_mortality_c_to_cwdc            =>    col_cf%fire_mortality_c_to_cwdc      , & ! Input:  [real(r8) (:,:)   ]  C flux fire mortality to CWD (gC/m3/s)
        somc_fire                           =>    col_cf%somc_fire                     , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) fire C emissions due to peat burning
        m_leafc_to_fire                     =>    veg_cf%m_leafc_to_fire               , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) fire C emis. from leafc
        m_leafc_storage_to_fire             =>    veg_cf%m_leafc_storage_to_fire       , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) fire C emis. from leafc_storage
        m_leafc_xfer_to_fire                =>    veg_cf%m_leafc_xfer_to_fire          , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) fire C emis. from leafc_xfer
        m_livestemc_to_fire                 =>    veg_cf%m_livestemc_to_fire           , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) fire C emis. from livestemc
        m_livestemc_storage_to_fire         =>    veg_cf%m_livestemc_storage_to_fire   , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. livestemc_storage
        m_livestemc_xfer_to_fire            =>    veg_cf%m_livestemc_xfer_to_fire      , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. livestemc_xfer
        m_deadstemc_to_fire                 =>    veg_cf%m_deadstemc_to_fire           , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. deadstemc_xfer
        m_deadstemc_storage_to_fire         =>    veg_cf%m_deadstemc_storage_to_fire   , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. deadstemc_storage
        m_deadstemc_xfer_to_fire            =>    veg_cf%m_deadstemc_xfer_to_fire      , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. deadstemc_xfer
        m_frootc_to_fire                    =>    veg_cf%m_frootc_to_fire              , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. frootc
        m_frootc_storage_to_fire            =>    veg_cf%m_frootc_storage_to_fire      , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. frootc_storage
        m_frootc_xfer_to_fire               =>    veg_cf%m_frootc_xfer_to_fire         , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. frootc_xfer
        m_livecrootc_to_fire                =>    veg_cf%m_livecrootc_to_fire          , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. livecrootc
        m_livecrootc_storage_to_fire        =>    veg_cf%m_livecrootc_storage_to_fire  , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. livecrootc_storage
        m_livecrootc_xfer_to_fire           =>    veg_cf%m_livecrootc_xfer_to_fire     , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. livecrootc_xfer
        m_deadcrootc_to_fire                =>    veg_cf%m_deadcrootc_to_fire          , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. deadcrootc
        m_deadcrootc_storage_to_fire        =>    veg_cf%m_deadcrootc_storage_to_fire  , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. deadcrootc_storage
        m_deadcrootc_xfer_to_fire           =>    veg_cf%m_deadcrootc_xfer_to_fire     , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. deadcrootc_xfer
        m_gresp_storage_to_fire             =>    veg_cf%m_gresp_storage_to_fire       , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. gresp_storage
        m_gresp_xfer_to_fire                =>    veg_cf%m_gresp_xfer_to_fire          , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. gresp_xfer
        m_cpool_to_fire                     =>    veg_cf%m_cpool_to_fire               , & ! Input:  [real(r8) (:)     ]  (gC/m2/s) C emis. cpool

        fire_mortality_n_to_cwdn            =>    col_nf%fire_mortality_n_to_cwdn     , & ! Input:  [real(r8) (:,:)   ]  N flux fire mortality to CWD (gN/m3/s)
        m_leafn_to_fire                     =>    veg_nf%m_leafn_to_fire              , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. leafn
        m_leafn_storage_to_fire             =>    veg_nf%m_leafn_storage_to_fire      , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. leafn_storage
        m_leafn_xfer_to_fire                =>    veg_nf%m_leafn_xfer_to_fire         , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. leafn_xfer
        m_livestemn_to_fire                 =>    veg_nf%m_livestemn_to_fire          , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. livestemn
        m_livestemn_storage_to_fire         =>    veg_nf%m_livestemn_storage_to_fire  , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. livestemn_s
        m_livestemn_xfer_to_fire            =>    veg_nf%m_livestemn_xfer_to_fire     , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. livestemn_xfer
        m_deadstemn_to_fire                 =>    veg_nf%m_deadstemn_to_fire          , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. deadstemn
        m_deadstemn_storage_to_fire         =>    veg_nf%m_deadstemn_storage_to_fire  , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. deadstemn_storage
        m_deadstemn_xfer_to_fire            =>    veg_nf%m_deadstemn_xfer_to_fire     , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. deadstemn_xfer
        m_frootn_to_fire                    =>    veg_nf%m_frootn_to_fire             , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. frootn
        m_frootn_storage_to_fire            =>    veg_nf%m_frootn_storage_to_fire     , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. frootn_storage
        m_frootn_xfer_to_fire               =>    veg_nf%m_frootn_xfer_to_fire        , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. frootn_xfer
        m_livecrootn_to_fire                =>    veg_nf%m_livecrootn_to_fire         , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. m_livecrootn_to_fire
        m_livecrootn_storage_to_fire        =>    veg_nf%m_livecrootn_storage_to_fire , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. livecrootn_storage
        m_livecrootn_xfer_to_fire           =>    veg_nf%m_livecrootn_xfer_to_fire    , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. livecrootn_xfer
        m_deadcrootn_to_fire                =>    veg_nf%m_deadcrootn_to_fire         , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. deadcrootn
        m_deadcrootn_storage_to_fire        =>    veg_nf%m_deadcrootn_storage_to_fire , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. deadcrootn_storage
        m_deadcrootn_xfer_to_fire           =>    veg_nf%m_deadcrootn_xfer_to_fire    , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. deadcrootn_xfer
        m_retransn_to_fire                  =>    veg_nf%m_retransn_to_fire           , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. retransn
        m_npool_to_fire                     =>    veg_nf%m_npool_to_fire              , & ! Input:  [real(r8) (:)     ]  (gN/m2/s) N emis. npooln


        ! add phosphorus fluxes with fire - these will be adding to
        ! -.XYANG
        fire_mortality_p_to_cwdp            =>    col_pf%fire_mortality_p_to_cwdp              , & ! Input:  [real(r8) (:,:)   ]  P flux fire mortality to CWD (gP/m3/s)
        m_leafp_to_fire                     =>    veg_pf%m_leafp_to_fire                     , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. leafp
        m_leafp_storage_to_fire             =>    veg_pf%m_leafp_storage_to_fire             , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. leafp_storage
        m_leafp_xfer_to_fire                =>    veg_pf%m_leafp_xfer_to_fire                , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. leafp_xfer
        m_livestemp_to_fire                 =>    veg_pf%m_livestemp_to_fire                 , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. livestemp
        m_livestemp_storage_to_fire         =>    veg_pf%m_livestemp_storage_to_fire         , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. livestemp_s
        m_livestemp_xfer_to_fire            =>    veg_pf%m_livestemp_xfer_to_fire            , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. livestemp_xfer
        m_deadstemp_to_fire                 =>    veg_pf%m_deadstemp_to_fire                 , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. deadstemp
        m_deadstemp_storage_to_fire         =>    veg_pf%m_deadstemp_storage_to_fire         , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. deadstemp_storage
        m_deadstemp_xfer_to_fire            =>    veg_pf%m_deadstemp_xfer_to_fire            , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. deadstemp_xfer
        m_frootp_to_fire                    =>    veg_pf%m_frootp_to_fire                    , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. frootp
        m_frootp_storage_to_fire            =>    veg_pf%m_frootp_storage_to_fire            , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. frootp_storage
        m_frootp_xfer_to_fire               =>    veg_pf%m_frootp_xfer_to_fire               , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. frootp_xfer
        m_livecrootp_to_fire                =>    veg_pf%m_livecrootp_to_fire                , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. m_livecrootp_to_fire
        m_livecrootp_storage_to_fire        =>    veg_pf%m_livecrootp_storage_to_fire        , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. livecrootp_storage
        m_livecrootp_xfer_to_fire           =>    veg_pf%m_livecrootp_xfer_to_fire           , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. livecrootp_xfer
        m_deadcrootp_to_fire                =>    veg_pf%m_deadcrootp_to_fire                , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. deadcrootp
        m_deadcrootp_storage_to_fire        =>    veg_pf%m_deadcrootp_storage_to_fire        , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. deadcrootp_storage
        m_deadcrootp_xfer_to_fire           =>    veg_pf%m_deadcrootp_xfer_to_fire           , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. deadcrootp_xfer
        m_retransp_to_fire                  =>    veg_pf%m_retransp_to_fire                  , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. retransp
        m_ppool_to_fire                     =>    veg_pf%m_ppool_to_fire                     , & ! Input:  [real(r8) (:)     ]  (gP/m2/s) P emis. ppool

        m_leafc_to_litter_fire              =>    veg_cf%m_leafc_to_litter_fire                , & ! Output: [real(r8) (:)     ]
        m_leafc_storage_to_litter_fire      =>    veg_cf%m_leafc_storage_to_litter_fire        , & ! Output: [real(r8) (:)     ]
        m_leafc_xfer_to_litter_fire         =>    veg_cf%m_leafc_xfer_to_litter_fire           , & ! Output: [real(r8) (:)     ]
        m_livestemc_to_litter_fire          =>    veg_cf%m_livestemc_to_litter_fire            , & ! Output: [real(r8) (:)     ]
        m_livestemc_storage_to_litter_fire  =>    veg_cf%m_livestemc_storage_to_litter_fire    , & ! Output: [real(r8) (:)     ]
        m_livestemc_xfer_to_litter_fire     =>    veg_cf%m_livestemc_xfer_to_litter_fire       , & ! Output: [real(r8) (:)     ]
        m_livestemc_to_deadstemc_fire       =>    veg_cf%m_livestemc_to_deadstemc_fire         , & ! Output: [real(r8) (:)     ]
        m_deadstemc_to_litter_fire          =>    veg_cf%m_deadstemc_to_litter_fire            , & ! Output: [real(r8) (:)     ]
        m_deadstemc_storage_to_litter_fire  =>    veg_cf%m_deadstemc_storage_to_litter_fire    , & ! Output: [real(r8) (:)     ]
        m_deadstemc_xfer_to_litter_fire     =>    veg_cf%m_deadstemc_xfer_to_litter_fire       , & ! Output: [real(r8) (:)     ]
        m_frootc_to_litter_fire             =>    veg_cf%m_frootc_to_litter_fire               , & ! Output: [real(r8) (:)     ]
        m_frootc_storage_to_litter_fire     =>    veg_cf%m_frootc_storage_to_litter_fire       , & ! Output: [real(r8) (:)     ]
        m_frootc_xfer_to_litter_fire        =>    veg_cf%m_frootc_xfer_to_litter_fire          , & ! Output: [real(r8) (:)     ]
        m_livecrootc_to_litter_fire         =>    veg_cf%m_livecrootc_to_litter_fire           , & ! Output: [real(r8) (:)     ]
        m_livecrootc_storage_to_litter_fire =>    veg_cf%m_livecrootc_storage_to_litter_fire   , & ! Output: [real(r8) (:)     ]
        m_livecrootc_xfer_to_litter_fire    =>    veg_cf%m_livecrootc_xfer_to_litter_fire      , & ! Output: [real(r8) (:)     ]
        m_livecrootc_to_deadcrootc_fire     =>    veg_cf%m_livecrootc_to_deadcrootc_fire       , & ! Output: [real(r8) (:)     ]
        m_deadcrootc_to_litter_fire         =>    veg_cf%m_deadcrootc_to_litter_fire           , & ! Output: [real(r8) (:)     ]
        m_deadcrootc_storage_to_litter_fire =>    veg_cf%m_deadcrootc_storage_to_litter_fire   , & ! Output: [real(r8) (:)     ]
        m_deadcrootc_xfer_to_litter_fire    =>    veg_cf%m_deadcrootc_xfer_to_litter_fire      , & ! Output: [real(r8) (:)     ]
        m_gresp_storage_to_litter_fire      =>    veg_cf%m_gresp_storage_to_litter_fire        , & ! Output: [real(r8) (:)     ]
        m_gresp_xfer_to_litter_fire         =>    veg_cf%m_gresp_xfer_to_litter_fire           , & ! Output: [real(r8) (:)     ]
        m_cpool_to_litter_fire              =>    veg_cf%m_cpool_to_litter_fire                , & ! Output: [real(r8) (:)     ]
        m_decomp_cpools_to_fire_vr          =>    col_cf%m_decomp_cpools_to_fire_vr , & ! Output: [real(r8) (:,:,:) ]  (gC/m3/s) VR decomp. C fire loss
        m_c_to_litr_met_fire                =>    col_cf%m_c_to_litr_met_fire       , & ! Output: [real(r8) (:,:)   ]
        m_c_to_litr_cel_fire                =>    col_cf%m_c_to_litr_cel_fire       , & ! Output: [real(r8) (:,:)   ]
        m_c_to_litr_lig_fire                =>    col_cf%m_c_to_litr_lig_fire       , & ! Output: [real(r8) (:,:)   ]
        m_leafn_to_litter_fire              =>    veg_nf%m_leafn_to_litter_fire,&
        m_leafn_storage_to_litter_fire      =>    veg_nf%m_leafn_storage_to_litter_fire,&
        m_leafn_xfer_to_litter_fire         =>    veg_nf%m_leafn_xfer_to_litter_fire,&
        m_livestemn_to_litter_fire          =>    veg_nf%m_livestemn_to_litter_fire,&
        m_livestemn_storage_to_litter_fire  =>    veg_nf%m_livestemn_storage_to_litter_fire,&
        m_livestemn_xfer_to_litter_fire     =>    veg_nf%m_livestemn_xfer_to_litter_fire,&
        m_livestemn_to_deadstemn_fire       =>    veg_nf%m_livestemn_to_deadstemn_fire,&
        m_deadstemn_to_litter_fire          =>    veg_nf%m_deadstemn_to_litter_fire,&
        m_deadstemn_storage_to_litter_fire  =>    veg_nf%m_deadstemn_storage_to_litter_fire,&
        m_deadstemn_xfer_to_litter_fire     =>    veg_nf%m_deadstemn_xfer_to_litter_fire,&
        m_frootn_to_litter_fire             =>    veg_nf%m_frootn_to_litter_fire,&
        m_frootn_storage_to_litter_fire     =>    veg_nf%m_frootn_storage_to_litter_fire,&
        m_frootn_xfer_to_litter_fire        =>    veg_nf%m_frootn_xfer_to_litter_fire ,&
        m_livecrootn_to_litter_fire         =>    veg_nf%m_livecrootn_to_litter_fire         ,&
        m_livecrootn_storage_to_litter_fire =>    veg_nf%m_livecrootn_storage_to_litter_fire ,&
        m_livecrootn_xfer_to_litter_fire    =>    veg_nf%m_livecrootn_xfer_to_litter_fire    ,&
        m_livecrootn_to_deadcrootn_fire     =>    veg_nf%m_livecrootn_to_deadcrootn_fire     ,&
        m_deadcrootn_to_litter_fire         =>    veg_nf%m_deadcrootn_to_litter_fire         ,&
        m_deadcrootn_storage_to_litter_fire =>    veg_nf%m_deadcrootn_storage_to_litter_fire,&
        m_deadcrootn_xfer_to_litter_fire    =>    veg_nf%m_deadcrootn_xfer_to_litter_fire    ,&
        m_retransn_to_litter_fire           =>    veg_nf%m_retransn_to_litter_fire           ,&
        m_npool_to_litter_fire              =>    veg_nf%m_npool_to_litter_fire              ,&
        m_decomp_npools_to_fire_vr          =>    col_nf%m_decomp_npools_to_fire_vr       ,&
        m_n_to_litr_met_fire                =>    col_nf%m_n_to_litr_met_fire                ,&
        m_n_to_litr_cel_fire                =>    col_nf%m_n_to_litr_cel_fire                ,&
        m_n_to_litr_lig_fire                =>    col_nf%m_n_to_litr_lig_fire                ,&
        m_leafp_to_litter_fire              =>    veg_pf%m_leafp_to_litter_fire ,&
        m_leafp_storage_to_litter_fire      =>    veg_pf%m_leafp_storage_to_litter_fire ,&
        m_leafp_xfer_to_litter_fire         =>    veg_pf%m_leafp_xfer_to_litter_fire ,&
        m_livestemp_to_litter_fire          =>    veg_pf%m_livestemp_to_litter_fire ,&
        m_livestemp_storage_to_litter_fire  =>    veg_pf%m_livestemp_storage_to_litter_fire ,&
        m_livestemp_xfer_to_litter_fire     =>    veg_pf%m_livestemp_xfer_to_litter_fire ,&
        m_livestemp_to_deadstemp_fire       =>    veg_pf%m_livestemp_to_deadstemp_fire ,&
        m_deadstemp_to_litter_fire          =>    veg_pf%m_deadstemp_to_litter_fire ,&
        m_deadstemp_storage_to_litter_fire  =>    veg_pf%m_deadstemp_storage_to_litter_fire ,&
        m_deadstemp_xfer_to_litter_fire     =>    veg_pf%m_deadstemp_xfer_to_litter_fire ,&
        m_frootp_to_litter_fire             =>    veg_pf%m_frootp_to_litter_fire ,&
        m_frootp_storage_to_litter_fire     =>    veg_pf%m_frootp_storage_to_litter_fire ,&
        m_frootp_xfer_to_litter_fire        =>    veg_pf%m_frootp_xfer_to_litter_fire ,&
        m_livecrootp_to_litter_fire         =>    veg_pf%m_livecrootp_to_litter_fire ,&
        m_livecrootp_storage_to_litter_fire =>    veg_pf%m_livecrootp_storage_to_litter_fire ,&
        m_livecrootp_xfer_to_litter_fire    =>    veg_pf%m_livecrootp_xfer_to_litter_fire ,&
        m_livecrootp_to_deadcrootp_fire     =>    veg_pf%m_livecrootp_to_deadcrootp_fire ,&
        m_deadcrootp_to_litter_fire         =>    veg_pf%m_deadcrootp_to_litter_fire ,&
        m_deadcrootp_storage_to_litter_fire =>    veg_pf%m_deadcrootp_storage_to_litter_fire ,&
        m_deadcrootp_xfer_to_litter_fire    =>    veg_pf%m_deadcrootp_xfer_to_litter_fire ,&
        m_retransp_to_litter_fire           =>    veg_pf%m_retransp_to_litter_fire ,&
        m_ppool_to_litter_fire              =>    veg_pf%m_ppool_to_litter_fire ,&
        m_decomp_ppools_to_fire_vr          =>    col_pf%m_decomp_ppools_to_fire_vr ,&
        m_p_to_litr_met_fire                =>    col_pf%m_p_to_litr_met_fire ,&
        m_p_to_litr_cel_fire                =>    col_pf%m_p_to_litr_cel_fire ,&
        m_p_to_litr_lig_fire                =>    col_pf%m_p_to_litr_lig_fire &
        )


     transient_landcover = run_has_transient_landcover()

     ! Get model step size
     dt = dtime_mod        ! time step variable (s)
     dayspyr = dayspyr_mod ! days per year
     kyr = year_curr   ; kmo   = mon_curr;
     kda = day_curr    ; mcsec = secs_curr;
     ! calculate burned area fraction per sec
     !
     ! patch loop
     !
     m_veg = 1.0_r8
     if (spinup_state == 1) m_veg = spinup_mortality_factor

     do fp = 1,num_soilp
        p = filter_soilp(fp)
        c = veg_pp%column(p)

        itype = veg_pp%itype(p)
        if( (crop(veg_pp%itype(p)) == 0 .and. .not. iscft(veg_pp%itype(p))) .and. &
            cropf_col(c) < 1.0_r8)then
           ! For non-crop (bare-soil and natural vegetation)
           if (transient_landcover) then    !true when landuse data is used
              f = (fbac(c)-baf_crop(c))/(1.0_r8-cropf_col(c))
           else
              f = (farea_burned(c)-baf_crop(c))/(1.0_r8-cropf_col(c))
           end if
        else
           ! For crops
           if(cropf_col(c) > 0._r8)then
             f = baf_crop(c) /cropf_col(c)
           else
             f = 0._r8
           end if
        end if

        ! apply this rate to the pft state variables to get flux rates
        ! biomass burning
        ! carbon fluxes

        cc_other_sc = cc_other(itype)

        m_leafc_to_fire(p)               =  leafc(p)              * f * cc_leaf(itype)
        m_leafc_storage_to_fire(p)       =  leafc_storage(p)      * f * cc_other_sc
        m_leafc_xfer_to_fire(p)          =  leafc_xfer(p)         * f * cc_other_sc
        m_livestemc_to_fire(p)           =  livestemc(p)          * f * cc_lstem(itype)
        m_livestemc_storage_to_fire(p)   =  livestemc_storage(p)  * f * cc_other_sc
        m_livestemc_xfer_to_fire(p)      =  livestemc_xfer(p)     * f * cc_other_sc
        m_deadstemc_to_fire(p)           =  deadstemc(p)          * m_veg * f * cc_dstem(itype)
        m_deadstemc_storage_to_fire(p)   =  deadstemc_storage(p)  * f * cc_other_sc
        m_deadstemc_xfer_to_fire(p)      =  deadstemc_xfer(p)     * f * cc_other_sc
        m_frootc_to_fire(p)              =  frootc(p)             * f * 0._r8
        m_frootc_storage_to_fire(p)      =  frootc_storage(p)     * f * cc_other_sc
        m_frootc_xfer_to_fire(p)         =  frootc_xfer(p)        * f * cc_other_sc
        m_livecrootc_to_fire(p)          =  livecrootc(p)         * f * 0._r8
        m_livecrootc_storage_to_fire(p)  =  livecrootc_storage(p) * f * cc_other_sc
        m_livecrootc_xfer_to_fire(p)     =  livecrootc_xfer(p)    * f * cc_other_sc
        m_deadcrootc_to_fire(p)          =  deadcrootc(p)         * m_veg * f * 0._r8
        m_deadcrootc_storage_to_fire(p)  =  deadcrootc_storage(p) * f*  cc_other_sc
        m_deadcrootc_xfer_to_fire(p)     =  deadcrootc_xfer(p)    * f * cc_other_sc
        m_gresp_storage_to_fire(p)       =  gresp_storage(p)      * f * cc_other_sc
        m_gresp_xfer_to_fire(p)          =  gresp_xfer(p)         * f * cc_other_sc
        m_cpool_to_fire(p)               =  cpool(p)              * f * cc_other_sc

        ! nitrogen fluxes
        m_leafn_to_fire(p)               =  leafn(p)              * f * cc_leaf(itype)
        m_leafn_storage_to_fire(p)       =  leafn_storage(p)      * f * cc_other_sc
        m_leafn_xfer_to_fire(p)          =  leafn_xfer(p)         * f * cc_other_sc
        m_livestemn_to_fire(p)           =  livestemn(p)          * f * cc_lstem(itype)
        m_livestemn_storage_to_fire(p)   =  livestemn_storage(p)  * f * cc_other_sc
        m_livestemn_xfer_to_fire(p)      =  livestemn_xfer(p)     * f * cc_other_sc
        m_deadstemn_to_fire(p)           =  deadstemn(p)          * m_veg * f * cc_dstem(itype)
        m_deadstemn_storage_to_fire(p)   =  deadstemn_storage(p)  * f * cc_other_sc
        m_deadstemn_xfer_to_fire(p)      =  deadstemn_xfer(p)     * f * cc_other_sc
        m_frootn_to_fire(p)              =  frootn(p)             * f * 0._r8
        m_frootn_storage_to_fire(p)      =  frootn_storage(p)     * f * cc_other_sc
        m_frootn_xfer_to_fire(p)         =  frootn_xfer(p)        * f * cc_other_sc
        m_livecrootn_to_fire(p)          =  livecrootn(p)         * f * 0._r8
        m_livecrootn_storage_to_fire(p)  =  livecrootn_storage(p) * f * cc_other_sc
        m_livecrootn_xfer_to_fire(p)     =  livecrootn_xfer(p)    * f * cc_other_sc
        m_deadcrootn_to_fire(p)          =  deadcrootn(p)         * m_veg * f * 0._r8
        m_deadcrootn_xfer_to_fire(p)     =  deadcrootn_xfer(p)    * f * cc_other_sc
        m_deadcrootn_storage_to_fire(p)  =  deadcrootn_storage(p) * f * cc_other_sc
        m_retransn_to_fire(p)            =  retransn(p)           * f * cc_other_sc
        m_npool_to_fire(p)               =  npool(p)              * f * cc_other_sc

        ! phosphorus fluxes
        m_leafp_to_fire(p)               =  leafp(p)              * f * cc_leaf(itype)
        m_leafp_storage_to_fire(p)       =  leafp_storage(p)      * f * cc_other_sc
        m_leafp_xfer_to_fire(p)          =  leafp_xfer(p)         * f * cc_other_sc
        m_livestemp_to_fire(p)           =  livestemp(p)          * f * cc_lstem(itype)
        m_livestemp_storage_to_fire(p)   =  livestemp_storage(p)  * f * cc_other_sc
        m_livestemp_xfer_to_fire(p)      =  livestemp_xfer(p)     * f * cc_other_sc
        !m_deadstemp_to_fire(p)           =  deadstemp(p)          * m_veg * f * cc_dstem(itype)
        m_deadstemp_to_fire(p)           =  deadstemp(p)          * f * cc_dstem(itype)
        m_deadstemp_storage_to_fire(p)   =  deadstemp_storage(p)  * f * cc_other_sc
        m_deadstemp_xfer_to_fire(p)      =  deadstemp_xfer(p)     * f * cc_other_sc
        m_frootp_to_fire(p)              =  frootp(p)             * f * 0._r8
        m_frootp_storage_to_fire(p)      =  frootp_storage(p)     * f * cc_other_sc
        m_frootp_xfer_to_fire(p)         =  frootp_xfer(p)        * f * cc_other_sc
        m_livecrootp_to_fire(p)          =  livecrootp(p)         * f * 0._r8
        m_livecrootp_storage_to_fire(p)  =  livecrootp_storage(p) * f * cc_other_sc
        m_livecrootp_xfer_to_fire(p)     =  livecrootp_xfer(p)    * f * cc_other_sc
        m_deadcrootp_to_fire(p)          =  deadcrootp(p)         * m_veg * f * 0._r8
        m_deadcrootp_xfer_to_fire(p)     =  deadcrootp_xfer(p)    * f * cc_other_sc
        m_deadcrootp_storage_to_fire(p)  =  deadcrootp_storage(p) * f * cc_other_sc
        m_retransp_to_fire(p)            =  retransp(p)           * f * cc_other_sc
        m_ppool_to_fire(p)               =  ppool(p)              * f * cc_other_sc


        ! mortality due to fire
        ! carbon pools
        m_leafc_to_litter_fire(p)                   =  leafc(p) * f * &
             (1._r8 - cc_leaf(itype)) * &
             fm_leaf(itype)
        m_leafc_storage_to_litter_fire(p)           =  leafc_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_leafc_xfer_to_litter_fire(p)              =  leafc_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemc_to_litter_fire(p)               =  livestemc(p) * f * &
             (1._r8 - cc_lstem(itype)) * &
             fm_droot(itype)
        m_livestemc_storage_to_litter_fire(p)       =  livestemc_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemc_xfer_to_litter_fire(p)          =  livestemc_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemc_to_deadstemc_fire(p)            =  livestemc(p) * f * &
             (1._r8 - cc_lstem(itype)) * &
             (fm_lstem(itype)-fm_droot(itype))
        m_deadstemc_to_litter_fire(p)               =  deadstemc(p) * m_veg * f * &
             (1._r8 - cc_dstem(itype)) * &
             fm_droot(itype)
        m_deadstemc_storage_to_litter_fire(p)       =  deadstemc_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_deadstemc_xfer_to_litter_fire(p)          =  deadstemc_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_frootc_to_litter_fire(p)                  =  frootc(p)             * f * &
             fm_root(itype)
        m_frootc_storage_to_litter_fire(p)          =  frootc_storage(p)     * f * &
             fm_other(itype)
        m_frootc_xfer_to_litter_fire(p)             =  frootc_xfer(p)        * f * &
             fm_other(itype)
        m_livecrootc_to_litter_fire(p)              =  livecrootc(p)         * f * &
             fm_droot(itype)
        m_livecrootc_storage_to_litter_fire(p)      =  livecrootc_storage(p) * f * &
             fm_other(itype)
        m_livecrootc_xfer_to_litter_fire(p)         =  livecrootc_xfer(p)    * f * &
             fm_other(itype)
        m_livecrootc_to_deadcrootc_fire(p)          =  livecrootc(p)         * f * &
             (fm_lroot(itype)-fm_droot(itype))
        m_deadcrootc_to_litter_fire(p)              =  deadcrootc(p)   * m_veg * f * &
             fm_droot(itype)
        m_deadcrootc_storage_to_litter_fire(p)      =  deadcrootc_storage(p) * f * &
             fm_other(itype)
        m_deadcrootc_xfer_to_litter_fire(p)         =  deadcrootc_xfer(p)    * f * &
             fm_other(itype)
        m_gresp_storage_to_litter_fire(p)           =  gresp_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_gresp_xfer_to_litter_fire(p)              =  gresp_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_cpool_to_litter_fire(p)                   =  cpool(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)

        ! nitrogen pools
        m_leafn_to_litter_fire(p)                  =  leafn(p) * f * &
             (1._r8 - cc_leaf(itype)) * &
             fm_leaf(itype)
        m_leafn_storage_to_litter_fire(p)          =  leafn_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_leafn_xfer_to_litter_fire(p)             =  leafn_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemn_to_litter_fire(p)              =  livestemn(p) * f * &
             (1._r8 - cc_lstem(itype)) * &
             fm_droot(itype)
        m_livestemn_storage_to_litter_fire(p)      =  livestemn_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemn_xfer_to_litter_fire(p)         =  livestemn_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemn_to_deadstemn_fire(p)           =  livestemn(p) * f * &
             (1._r8 - cc_lstem(itype)) * &
             (fm_lstem(itype)-fm_droot(itype))
        m_frootn_to_litter_fire(p)                 =  frootn(p)             * f * &
             fm_root(itype)
        m_deadstemn_to_litter_fire(p)              =  deadstemn(p) * m_veg * f *  &
             (1._r8 - cc_dstem(itype)) * &
             fm_droot(itype)
        m_deadstemn_storage_to_litter_fire(p)       =  deadstemn_storage(p) * f *  &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_deadstemn_xfer_to_litter_fire(p)          =  deadstemn_xfer(p) * f *  &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_frootn_storage_to_litter_fire(p)         =  frootn_storage(p)     * f * &
             fm_other(itype)
        m_frootn_xfer_to_litter_fire(p)            =  frootn_xfer(p)        * f * &
             fm_other(itype)
        m_livecrootn_to_litter_fire(p)             =  livecrootn(p)         * f * &
             fm_droot(itype)
        m_livecrootn_storage_to_litter_fire(p)     =  livecrootn_storage(p) * f * &
             fm_other(itype)
        m_livecrootn_xfer_to_litter_fire(p)        =  livecrootn_xfer(p)    * f * &
             fm_other(itype)
        m_livecrootn_to_deadcrootn_fire(p)         =  livecrootn(p)         * f * &
             (fm_lroot(itype)-fm_droot(itype))
        m_deadcrootn_to_litter_fire(p)             =  deadcrootn(p)    * m_veg * f * &
             fm_droot(itype)
        m_deadcrootn_storage_to_litter_fire(p)     =  deadcrootn_storage(p) * f * &
             fm_other(itype)
        m_deadcrootn_xfer_to_litter_fire(p)        =  deadcrootn_xfer(p)    * f * &
             fm_other(itype)
        m_retransn_to_litter_fire(p)               =  retransn(p)           * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_npool_to_litter_fire(p)                  =  npool(p)              * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)

        ! phosphorus fluxes
        m_leafp_to_litter_fire(p)                  =  leafp(p) * f * &
             (1._r8 - cc_leaf(itype)) * &
             fm_leaf(itype)
        m_leafp_storage_to_litter_fire(p)          =  leafp_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_leafp_xfer_to_litter_fire(p)             =  leafp_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemp_to_litter_fire(p)              =  livestemp(p) * f * &
             (1._r8 - cc_lstem(itype)) * &
             fm_droot(itype)
        m_livestemp_storage_to_litter_fire(p)      =  livestemp_storage(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemp_xfer_to_litter_fire(p)         =  livestemp_xfer(p) * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_livestemp_to_deadstemp_fire(p)           =  livestemp(p) * f * &
             (1._r8 - cc_lstem(itype)) * &
             (fm_lstem(itype)-fm_droot(itype))
        m_frootp_to_litter_fire(p)                 =  frootp(p)             * f * &
             fm_root(itype)
        m_deadstemp_to_litter_fire(p)               =  deadstemp(p) * m_veg * f *  &
             (1._r8 - cc_dstem(itype)) * &
             fm_droot(itype)
        m_deadstemp_storage_to_litter_fire(p)       =  deadstemp_storage(p) * f *  &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_deadstemp_xfer_to_litter_fire(p)          =  deadstemp_xfer(p) * f *  &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_frootp_storage_to_litter_fire(p)         =  frootp_storage(p)     * f * &
             fm_other(itype)
        m_frootp_xfer_to_litter_fire(p)            =  frootp_xfer(p)        * f * &
             fm_other(itype)
        m_livecrootp_to_litter_fire(p)             =  livecrootp(p)         * f * &
             fm_droot(itype)
        m_livecrootp_storage_to_litter_fire(p)     =  livecrootp_storage(p) * f * &
             fm_other(itype)
        m_livecrootp_xfer_to_litter_fire(p)        =  livecrootp_xfer(p)    * f * &
             fm_other(itype)
        m_livecrootp_to_deadcrootp_fire(p)         =  livecrootp(p)         * f * &
             (fm_lroot(itype)-fm_droot(itype))
        m_deadcrootp_to_litter_fire(p)             =  deadcrootp(p)         * f * &
             fm_droot(itype) ! * m_veg
        m_deadcrootp_storage_to_litter_fire(p)     =  deadcrootp_storage(p) * f * &
             fm_other(itype)
        m_deadcrootp_xfer_to_litter_fire(p)        =  deadcrootp_xfer(p)    * f * &
             fm_other(itype)
        m_retransp_to_litter_fire(p)               =  retransp(p)           * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)
        m_ppool_to_litter_fire(p)                  =  ppool(p)              * f * &
             (1._r8 - cc_other_sc) * &
             fm_other(itype)

     end do  ! end of patches loop

     ! fire-induced transfer of carbon and nitrogen pools to litter and cwd
     ! add phosphorus transfer fluxes -X.YANG
     do fp = 1,num_soilp
       p = filter_soilp(fp)
       c = veg_pp%column(p)
       wt_col = veg_pp%wtcol(p)
       itype = veg_pp%itype(p)

       do j = 1,nlevdecomp
         lprof_pj   = leaf_prof(p,j)
         fr_prof_pj = froot_prof(p,j)
         cr_prof_pj = croot_prof(p,j)
         st_prof_pj = stem_prof(p,j)


         fire_mortality_c_to_cwdc(c,j) = fire_mortality_c_to_cwdc(c,j) + &
              m_deadstemc_to_litter_fire(p) * wt_col * st_prof_pj
         fire_mortality_c_to_cwdc(c,j) = fire_mortality_c_to_cwdc(c,j) + &
              m_deadcrootc_to_litter_fire(p) * wt_col * cr_prof_pj
         fire_mortality_n_to_cwdn(c,j) = fire_mortality_n_to_cwdn(c,j) + &
              m_deadstemn_to_litter_fire(p) * wt_col * st_prof_pj
         fire_mortality_n_to_cwdn(c,j) = fire_mortality_n_to_cwdn(c,j) + &
              m_deadcrootn_to_litter_fire(p) * wt_col * cr_prof_pj
         ! add phosphorus
         fire_mortality_p_to_cwdp(c,j) = fire_mortality_p_to_cwdp(c,j) + &
              m_deadstemp_to_litter_fire(p) * wt_col * st_prof_pj
         fire_mortality_p_to_cwdp(c,j) = fire_mortality_p_to_cwdp(c,j) + &
              m_deadcrootp_to_litter_fire(p) * wt_col * cr_prof_pj


         fire_mortality_c_to_cwdc(c,j) = fire_mortality_c_to_cwdc(c,j) + &
              m_livestemc_to_litter_fire(p) * wt_col * st_prof_pj
         fire_mortality_c_to_cwdc(c,j) = fire_mortality_c_to_cwdc(c,j) + &
              m_livecrootc_to_litter_fire(p) * wt_col * cr_prof_pj
         fire_mortality_n_to_cwdn(c,j) = fire_mortality_n_to_cwdn(c,j) + &
              m_livestemn_to_litter_fire(p) * wt_col * st_prof_pj
         fire_mortality_n_to_cwdn(c,j) = fire_mortality_n_to_cwdn(c,j) + &
              m_livecrootn_to_litter_fire(p) * wt_col * cr_prof_pj
         ! add phosphorus
         fire_mortality_p_to_cwdp(c,j) = fire_mortality_p_to_cwdp(c,j) + &
              m_livestemp_to_litter_fire(p) * wt_col * st_prof_pj
         fire_mortality_p_to_cwdp(c,j) = fire_mortality_p_to_cwdp(c,j) + &
              m_livecrootp_to_litter_fire(p) * wt_col * cr_prof_pj


          m_c_to_litr_met_fire(c,j)=m_c_to_litr_met_fire(c,j) + &
               ((m_leafc_to_litter_fire(p)*lf_flab(itype) &
               +m_leafc_storage_to_litter_fire(p) + &
               m_leafc_xfer_to_litter_fire(p) + m_cpool_to_litter_fire(p) + &
               m_gresp_storage_to_litter_fire(p) &
               +m_gresp_xfer_to_litter_fire(p))*lprof_pj + &
               (m_frootc_to_litter_fire(p)*fr_flab(itype) &
               +m_frootc_storage_to_litter_fire(p) + &
               m_frootc_xfer_to_litter_fire(p))*fr_prof_pj &
               +(m_livestemc_storage_to_litter_fire(p) + &
               m_livestemc_xfer_to_litter_fire(p) &
               +m_deadstemc_storage_to_litter_fire(p) + &
               m_deadstemc_xfer_to_litter_fire(p))* st_prof_pj&
               +(m_livecrootc_storage_to_litter_fire(p) + &
               m_livecrootc_xfer_to_litter_fire(p) &
               +m_deadcrootc_storage_to_litter_fire(p) + &
               m_deadcrootc_xfer_to_litter_fire(p))* cr_prof_pj)* wt_col

       m_c_to_litr_cel_fire(c,j)=m_c_to_litr_cel_fire(c,j) + &
            (m_leafc_to_litter_fire(p)*lf_fcel(itype)*lprof_pj + &
            m_frootc_to_litter_fire(p)*fr_fcel(itype)*fr_prof_pj)* wt_col
       m_c_to_litr_lig_fire(c,j)=m_c_to_litr_lig_fire(c,j) + &
            (m_leafc_to_litter_fire(p)*lf_flig(itype)*lprof_pj + &
            m_frootc_to_litter_fire(p)*fr_flig(itype)*fr_prof_pj)* wt_col

       m_n_to_litr_met_fire(c,j)=m_n_to_litr_met_fire(c,j) + &
            ((m_leafn_to_litter_fire(p)*lf_flab(itype) &
            +m_leafn_storage_to_litter_fire(p) + m_npool_to_litter_fire(p) + &
            m_leafn_xfer_to_litter_fire(p)+m_retransn_to_litter_fire(p)) &
            *lprof_pj +(m_frootn_to_litter_fire(p)*fr_flab(itype) &
            +m_frootn_storage_to_litter_fire(p) + &
            m_frootn_xfer_to_litter_fire(p))*fr_prof_pj &
            +(m_livestemn_storage_to_litter_fire(p) + &
            m_livestemn_xfer_to_litter_fire(p) &
            +m_deadstemn_storage_to_litter_fire(p) + &
            m_deadstemn_xfer_to_litter_fire(p))* st_prof_pj&
            +(m_livecrootn_storage_to_litter_fire(p) + &
            m_livecrootn_xfer_to_litter_fire(p) &
            +m_deadcrootn_storage_to_litter_fire(p) + &
            m_deadcrootn_xfer_to_litter_fire(p))* cr_prof_pj)* wt_col
       m_n_to_litr_cel_fire(c,j)=m_n_to_litr_cel_fire(c,j) + &
            (m_leafn_to_litter_fire(p)*lf_fcel(itype)*lprof_pj + &
            m_frootn_to_litter_fire(p)*fr_fcel(itype)*fr_prof_pj)* wt_col

        m_n_to_litr_lig_fire(c,j)=m_n_to_litr_lig_fire(c,j) + &
             (m_leafn_to_litter_fire(p)*lf_flig(itype)*lprof_pj + &
             m_frootn_to_litter_fire(p)*fr_flig(itype)*fr_prof_pj)* wt_col

         ! add phosphorus
         m_p_to_litr_met_fire(c,j)=m_p_to_litr_met_fire(c,j) + &
              ((m_leafp_to_litter_fire(p)*lf_flab(itype) &
              +m_leafp_storage_to_litter_fire(p) + m_ppool_to_litter_fire(p) + &
              m_leafp_xfer_to_litter_fire(p)+m_retransp_to_litter_fire(p)) &
              *lprof_pj +(m_frootp_to_litter_fire(p)*fr_flab(itype) &
              +m_frootp_storage_to_litter_fire(p) + &
              m_frootp_xfer_to_litter_fire(p))*fr_prof_pj &
              +(m_livestemp_storage_to_litter_fire(p) + &
              m_livestemp_xfer_to_litter_fire(p) &
              +m_deadstemp_storage_to_litter_fire(p) + &
              m_deadstemp_xfer_to_litter_fire(p))* st_prof_pj&
              +(m_livecrootp_storage_to_litter_fire(p) + &
              m_livecrootp_xfer_to_litter_fire(p) &
              +m_deadcrootp_storage_to_litter_fire(p) + &
              m_deadcrootp_xfer_to_litter_fire(p))* cr_prof_pj)* wt_col
         m_p_to_litr_cel_fire(c,j)=m_p_to_litr_cel_fire(c,j) + &
              (m_leafp_to_litter_fire(p)*lf_fcel(itype)*lprof_pj + &
              m_frootp_to_litter_fire(p)*fr_fcel(itype)*fr_prof_pj)* wt_col
         m_p_to_litr_lig_fire(c,j)=m_p_to_litr_lig_fire(c,j) + &
              (m_leafp_to_litter_fire(p)*lf_flig(itype)*lprof_pj + &
              m_frootp_to_litter_fire(p)*fr_flig(itype)*fr_prof_pj)* wt_col

        end do
     end do
     !
     ! vertically-resolved decomposing C/N fire loss
     ! column loop
     ! add phosphorus
     do fc = 1,num_soilc
        c = filter_soilc(fc)

        baf_crop_sc = baf_crop(c)
        f = farea_burned(c)

        ! change CC for litter from 0.4_r8 to 0.5_r8 and CC for CWD from 0.2_r8
        ! to 0.25_r8 according to Li et al.(2014)
        do j = 1, nlevdecomp
           ! carbon fluxes
           do l = 1, ndecomp_pools
              m_decomp_cpools_to_fire_vr(c,j,l) = 0._r8 
              if ( is_litter(l) ) then
                 m_decomp_cpools_to_fire_vr(c,j,l) = decomp_cpools_vr(c,j,l) * f * 0.5_r8
              end if
              if ( is_cwd(l) ) then
                 m_decomp_cpools_to_fire_vr(c,j,l) = decomp_cpools_vr(c,j,l) * &
                      (f-baf_crop_sc) * 0.25_r8

                 if (spinup_state == 1) then
                   m_decomp_cpools_to_fire_vr(c,j,l) = m_decomp_cpools_to_fire_vr(c,j,l) * &
                     decomp_cascade_con%spinup_factor(l)
                   if (kyr >= 40) m_decomp_cpools_to_fire_vr(c,j,l) = &
                     m_decomp_cpools_to_fire_vr(c,j,l) / cnstate_vars%scalaravg_col(c,j)
                 end if
              end if
           end do

           ! nitrogen fluxes
           do l = 1, ndecomp_pools
              m_decomp_npools_to_fire_vr(c,j,l) = 0.0_r8 
              if ( is_litter(l) ) then
                 m_decomp_npools_to_fire_vr(c,j,l) = decomp_npools_vr(c,j,l) * f * 0.5_r8
              end if
              if ( is_cwd(l) ) then
                 m_decomp_npools_to_fire_vr(c,j,l) = decomp_npools_vr(c,j,l) * &
                      (f-baf_crop_sc) * 0.25_r8
                 if (spinup_state == 1) then
                   m_decomp_npools_to_fire_vr(c,j,l) = m_decomp_npools_to_fire_vr(c,j,l) * &
                     decomp_cascade_con%spinup_factor(l)
                   if (kyr >= 40) m_decomp_npools_to_fire_vr(c,j,l) = &
                     m_decomp_npools_to_fire_vr(c,j,l) / cnstate_vars%scalaravg_col(c,j)
                 end if
             end if
           end do

           ! phosphorus fluxes - loss due to fire
           do l = 1, ndecomp_pools
              m_decomp_ppools_to_fire_vr(c,j,l) = 0._r8  
              if ( is_litter(l) ) then
                 m_decomp_ppools_to_fire_vr(c,j,l) = decomp_ppools_vr(c,j,l) * f * 0.5_r8
              end if
              if ( is_cwd(l) ) then
                 m_decomp_ppools_to_fire_vr(c,j,l) = decomp_ppools_vr(c,j,l) * &
                      (f-baf_crop_sc) * 0.25_r8
              end if
           end do

        end do
     end do  ! end of column loop

     ! carbon loss due to deforestation fires

     if (transient_landcover) then    !true when landuse data is used
        do fc = 1,num_soilc
           c = filter_soilc(fc)
           lfc2(c)=0._r8
           if( .not. (kmo == 1 .and. kda == 1 .and. mcsec == 0) )then
              if( trotr1_col(c)+trotr2_col(c) > 0.6_r8 .and. dtrotr_col(c) > 0._r8 .and. &
                   lfc(c) > 0._r8 .and. fbac1(c) == 0._r8) then
                 lfc2(c) = max(0._r8, min(lfc(c), (farea_burned(c)-baf_crop(c) - &
                      baf_peatf(c))/2.0*dt))/(dtrotr_col(c)*dayspyr*secspday/dt)/dt
                 lfc(c)  = lfc(c) - max(0._r8, min(lfc(c), (farea_burned(c)-baf_crop(c) - &
                      baf_peatf(c))*dt/2.0_r8))
              end if
           end if
        end do
     end if
     !
     ! Carbon loss due to peat fires
     !
     ! somc_fire is not connected to clm45 soil carbon pool, ie does not decrease
     ! soil carbon b/c clm45 soil carbon was very low in several peatland grids
     !
     do fc = 1,num_soilc
        c = filter_soilc(fc)
        g = col_pp%gridcell(c)
        if( grc_pp%latdeg(g)  <  borealat)then
           somc_fire(c)= totsomc(c)*baf_peatf(c)*6.0_r8/33.9_r8
        else
           somc_fire(c)= baf_peatf(c)*2.2e3_r8
        end if
     end do

     ! Fang Li has not added aerosol and trace gas emissions due to fire, yet
     ! They will be added here in proportion to the carbon emission
     ! Emission factors differ for various fire types

   end associate

 end subroutine FireFluxes

 !-----------------------------------------------------------------------
 subroutine hdm_init( bounds )
   !
   ! !DESCRIPTION:
   ! Initialize data stream information for population density.
   !
   ! !USES:
   use elm_varctl       , only : inst_name
   use elm_time_manager , only : get_calendar
   use ncdio_pio        , only : pio_subsystem
   use shr_pio_mod      , only : shr_pio_getiotype
   use elm_nlUtilsMod   , only : find_nlgroup_name
   use ndepStreamMod    , only : elm_domain_mct
   use histFileMod      , only : hist_addfld1d
   !
   ! !ARGUMENTS:
   implicit none
   type(bounds_type), intent(in) :: bounds
   !
   ! !LOCAL VARIABLES:
   integer            :: stream_year_first_popdens   ! first year in pop. dens. stream to use
   integer            :: stream_year_last_popdens    ! last year in pop. dens. stream to use
   integer            :: model_year_align_popdens    ! align stream_year_first_hdm with
   integer            :: nu_nml                      ! unit for namelist file
   integer            :: nml_error                   ! namelist i/o error flag
   type(mct_ggrid)    :: dom_elm                     ! domain information
   character(len=CL)  :: stream_fldFileName_popdens  ! population density streams filename
   character(len=CL)  :: popdensmapalgo = 'bilinear' ! mapping alogrithm for population density
   character(*), parameter :: subName = "('hdmdyn_init')"
   character(*), parameter :: F00 = "('(hdmdyn_init) ',4a)"
   !-----------------------------------------------------------------------

   namelist /popd_streams/          &
        stream_year_first_popdens,  &
        stream_year_last_popdens,   &
        model_year_align_popdens,   &
        popdensmapalgo,             &
        stream_fldFileName_popdens

   ! Allocate pop dens forcing data
   allocate( forc_hdm(bounds%begg:bounds%endg) )

   ! Default values for namelist
   stream_year_first_popdens  = 1       ! first year in stream to use
   stream_year_last_popdens   = 1       ! last  year in stream to use
   model_year_align_popdens   = 1       ! align stream_year_first_popdens with this model year
   stream_fldFileName_popdens = ' '

   ! Read popd_streams namelist
   if (masterproc) then
      nu_nml = getavu()
      open( nu_nml, file=trim(NLFilename), status='old', iostat=nml_error )
      call find_nlgroup_name(nu_nml, 'popd_streams', status=nml_error)
      if (nml_error == 0) then
         read(nu_nml, nml=popd_streams,iostat=nml_error)
         if (nml_error /= 0) then
            call endrun(msg='ERROR reading popd_streams namelist'//errMsg(__FILE__, __LINE__))
         end if
      end if
      close(nu_nml)
      call relavu( nu_nml )
   endif

   call shr_mpi_bcast(stream_year_first_popdens, mpicom)
   call shr_mpi_bcast(stream_year_last_popdens, mpicom)
   call shr_mpi_bcast(model_year_align_popdens, mpicom)
   call shr_mpi_bcast(stream_fldFileName_popdens, mpicom)

   if (masterproc) then
      write(iulog,*) ' '
      write(iulog,*) 'popdens_streams settings:'
      write(iulog,*) '  stream_year_first_popdens  = ',stream_year_first_popdens
      write(iulog,*) '  stream_year_last_popdens   = ',stream_year_last_popdens
      write(iulog,*) '  model_year_align_popdens   = ',model_year_align_popdens
      write(iulog,*) '  stream_fldFileName_popdens = ',stream_fldFileName_popdens
      write(iulog,*) ' '
   endif

   call elm_domain_mct (bounds, dom_elm)

   call shr_strdata_create(sdat_hdm,name="clmhdm",     &
        pio_subsystem=pio_subsystem,                   &
        pio_iotype=shr_pio_getiotype(inst_name),       &
        mpicom=mpicom, compid=comp_id,                 &
        gsmap=gsmap_lnd_gdc2glo, ggrid=dom_elm,        &
        nxg=ldomain%ni, nyg=ldomain%nj,                &
        yearFirst=stream_year_first_popdens,           &
        yearLast=stream_year_last_popdens,             &
        yearAlign=model_year_align_popdens,            &
        offset=0,                                      &
        domFilePath='',                                &
        domFileName=trim(stream_fldFileName_popdens),  &
        domTvarName='time',                            &
        domXvarName='lon' ,                            &
        domYvarName='lat' ,                            &
        domAreaName='area',                            &
        domMaskName='mask',                            &
        filePath='',                                   &
        filename=(/trim(stream_fldFileName_popdens)/) , &
        fldListFile='hdm',                             &
        fldListModel='hdm',                            &
        fillalgo='none',                               &
        mapalgo=popdensmapalgo,                        &
        calendar=get_calendar(),                       &
        tintalgo='nearest',                            &
        taxmode='extend'                           )

   if (masterproc) then
      call shr_strdata_print(sdat_hdm,'population density data')
   endif

   ! Add history fields
   call hist_addfld1d (fname='HDM', units='counts/km^2',      &
         avgflag='A', long_name='human population density',   &
         ptr_lnd=forc_hdm, default='inactive')

end subroutine hdm_init

!-----------------------------------------------------------------------
subroutine hdm_interp(bounds)
  !
  ! !DESCRIPTION:
  ! Interpolate data stream information for population density.
  !
  ! !USES:
  use elm_time_manager, only : get_curr_date
  !
  ! !ARGUMENTS:
  type(bounds_type), intent(in) :: bounds
  !
  ! !LOCAL VARIABLES:
  integer :: g, ig
  integer :: year    ! year (0, ...) for nstep+1
  integer :: mon     ! month (1, ..., 12) for nstep+1
  integer :: day     ! day of month (1, ..., 31) for nstep+1
  integer :: sec     ! seconds into current date for nstep+1
  integer :: mcdate  ! Current model date (yyyymmdd)
  !-----------------------------------------------------------------------
   call get_curr_date(year, mon, day, sec)
   mcdate = year*10000 + mon*100 + day

   call shr_strdata_advance(sdat_hdm, mcdate, sec, mpicom, 'hdmdyn')

   ig = 0
   do g = bounds%begg,bounds%endg
      ig = ig+1
      forc_hdm(g) = sdat_hdm%avs(1)%rAttr(1,ig)
   end do
end subroutine hdm_interp

!-----------------------------------------------------------------------
subroutine lnfm_init( bounds )
  !
  ! !DESCRIPTION:
  !
  ! Initialize data stream information for Lightning.
  !
  ! !USES:
  use elm_varctl       , only : inst_name
  use elm_time_manager , only : get_calendar
  use ncdio_pio        , only : pio_subsystem
  use shr_pio_mod      , only : shr_pio_getiotype
  use elm_nlUtilsMod   , only : find_nlgroup_name
  use ndepStreamMod    , only : elm_domain_mct
  use histFileMod      , only : hist_addfld1d
  !
  ! !ARGUMENTS:
  implicit none
  type(bounds_type), intent(in) :: bounds
  !
  ! !LOCAL VARIABLES:
  integer            :: stream_year_first_lightng  ! first year in Lightning stream to use
  integer            :: stream_year_last_lightng   ! last year in Lightning stream to use
  integer            :: model_year_align_lightng   ! align stream_year_first_lnfm with
  integer            :: nu_nml                     ! unit for namelist file
  integer            :: nml_error                  ! namelist i/o error flag
  type(mct_ggrid)    :: dom_elm                    ! domain information
  character(len=CL)  :: stream_fldFileName_lightng ! lightning stream filename to read
  character(len=CL)  :: lightngmapalgo = 'bilinear'! Mapping alogrithm
  character(*), parameter :: subName = "('lnfmdyn_init')"
  character(*), parameter :: F00 = "('(lnfmdyn_init) ',4a)"
  !-----------------------------------------------------------------------

   namelist /light_streams/         &
        stream_year_first_lightng,  &
        stream_year_last_lightng,   &
        model_year_align_lightng,   &
        lightngmapalgo,             &
        stream_fldFileName_lightng

   ! Allocate lightning forcing data
   allocate( forc_lnfm(bounds%begg:bounds%endg) )

   ! Default values for namelist
    stream_year_first_lightng  = 1      ! first year in stream to use
    stream_year_last_lightng   = 1      ! last  year in stream to use
    model_year_align_lightng   = 1      ! align stream_year_first_lnfm with this model year
    stream_fldFileName_lightng = ' '

   ! Read light_streams namelist
   if (masterproc) then
      nu_nml = getavu()
      open( nu_nml, file=trim(NLFilename), status='old', iostat=nml_error )
      call find_nlgroup_name(nu_nml, 'light_streams', status=nml_error)
      if (nml_error == 0) then
         read(nu_nml, nml=light_streams,iostat=nml_error)
         if (nml_error /= 0) then
            call endrun(msg='ERROR reading light_streams namelist'//errMsg(__FILE__, __LINE__))
         end if
      end if
      close(nu_nml)
      call relavu( nu_nml )
   endif

   call shr_mpi_bcast(stream_year_first_lightng, mpicom)
   call shr_mpi_bcast(stream_year_last_lightng, mpicom)
   call shr_mpi_bcast(model_year_align_lightng, mpicom)
   call shr_mpi_bcast(stream_fldFileName_lightng, mpicom)

   if (masterproc) then
      write(iulog,*) ' '
      write(iulog,*) 'light_stream settings:'
      write(iulog,*) '  stream_year_first_lightng  = ',stream_year_first_lightng
      write(iulog,*) '  stream_year_last_lightng   = ',stream_year_last_lightng
      write(iulog,*) '  model_year_align_lightng   = ',model_year_align_lightng
      write(iulog,*) '  stream_fldFileName_lightng = ',stream_fldFileName_lightng
      write(iulog,*) ' '
   endif

   call elm_domain_mct (bounds, dom_elm)

   call shr_strdata_create(sdat_lnfm,name="clmlnfm",  &
        pio_subsystem=pio_subsystem,                  &
        pio_iotype=shr_pio_getiotype(inst_name),      &
        mpicom=mpicom, compid=comp_id,                &
        gsmap=gsmap_lnd_gdc2glo, ggrid=dom_elm,       &
        nxg=ldomain%ni, nyg=ldomain%nj,               &
        yearFirst=stream_year_first_lightng,          &
        yearLast=stream_year_last_lightng,            &
        yearAlign=model_year_align_lightng,           &
        offset=0,                                     &
        domFilePath='',                               &
        domFileName=trim(stream_fldFileName_lightng), &
        domTvarName='time',                           &
        domXvarName='lon' ,                           &
        domYvarName='lat' ,                           &
        domAreaName='area',                           &
        domMaskName='mask',                           &
        filePath='',                                  &
        filename=(/trim(stream_fldFileName_lightng)/),&
        fldListFile='lnfm',                           &
        fldListModel='lnfm',                          &
        fillalgo='none',                              &
        mapalgo=lightngmapalgo,                       &
        calendar=get_calendar(),                      &
        taxmode='cycle'                            )

   if (masterproc) then
      call shr_strdata_print(sdat_lnfm,'Lightning data')
   endif

   ! Add history fields
   call hist_addfld1d (fname='LNFM', units='counts/km^2/hr',  &
         avgflag='A', long_name='Lightning frequency',        &
         ptr_lnd=forc_lnfm, default='inactive')

end subroutine lnfm_init

!-----------------------------------------------------------------------
subroutine lnfm_interp(bounds )
  !
  ! !DESCRIPTION:
  ! Interpolate data stream information for Lightning.
  !
  ! !USES:
  use elm_time_manager, only : get_curr_date
  !
  ! !ARGUMENTS:
  type(bounds_type), intent(in) :: bounds
  !
  ! !LOCAL VARIABLES:
  integer :: g, ig
  integer :: year    ! year (0, ...) for nstep+1
  integer :: mon     ! month (1, ..., 12) for nstep+1
  integer :: day     ! day of month (1, ..., 31) for nstep+1
  integer :: sec     ! seconds into current date for nstep+1
  integer :: mcdate  ! Current model date (yyyymmdd)
  !-----------------------------------------------------------------------
   call get_curr_date(year, mon, day, sec)
   mcdate = year*10000 + mon*100 + day

   call shr_strdata_advance(sdat_lnfm, mcdate, sec, mpicom, 'lnfmdyn')

   ig = 0
   do g = bounds%begg,bounds%endg
      ig = ig+1
      forc_lnfm(g) = sdat_lnfm%avs(1)%rAttr(1,ig)
   end do

end subroutine lnfm_interp

end module FireMod
