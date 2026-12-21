module CanopyHydrologyMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Calculation of
  ! (1) water storage of intercepted precipitation
  ! (2) direct throughfall and canopy drainage of precipitation
  ! (3) the fraction of foliage covered by water and the fraction
  !     of foliage that is dry and transpiring.
  ! (4) snow layer initialization if the snow accumulation exceeds 10 mm.
  !
  ! !USES:
  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_log_mod       , only : errMsg => shr_log_errMsg
  use shr_infnan_mod    , only : isnan => shr_infnan_isnan                                                        
  use shr_sys_mod       , only : shr_sys_flush
  use decompMod         , only : bounds_type
  use abortutils        , only : endrun
  use elm_varctl        , only : iulog, tw_irr, extra_gw_irr, irrigate, use_firn_percolation_and_compaction
  use LandunitType      , only : lun_pp
  use atm2lndType       , only : atm2lnd_type
  use AerosolType       , only : aerosol_type
  use CanopyStateType   , only : canopystate_type
  use TopounitDataType  , only : top_as, top_af ! Atmospheric state and flux variables
  use ColumnType        , only : col_pp 
  use ColumnDataType    , only : col_es, col_ws, col_wf  
  use VegetationType    , only : veg_pp
  use VegetationDataType, only : veg_ws, veg_wf  
  use elm_varcon        , only : snw_rds_min
  use pftvarcon         , only : irrigated
  use GridcellType      , only : grc_pp
  use timeinfoMod       , only : dtime_mod
  !
  ! !PUBLIC TYPES:
  implicit none
  save
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: CanopyHydrology_readnl ! Read namelist
  public :: IrrigationDemandAdvance
  public :: CanopyHydrology        ! Run
  !
  ! !PRIVATE MEMBER FUNCTIONS:
  private :: FracWet    ! Determine fraction of vegetated surface that is wet
  private :: FracH2oSfc ! Determine fraction of land surfaces which are submerged  
  !
  ! !PRIVATE DATA MEMBERS:
  integer :: oldfflag=0  ! use old fsno parameterization (N&Y07) 
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  subroutine IrrigationDemandAdvance(bounds, land_time, land_dt, river_dt, river_phase)
    !
    ! !DESCRIPTION:
    ! Advance the patch surface-water irrigation request pipeline 
    !
    ! !USES:
    use IrrigationAllocationMod, only : IrrigationDemandWindow, IrrigationWindowCloses
    use elm_time_manager, only : get_step_size
    !
    ! !ARGUMENTS:
    type(bounds_type), intent(in) :: bounds ! processor patch bounds [-]
    real(r8), intent(in) :: land_time            ! current land component clock time since reference date [days]
    integer, intent(in) :: land_dt               ! land coupling interval [s]; must equal the ELM step size
    integer, intent(in) :: river_dt              ! river coupling interval, i.e. length of the irrigation request window [s]
    integer, intent(in) :: river_phase           ! river-run phase within river_dt on the land component clock [s]
    !
    ! !LOCAL VARIABLES:
    integer :: begp, endp                        ! patch bounds

    if (.not. (irrigate .and. tw_irr)) return

    ! The current ELM interface exports the last internal step, rather than
    ! averaging substeps. Do not silently construct different request windows.
    if (river_dt <= 0 .or. land_dt /= get_step_size()) &
         call endrun('Demand irrigation requires one ELM step per land coupling interval')

    if (mod(river_dt,land_dt) /= 0) &
         call endrun('Demand irrigation requires the river coupling interval to be a multiple of the land coupling interval')
    ! Compare to the current land clock, not an absolute phase of zero: the
    ! reference date and the start/restart time need not be land-step aligned.
    if (.not. IrrigationWindowCloses(land_time,land_dt,river_phase)) &
         call endrun('Demand irrigation requires the river run phase to fall on a land coupling step')

    begp = bounds%begp
    endp = bounds%endp
    
    ! Land imports precede the river run at a shared driver tick. A window
    ! closed now is delivered starting at the NEXT land import.
    call IrrigationDemandWindow(veg_wf%irrig_demand_accum(begp:endp), &
         veg_wf%irrig_demand_pending(begp:endp), veg_wf%irrig_demand_lag(begp:endp), &
         IrrigationWindowCloses(land_time,river_dt,river_phase), river_dt)
  end subroutine IrrigationDemandAdvance
  !-----------------------------------------------------------------------
  subroutine CanopyHydrology_readnl( NLFilename )
    !
    ! !DESCRIPTION:
    ! Read the namelist for CanopyHydrology
    !
    ! !USES:
    use spmdMod       , only : masterproc, mpicom
    use fileutils     , only : getavu, relavu, opnfil
    use shr_nl_mod    , only : shr_nl_find_group_name
    use shr_mpi_mod   , only : shr_mpi_bcast
    !
    ! !ARGUMENTS:
    character(len=*), intent(IN) :: NLFilename ! Namelist filename
    !
    ! !LOCAL VARIABLES:
    integer :: ierr                 ! error code
    integer :: unitn                ! unit for namelist file
    character(len=32) :: subname = 'CanopyHydrology_readnl'  ! subroutine name
    !-----------------------------------------------------------------------

    namelist / elm_canopyhydrology_inparm / oldfflag

    ! ----------------------------------------------------------------------
    ! Read namelist from standard input. 
    ! ----------------------------------------------------------------------

    if ( masterproc )then

       unitn = getavu()
       write(iulog,*) 'Read in elm_canopyhydrology_inparm  namelist'
       call opnfil (NLFilename, unitn, 'F')
       call shr_nl_find_group_name(unitn, 'elm_canopyhydrology_inparm', status=ierr)
       if (ierr == 0) then
          read(unitn, elm_canopyhydrology_inparm, iostat=ierr)
          if (ierr /= 0) then
             call endrun(msg="ERROR reading elm_canopyhydrology_inparm namelist"//errmsg(__FILE__, __LINE__))
          end if
       end if
       call relavu( unitn )

    end if
    ! Broadcast namelist variables read in
    call shr_mpi_bcast(oldfflag, mpicom)

   end subroutine CanopyHydrology_readnl

   !-----------------------------------------------------------------------
   subroutine CanopyHydrology(bounds, &
        num_nolakec, filter_nolakec, num_nolakep, filter_nolakep, &
        atm2lnd_vars, canopystate_vars, &
        aerosol_vars )
     !
     ! !DESCRIPTION:
     ! Calculation of
     ! (1) water storage of intercepted precipitation
     ! (2) direct throughfall and canopy drainage of precipitation
     ! (3) the fraction of foliage covered by water and the fraction
     !     of foliage that is dry and transpiring.
     ! (4) snow layer initialization if the snow accumulation exceeds 10 mm.
     ! Note:  The evaporation loss is taken off after the calculation of leaf
     ! temperature in the subroutine clm\_leaftem.f90, not in this subroutine.
     !
     ! !USES:
     use elm_varcon         , only : hfus, denice, zlnd, rpi, spval, tfrz
     use column_varcon      , only : icol_roof, icol_sunwall, icol_shadewall
     use landunit_varcon    , only : istcrop, istice, istwet, istsoil, istice_mec, istdlak
     use elm_varctl         , only : subgridflag
     use elm_varpar         , only : nlevsoi,nlevsno
     use elm_varsur         , only : wt_lunit, f_grd, f_surf
     use atm2lndType        , only : atm2lnd_type
     !use domainMod          , only : ldomain
     use TopounitType       , only : top_pp
     use elm_time_manager   , only : get_step_size
     use subgridAveMod      , only : p2c,p2g
     use elm_time_manager   , only : get_step_size, get_prev_date, get_nstep
     use IrrigationAllocationMod, only : IrrigationDemandFlux
     use SnowHydrologyMod   , only : NewSnowBulkDensity
     !
     ! !ARGUMENTS:
     type(bounds_type)      , intent(in)    :: bounds     
     integer                , intent(in)    :: num_nolakec          ! number of column non-lake points in column filter
     integer                , intent(in)    :: filter_nolakec(:)    ! column filter for non-lake points
     integer                , intent(in)    :: num_nolakep          ! number of pft non-lake points in pft filter
     integer                , intent(in)    :: filter_nolakep(:)    ! patch filter for non-lake points
     type(atm2lnd_type)     , intent(in)    :: atm2lnd_vars
     type(canopystate_type) , intent(in)    :: canopystate_vars
     type(aerosol_type)     , intent(inout) :: aerosol_vars
     !
     ! !LOCAL VARIABLES:
     integer  :: f                                            ! filter index
     integer  :: tpu_ind                                      ! index of topounit to grid
     integer  :: pi                                           ! patch index
     integer  :: p                                            ! patch index
     integer  :: c                                            ! column index
     integer  :: l                                            ! landunit index
     integer  :: t                                            ! topounit index
     integer  :: g                                            ! gridcell index
     integer  :: newnode                                      ! flag when new snow node is set, (1=yes, 0=no)
     real(r8) :: dtime                                        ! land model time step (sec)
     real(r8) :: h2ocanmx                                     ! maximum allowed water on canopy [mm]
     real(r8) :: fpi                                          ! coefficient of interception
     real(r8) :: xrun                                         ! excess water that exceeds the leaf capacity [mm/s]
     real(r8) :: dz_snowf                                     ! layer thickness rate change due to precipitation [mm/s]
     real(r8) :: bifall(bounds%begc:bounds%endc)              ! bulk density of newly fallen dry snow [kg/m3]
     real(r8) :: fracsnow(bounds%begp:bounds%endp)            ! frac of precipitation that is snow
     real(r8) :: fracrain(bounds%begp:bounds%endp)            ! frac of precipitation that is rain
     real(r8) :: qflx_candrip(bounds%begp:bounds%endp)        ! rate of canopy runoff and snow falling off canopy [mm/s]
     real(r8) :: qflx_through_rain(bounds%begp:bounds%endp)   ! direct rain throughfall [mm/s]
     real(r8) :: qflx_through_snow(bounds%begp:bounds%endp)   ! direct snow throughfall [mm/s]
     real(r8) :: qflx_prec_grnd_snow(bounds%begp:bounds%endp) ! snow precipitation incident on ground [mm/s]
     real(r8) :: qflx_prec_grnd_rain(bounds%begp:bounds%endp) ! rain precipitation incident on ground [mm/s]
     real(r8) :: z_avg                                        ! grid cell average snow depth
     real(r8) :: rho_avg                                      ! avg density of snow column
     real(r8) :: temp_snow_depth,temp_intsnow                 ! temporary variables
     real(r8) :: fmelt
     real(r8) :: smr
     real(r8) :: delf_melt
     real(r8) :: fsno_new
     real(r8) :: accum_factor
     real(r8) :: newsnow(bounds%begc:bounds%endc)
     real(r8) :: snowmelt(bounds%begc:bounds%endc)
     integer  :: j
	 
     !--------------------------------------------------- ! initializing variables used to adjust irrigation on local processer
     real(r8) :: qflx_irrig_grid(bounds%begg:bounds%endg)      ! irrigation at grid level [mm/s] 
     integer :: irrigated_ppg(bounds%begg:bounds%endg)        ! irrigated pft per grid
     integer :: gg
     real(r8) :: grid_request(bounds%begg:bounds%endg)      ! patch-weighted lagged surface request [mm/s per gridcell area]
     real(r8) :: recipient_area(bounds%begg:bounds%endg)    ! summed gridcell weight of active non-lake, non-urban patches [-]
     real(r8) :: unmatched_supply(bounds%begg:bounds%endg)  ! river supply in a gridcell with no request [mm/s per gridcell area]
     real(r8) :: allocated_surface, allocated_groundwater

     !-----------------------------------------------------------------------

     associate(                                                     & 
          pgridcell            => veg_pp%gridcell                             , & ! Input:  [integer  (:)   ]  pft's gridcell
          ptopounit            => veg_pp%topounit                             , & ! Input:  [integer  (:)   ]  pft's topounit
          plandunit            => veg_pp%landunit                             , & ! Input:  [integer  (:)   ]  pft's landunit                           
          pcolumn              => veg_pp%column                               , & ! Input:  [integer  (:)   ]  pft's column                             
          pgwgt                => veg_pp%wtgcell                              , & ! Input:  [integer  (:)   ]  pft's weight in gridcell
          ltype                => lun_pp%itype                                , & ! Input:  [integer  (:)   ]  landunit type                            
          urbpoi               => lun_pp%urbpoi                               , & ! Input:  [logical  (:)   ]  true => landunit is an urban point       
          cgridcell            => col_pp%gridcell                             , & ! Input:  [integer  (:)   ]  columns's gridcell                       
          clandunit            => col_pp%landunit                             , & ! Input:  [integer  (:)   ]  columns's landunit                       
          ctype                => col_pp%itype                                , & ! Input:  [integer  (:)   ]  column type                              
          pfti                 => col_pp%pfti                                 , & ! Input:  [integer  (:)   ]  column's beginning pft index             
          npfts                => col_pp%npfts                                , & ! Input:  [integer  (:)   ]  number of patches in column                 
          snl                  => col_pp%snl                                  , & ! Input:  [integer  (:)   ]  number of snow layers                    
          n_melt               => col_pp%n_melt                               , & ! Input:  [real(r8) (:)   ]  SCA shape parameter                     
          zi                   => col_pp%zi                                   , & ! Output: [real(r8) (:,:) ]  interface level below a "z" level (m) 
          dz                   => col_pp%dz                                   , & ! Output: [real(r8) (:,:) ]  layer depth (m)                       
          z                    => col_pp%z                                    , & ! Output: [real(r8) (:,:) ]  layer thickness (m)                   

          forc_rain            => top_af%rain                              , & ! Input:  [real(r8) (:)   ]  rain rate (kg H2O/m**2/s, or mm liquid H2O/s)                        
          forc_snow            => top_af%snow                              , & ! Input:  [real(r8) (:)   ]  snow rate (kg H2O/m**2/s, or mm liquid H2O/s)                        
          forc_t               => top_as%tbot                              , & ! Input:  [real(r8) (:)   ]  atmospheric temperature (Kelvin)        
          forc_wind            => top_as%windbot                           , & ! Input:  [real(r8) (:)   ]  atmospheric wind speed (m/s)
          qflx_floodg          => atm2lnd_vars%forc_flood_grc              , & ! Input:  [real(r8) (:)   ]  gridcell flux of flood water from RTM   

          dewmx                => canopystate_vars%dewmx_patch             , & ! Input:  [real(r8) (:)   ]  Maximum allowed dew [mm]                
          frac_veg_nosno       => canopystate_vars%frac_veg_nosno_patch    , & ! Input:  [integer  (:)   ]  fraction of vegetation not covered by snow (0 OR 1) [-]
          elai                 => canopystate_vars%elai_patch              , & ! Input:  [real(r8) (:)   ]  one-sided leaf area index with burying by snow
          esai                 => canopystate_vars%esai_patch              , & ! Input:  [real(r8) (:)   ]  one-sided stem area index with burying by snow

          t_grnd               => col_es%t_grnd              , & ! Input:  [real(r8) (:)   ]  ground temperature (Kelvin)             
          t_soisno             => col_es%t_soisno            , & ! Output: [real(r8) (:,:) ]  soil temperature (Kelvin)  

          do_capsnow           => col_ws%do_capsnow           , & ! Output: [logical  (:)   ]  true => do snow capping                  
          h2ocan               => veg_ws%h2ocan             , & ! Output: [real(r8) (:)   ]  total canopy water (mm H2O)             
          h2osfc               => col_ws%h2osfc               , & ! Output: [real(r8) (:)   ]  surface water (mm)                      
          h2osno               => col_ws%h2osno               , & ! Output: [real(r8) (:)   ]  snow water (mm H2O)                     
          snow_depth           => col_ws%snow_depth           , & ! Output: [real(r8) (:)   ]  snow height (m)                         
          int_snow             => col_ws%int_snow             , & ! Output: [real(r8) (:)   ]  integrated snowfall [mm]                
          frac_sno_eff         => col_ws%frac_sno_eff         , & ! Output: [real(r8) (:)   ]  eff. fraction of ground covered by snow (0 to 1)
          frac_sno             => col_ws%frac_sno             , & ! Output: [real(r8) (:)   ]  fraction of ground covered by snow (0 to 1)
          frac_h2osfc          => col_ws%frac_h2osfc          , & ! Output: [real(r8) (:)   ]  fraction of ground covered by surface water (0 to 1)
          frac_iceold          => col_ws%frac_iceold          , & ! Output: [real(r8) (:,:) ]  fraction of ice relative to the tot water
          h2osoi_ice           => col_ws%h2osoi_ice           , & ! Output: [real(r8) (:,:) ]  ice lens (kg/m2)                      
          h2osoi_liq           => col_ws%h2osoi_liq           , & ! Output: [real(r8) (:,:) ]  liquid water (kg/m2)                  
          swe_old              => col_ws%swe_old              , & ! Output: [real(r8) (:,:) ]  snow water before update              

          irrig_rate           => veg_wf%irrig_rate          , & ! Input:  [real(r8) (:)   ]  current irrigation rate (applied if n_irrig_steps_left > 0) [mm/s]
          n_irrig_steps_left   => veg_wf%n_irrig_steps_left  , & ! Output: [integer  (:)   ]  number of time steps for which we still need to irrigate today
          qflx_floodc          => col_wf%qflx_floodc           , & ! Output: [real(r8) (:)   ]  column flux of flood water from RTM     
          qflx_snow_melt       => col_wf%qflx_snow_melt        , & ! Output: [real(r8) (:)   ]  snow melt from previous time step       
          qflx_snow_h2osfc     => col_wf%qflx_snow_h2osfc      , & ! Output: [real(r8) (:)   ]  snow falling on surface water (mm/s)     
          qflx_snwcp_liq       => veg_wf%qflx_snwcp_liq      , & ! Output: [real(r8) (:)   ]  excess rainfall due to snow capping (mm H2O /s) [+]
          qflx_snwcp_ice       => veg_wf%qflx_snwcp_ice      , & ! Output: [real(r8) (:)   ]  excess snowfall due to snow capping (mm H2O /s) [+]
          qflx_snow_grnd_col   => col_wf%qflx_snow_grnd        , & ! Output: [real(r8) (:)   ]  snow on ground after interception (mm H2O/s) [+]
          qflx_snow_grnd_patch => veg_wf%qflx_snow_grnd      , & ! Output: [real(r8) (:)   ]  snow on ground after interception (mm H2O/s) [+]
          qflx_prec_intr       => veg_wf%qflx_prec_intr      , & ! Output: [real(r8) (:)   ]  interception of precipitation [mm/s]    
          qflx_prec_grnd       => veg_wf%qflx_prec_grnd      , & ! Output: [real(r8) (:)   ]  water onto ground including canopy runoff [kg/(m2 s)]
          qflx_rain_grnd       => veg_wf%qflx_rain_grnd      , & ! Output: [real(r8) (:)   ]  rain on ground after interception (mm H2O/s) [+]
          qflx_dirct_rain      => veg_wf%qflx_dirct_rain     , & ! Output: [real(r8) (:)   ]  direct rain throughfall on ground (mm H2O/s) 
          qflx_leafdrip        => veg_wf%qflx_leafdrip       , & ! Output: [real(r8) (:)   ]  leap rain drip on ground (mm H2O/s)
          qflx_irrig           => veg_wf%qflx_irrig_patch          , & ! Output: [real(r8) (:)   ]  total water demand or irrigation amount if one-way (mm/s)      
          qflx_real_irrig      => veg_wf%qflx_real_irrig_patch     , & ! Output: [real(r8) (:)   ]  actual irrigation amount (mm/s)      
          qflx_surf_irrig_col  => col_wf%qflx_surf_irrig       , & ! Output: [real(r8) (:)   ]  col real surface water irrigation flux (mm H2O /s)  
          qflx_grnd_irrig_col  => col_wf%qflx_grnd_irrig       , & ! Output: [real(r8) (:)   ]  col real groundwater irrigation flux (mm H2O /s)          
          qflx_over_supply_col => col_wf%qflx_over_supply      , & ! Output: [real(r8) (:)   ]  over supply irrigation flux (mm H2O /s)          
          qflx_supply          => veg_wf%qflx_supply_patch         , & ! Output: [real(r8) (:)   ]  irrigation supply (mm/s)      
          qflx_surf_irrig      => veg_wf%qflx_surf_irrig_patch     , & ! Output: [real(r8) (:)   ]  actual surface water irrigation (mm/s)      
          qflx_grnd_irrig      => veg_wf%qflx_grnd_irrig_patch     , & ! Output: [real(r8) (:)   ]  actual groundwater irrigation (mm/s)     
          qflx_over_supply     => veg_wf%qflx_over_supply_patch      & ! Output: [real(r8) (:)   ]  the portion of supply that exceed total demand (mm/s)                 
          )

       ! Compute time step
       
       dtime = get_step_size()

       do gg = bounds%begg,bounds%endg
          irrigated_ppg(gg) = 0
       end do
         
       do f = 1, num_nolakep
          p = filter_nolakep(f)
          g = pgridcell(p)
          if (irrigated(veg_pp%itype(p)) == 1) then
             irrigated_ppg(g) = irrigated_ppg(g) + 1
          endif
       end do
       grid_request = 0._r8
       recipient_area = 0._r8
       do f = 1, num_nolakep
          p = filter_nolakep(f)
          g = pgridcell(p)
          c = pcolumn(p)
          if (.not. col_pp%active(c) .or. pgwgt(p) <= 0._r8) cycle
          ! Urban columns are excluded: lnd2atm scales urban wall and road runoff
          ! (urbanf), so a uniform per-area rate there would export more water
          ! than was supplied.
          if (.not. urbpoi(plandunit(p))) recipient_area(g) = recipient_area(g) + pgwgt(p)
          if ((col_pp%is_soil(c) .or. col_pp%is_crop(c)) .and. irrigated(veg_pp%itype(p)) == 1) then
             grid_request(g) = grid_request(g) + pgwgt(p)*veg_wf%irrig_demand_lag(p)
          end if
       end do
       ! The river extracts no more than the land requested, so all of the supply
       ! is applied to the requesting patches. Supply that arrives in a gridcell
       ! with no request (patch weights changed since the request was made, or
       ! the land and river grids differ) becomes surface runoff of the non-lake,
       ! non-urban columns and flows back to the river with the rest of the runoff.
       unmatched_supply = 0._r8
       if (irrigate .and. tw_irr) then
          do g = bounds%begg, bounds%endg
             if (grid_request(g) <= 0._r8) then
                unmatched_supply(g) = max(0._r8, atm2lnd_vars%supply_grc(g))
                if (unmatched_supply(g) > 0._r8 .and. recipient_area(g) <= 0._r8) then
                   call endrun('Irrigation supply has no non-lake, non-urban area to receive it')
                end if
             end if
          end do
       end if

       ! Start pft loop

       do f = 1, num_nolakep
          p = filter_nolakep(f)
          g = pgridcell(p)
          t = ptopounit(p)
          tpu_ind = top_pp%topo_grc_ind(t)  !Get topounit index on the grid
          l = plandunit(p)
          c = pcolumn(p)

          ! Canopy interception and precipitation onto ground surface
          ! Add precipitation to leaf water

          if (veg_pp%is_on_soil_col(p) .or. ltype(l) == istwet .or. urbpoi(l) .or. &
               ltype(l) == istcrop) then

             qflx_candrip(p) = 0._r8      ! rate of canopy runoff
             qflx_through_snow(p) = 0._r8 ! snow precipitation direct through canopy
             qflx_through_rain(p) = 0._r8 ! rain precipitation direct through canopy
             qflx_prec_intr(p) = 0._r8    ! total intercepted precipitation
             fracsnow(p) = 0._r8          ! fraction of input precip that is snow
             fracrain(p) = 0._r8          ! fraction of input precip that is rain


             if (ctype(c) /= icol_sunwall .and. ctype(c) /= icol_shadewall) then

                if (frac_veg_nosno(p) == 1 .and. (forc_rain(t) + forc_snow(t)) > 0._r8) then

                   ! determine fraction of input precipitation that is snow and rain
                   fracsnow(p) = forc_snow(t)/(forc_snow(t) + forc_rain(t))
                   fracrain(p) = forc_rain(t)/(forc_snow(t) + forc_rain(t))

                   ! The leaf water capacities for solid and liquid are different,
                   ! generally double for snow, but these are of somewhat less
                   ! significance for the water budget because of lower evap. rate at
                   ! lower temperature.  Hence, it is reasonable to assume that
                   ! vegetation storage of solid water is the same as liquid water.
                   h2ocanmx = dewmx(p) * (elai(p) + esai(p))

                   ! Coefficient of interception
                   ! set fraction of potential interception to max 0.25
                   fpi = 0.25_r8*(1._r8 - exp(-0.5_r8*(elai(p) + esai(p))))

                   ! Direct throughfall
                   qflx_through_snow(p) = forc_snow(t) * (1._r8-fpi)
                   qflx_through_rain(p) = forc_rain(t) * (1._r8-fpi)

                   ! Intercepted precipitation [mm/s]
                   qflx_prec_intr(p) = (forc_snow(t) + forc_rain(t)) * fpi

                   ! Water storage of intercepted precipitation and dew
                   h2ocan(p) = max(0._r8, h2ocan(p) + dtime*qflx_prec_intr(p))

                   ! Initialize rate of canopy runoff and snow falling off canopy
                   qflx_candrip(p) = 0._r8

                   ! Excess water that exceeds the leaf capacity
                   xrun = (h2ocan(p) - h2ocanmx)/dtime

                   ! Test on maximum dew on leaf
                   ! Note if xrun > 0 then h2ocan must be at least h2ocanmx
                   if (xrun > 0._r8) then
                      qflx_candrip(p) = xrun
                      h2ocan(p) = h2ocanmx
                   end if

                end if
             end if

          else if (ltype(l) == istice .or. ltype(l) == istice_mec) then

             h2ocan(p)            = 0._r8
             qflx_candrip(p)      = 0._r8
             qflx_through_snow(p) = 0._r8
             qflx_through_rain(p) = 0._r8
             qflx_prec_intr(p)    = 0._r8
             fracsnow(p)          = 0._r8
             fracrain(p)          = 0._r8

          end if

          ! Precipitation onto ground (kg/(m2 s))

          if (ctype(c) /= icol_sunwall .and. ctype(c) /= icol_shadewall) then
             if (frac_veg_nosno(p) == 0) then
                qflx_prec_grnd_snow(p) = forc_snow(t)
                qflx_prec_grnd_rain(p) = forc_rain(t)
                qflx_dirct_rain(p) = forc_rain(t)
                qflx_leafdrip(p) = 0._r8
             else
                qflx_prec_grnd_snow(p) = qflx_through_snow(p) + (qflx_candrip(p) * fracsnow(p))
                qflx_prec_grnd_rain(p) = qflx_through_rain(p) + (qflx_candrip(p) * fracrain(p))
                qflx_dirct_rain(p) = qflx_through_rain(p)
                qflx_leafdrip(p) = qflx_candrip(p) * fracrain(p)
             end if
             ! Urban sunwall and shadewall have no intercepted precipitation
          else
             qflx_prec_grnd_snow(p) = 0.
             qflx_prec_grnd_rain(p) = 0.
             qflx_dirct_rain(p) = 0._r8
             qflx_leafdrip(p) = 0._r8
          end if

          ! Determine whether we're irrigating here; set qflx_irrig appropriately
          if (n_irrig_steps_left(p) > 0) then
             qflx_irrig(p)         = irrig_rate(p)
             !qflx_irrig_grid(g) = irrig_rate_grid(g)
             n_irrig_steps_left(p) = n_irrig_steps_left(p) - 1
          else
             qflx_irrig(p) = 0._r8
             qflx_irrig_grid(g) = 0._r8
          end if

          ! Add irrigation water directly onto ground (bypassing canopy interception)
          ! Note that it's still possible that (some of) this irrigation water will runoff (as runoff is computed later)
          if(irrigate) then          
            if (tw_irr) then ! else one way  
               qflx_supply(p) = 0._r8
               qflx_real_irrig(p) = 0._r8
               qflx_surf_irrig(p) = 0._r8
               qflx_grnd_irrig(p) = 0._r8
               qflx_over_supply(p) = 0._r8
               if (col_pp%active(c) .and. pgwgt(p) > 0._r8 .and. unmatched_supply(g) > 0._r8 .and. &
                    .not. urbpoi(plandunit(p))) then
                  qflx_over_supply(p) = unmatched_supply(g)/recipient_area(g)
               end if
               if (col_pp%active(c) .and. pgwgt(p) > 0._r8 .and. &
                    (col_pp%is_soil(c) .or. col_pp%is_crop(c))) then
                  if (irrigated(veg_pp%itype(p)) == 1) then
                     !distribute irrigation by relative demand
                     call IrrigationDemandFlux(veg_wf%irrig_demand_lag(p), grid_request(g), &
                          atm2lnd_vars%supply_grc(g), atm2lnd_vars%deficit_grc(g), &
                          extra_gw_irr, allocated_surface, allocated_groundwater)
                     qflx_supply(p) = allocated_surface
                     qflx_surf_irrig(p) = allocated_surface
                     qflx_grnd_irrig(p) = allocated_groundwater + f_grd(g,tpu_ind)*qflx_irrig(p)
                     qflx_real_irrig(p) = qflx_surf_irrig(p) + qflx_grnd_irrig(p)
                     qflx_prec_grnd_rain(p) = qflx_prec_grnd_rain(p) + qflx_real_irrig(p)
                     ! The initial nstep=0 export is overwritten before the first
                     ! driver accumulation; all subsequent land steps are exported.
                     if (get_nstep() > 0) veg_wf%irrig_demand_accum(p) = veg_wf%irrig_demand_accum(p) &
                          + max(0._r8, f_surf(g,tpu_ind)*qflx_irrig(p))*dtime
                  end if
               end if
            else  ! one way coupling
               qflx_surf_irrig(p) = f_surf(g,tpu_ind)*qflx_irrig(p)
               qflx_grnd_irrig(p) = f_grd(g,tpu_ind)*qflx_irrig(p)
               qflx_real_irrig(p) = qflx_surf_irrig(p) + qflx_grnd_irrig(p)
               qflx_prec_grnd_rain(p) = qflx_prec_grnd_rain(p) + qflx_real_irrig(p) 
               qflx_over_supply(p) = 0._r8
               qflx_supply(p) = 0._r8 !no water supplied by MOSART 
            end if
         else
            qflx_surf_irrig(p) = 0._r8
            qflx_grnd_irrig(p) = 0._r8
            qflx_real_irrig(p) = qflx_surf_irrig(p) + qflx_grnd_irrig(p) 
            qflx_over_supply(p) = 0._r8
            qflx_supply(p) = 0._r8 !no water supplied by MOSART
         end if

          ! Done irrigation

          qflx_prec_grnd(p) = qflx_prec_grnd_snow(p) + qflx_prec_grnd_rain(p)

          if (.not. use_firn_percolation_and_compaction) then
             if (do_capsnow(c)) then
                qflx_snwcp_liq(p) = qflx_prec_grnd_rain(p)
                qflx_snwcp_ice(p) = qflx_prec_grnd_snow(p)

                qflx_snow_grnd_patch(p) = 0._r8
                qflx_rain_grnd(p) = 0._r8
             else
                qflx_snwcp_liq(p) = 0._r8
                qflx_snwcp_ice(p) = 0._r8
                qflx_snow_grnd_patch(p) = qflx_prec_grnd_snow(p)           ! ice onto ground (mm/s)
                qflx_rain_grnd(p)     = qflx_prec_grnd_rain(p)           ! liquid water onto ground (mm/s)
             end if
          else
             qflx_snow_grnd_patch(p) = qflx_prec_grnd_snow(p)           ! ice onto ground (mm/s)
             qflx_rain_grnd(p)     = qflx_prec_grnd_rain(p)           ! liquid water onto ground (mm/s)       
          endif

       end do ! (end pft loop)

       ! Verify the delivered volume reaches irrigation or surface runoff.
       if (irrigate .and. tw_irr) then
          qflx_irrig_grid = 0._r8
          do f = 1, num_nolakep
             p = filter_nolakep(f)
             g = pgridcell(p)
             if (col_pp%active(pcolumn(p)) .and. pgwgt(p) > 0._r8) &
                  qflx_irrig_grid(g) = qflx_irrig_grid(g) + pgwgt(p)*(qflx_surf_irrig(p)+qflx_over_supply(p))
          end do
          do g = bounds%begg, bounds%endg
             allocated_surface = max(0._r8,atm2lnd_vars%supply_grc(g))
             if (abs(qflx_irrig_grid(g)-allocated_surface) > &
                  1.e-12_r8*max(allocated_surface,tiny(1._r8))) &
                  call endrun('Demand irrigation allocation does not conserve delivered surface water')
          end do
       end if


       ! Determine the fraction of foliage covered by water and the
       ! fraction of foliage that is dry and transpiring.

       call FracWet(num_nolakep, filter_nolakep, &
            canopystate_vars )

       ! Update column level state variables for snow.

       call p2c(bounds, num_nolakec, filter_nolakec, &
            qflx_snow_grnd_patch(bounds%begp:bounds%endp), &
            qflx_snow_grnd_col(bounds%begc:bounds%endc))
			
		! Update column level irrigation supple for balance check	
       call p2c(bounds, num_nolakec, filter_nolakec, &      
            qflx_over_supply(bounds%begp:bounds%endp), &
            qflx_over_supply_col(bounds%begc:bounds%endc))

       call p2c(bounds, num_nolakec, filter_nolakec, &      
            qflx_surf_irrig(bounds%begp:bounds%endp), &
            qflx_surf_irrig_col(bounds%begc:bounds%endc))
            
       call p2c(bounds, num_nolakec, filter_nolakec, &      
            qflx_grnd_irrig(bounds%begp:bounds%endp), &
            qflx_grnd_irrig_col(bounds%begc:bounds%endc))

       ! apply gridcell flood water flux to non-lake columns
       do f = 1, num_nolakec
          c = filter_nolakec(f)
          g = cgridcell(c)
          if (ctype(c) /= icol_sunwall .and. ctype(c) /= icol_shadewall) then      
             qflx_floodc(c) = qflx_floodg(g)
          else
             qflx_floodc(c) = 0._r8
          endif
       enddo

       ! Determine snow height and snow water
       
       if (use_firn_percolation_and_compaction) then
          call NewSnowBulkDensity(bounds, num_nolakec, filter_nolakec, &
                                  top_as, bifall(bounds%begc:bounds%endc))
       end if

       do f = 1, num_nolakec
          c = filter_nolakec(f)
          l = clandunit(c)
          t = col_pp%topounit(c)
          g = cgridcell(c)

          ! Use Alta relationship, Anderson(1976); LaChapelle(1961),
          ! U.S.Department of Agriculture Forest Service, Project F,
          ! Progress Rep. 1, Alta Avalanche Study Center:Snow Layer Densification.

          qflx_snow_h2osfc(c) = 0._r8
          ! set temporary variables prior to updating
          temp_snow_depth=snow_depth(c)
          ! save initial snow content
          do j= -nlevsno+1,snl(c)
             swe_old(c,j) = 0.0_r8
          end do
          do j= snl(c)+1,0
             swe_old(c,j)=h2osoi_liq(c,j)+h2osoi_ice(c,j)
          enddo

          if (do_capsnow(c) .and. .not. use_firn_percolation_and_compaction) then
             dz_snowf = 0._r8
             newsnow(c) = qflx_snow_grnd_col(c) * dtime
             frac_sno(c)=1._r8
             int_snow(c) = 5.e2_r8
          else
             if (.not. use_firn_percolation_and_compaction) then
                if (forc_t(t) > tfrz + 2._r8) then
                   bifall(c)=50._r8 + 1.7_r8*(17.0_r8)**1.5_r8
                else if (forc_t(t) > tfrz - 15._r8) then
                   bifall(c)=50._r8 + 1.7_r8*(forc_t(t) - tfrz + 15._r8)**1.5_r8
                else
                   bifall(c)=50._r8
                end if
             end if

             ! all snow falls on ground, no snow on h2osfc
             newsnow(c) = qflx_snow_grnd_col(c) * dtime

             ! update int_snow
             int_snow(c) = max(int_snow(c),h2osno(c)) !h2osno could be larger due to frost

             ! snowmelt from previous time step * dtime
             snowmelt(c) = qflx_snow_melt(c) * dtime

             ! set shape factor for accumulation of snow
             accum_factor=0.1

             if (h2osno(c) > 0.0) then

                !======================  FSCA PARAMETERIZATIONS  ======================
                ! fsca parameterization based on *changes* in swe
                ! first compute change from melt during previous time step
                if(snowmelt(c) > 0._r8) then

                   smr=min(1._r8,(h2osno(c))/(int_snow(c)))

                   frac_sno(c) = 1. - (acos(min(1._r8,(2.*smr - 1._r8)))/rpi)**(n_melt(c))

                endif

                ! update fsca by new snow event, add to previous fsca
                if (newsnow(c) > 0._r8) then
                   fsno_new = 1._r8 - (1._r8 - tanh(accum_factor*newsnow(c)))*(1._r8 - frac_sno(c))
                   frac_sno(c) = fsno_new

                   ! reset int_snow after accumulation events
                   temp_intsnow= (h2osno(c) + newsnow(c)) &
                        / (0.5*(cos(rpi*(1._r8-max(frac_sno(c),1e-6_r8))**(1./n_melt(c)))+1._r8))
                   int_snow(c) = min(1.e8_r8,temp_intsnow)
                endif

                !====================================================================

                ! for subgrid fluxes
                if (subgridflag ==1 .and. .not. urbpoi(l)) then
                   if (frac_sno(c) > 0._r8)then
                      snow_depth(c)=snow_depth(c) + newsnow(c)/(bifall(c) * frac_sno(c))
                   else
                      snow_depth(c)=0._r8
                   end if
                else
                   ! for uniform snow cover
                   snow_depth(c)=snow_depth(c)+newsnow(c)/bifall(c)
                endif

                ! use original fsca formulation (n&y 07)
                if (oldfflag == 1) then 
                   ! snow cover fraction in Niu et al. 2007
                   if(snow_depth(c) > 0.0_r8)  then
                      frac_sno(c) = tanh(snow_depth(c)/(2.5_r8*zlnd* &
                           (min(800._r8,(h2osno(c)+ newsnow(c))/snow_depth(c))/100._r8)**1._r8) )
                   endif
                   if(h2osno(c) < 1.0_r8)  then
                      frac_sno(c)=min(frac_sno(c),h2osno(c))
                   endif
                endif

             else !h2osno == 0
                ! initialize frac_sno and snow_depth when no snow present initially
                if (newsnow(c) > 0._r8) then 
                   z_avg = newsnow(c)/bifall(c)
                   fmelt=newsnow(c)
                   frac_sno(c) = tanh(accum_factor*newsnow(c))

                   ! make int_snow consistent w/ new fsno, h2osno
                   int_snow(c) = 0. !reset prior to adding newsnow below
                   temp_intsnow= (h2osno(c) + newsnow(c)) &
                        / (0.5*(cos(rpi*(1._r8-max(frac_sno(c),1e-6_r8))**(1./n_melt(c)))+1._r8))
                   int_snow(c) = min(1.e8_r8,temp_intsnow)

                   ! update snow_depth and h2osno to be consistent with frac_sno, z_avg
                   if (subgridflag ==1 .and. .not. urbpoi(l)) then
                      snow_depth(c)=z_avg/frac_sno(c)
                   else
                      snow_depth(c)=newsnow(c)/bifall(c)
                   endif
                   ! use n&y07 formulation
                   if (oldfflag == 1) then 
                      ! snow cover fraction in Niu et al. 2007
                      if(snow_depth(c) > 0.0_r8)  then
                         frac_sno(c) = tanh(snow_depth(c)/(2.5_r8*zlnd* &
                              (min(800._r8,newsnow(c)/snow_depth(c))/100._r8)**1._r8) )
                      endif
                   endif
                else
                   z_avg = 0._r8
                   snow_depth(c) = 0._r8
                   frac_sno(c) = 0._r8
                endif
             endif ! end of h2osno > 0

             ! no snow on surface water
             qflx_snow_h2osfc(c) = 0._r8

             ! update h2osno for new snow
             h2osno(c) = h2osno(c) + newsnow(c) 
             int_snow(c) = int_snow(c) + newsnow(c)

             ! update change in snow depth
             dz_snowf = (snow_depth(c) - temp_snow_depth) / dtime

          end if !end of do_capsnow construct

          ! set frac_sno_eff variable
          ! Port of CLM fractional-snow energy fix: when subgrid fluxes are on,
          ! allow fractional frac_sno_eff for all non-urban, non-lake columns
          ! (including glacier and wetland), matching soil/crop treatment.
          if (subgridflag == 1 .and. .not. urbpoi(l) .and. ltype(l) /= istdlak) then
             frac_sno_eff(c) = frac_sno(c)
          else if (frac_sno(c) > 0._r8) then
             frac_sno_eff(c) = 1._r8
          else
             frac_sno_eff(c) = 0._r8
          endif

          if (ltype(l) == istwet .and. t_grnd(c)>tfrz) then
             h2osno(c)=0._r8
             snow_depth(c)=0._r8
          end if

          ! When the snow accumulation exceeds 10 mm, initialize snow layer
          ! Currently, the water temperature for the precipitation is simply set
          ! as the surface air temperature

          newnode = 0    ! flag for when snow node will be initialized
          if (.not. use_firn_percolation_and_compaction) then
             if (snl(c) == 0 .and. qflx_snow_grnd_col(c) > 0.0_r8 .and. frac_sno(c)*snow_depth(c) >= 0.01_r8) then
                newnode = 1
                snl(c) = -1
                dz(c,0) = snow_depth(c)                       ! meter
                z(c,0) = -0.5_r8*dz(c,0)
                zi(c,-1) = -dz(c,0)
                t_soisno(c,0) = min(tfrz, forc_t(t))      ! K
                h2osoi_ice(c,0) = h2osno(c)               ! kg/m2
                h2osoi_liq(c,0) = 0._r8                   ! kg/m2
                frac_iceold(c,0) = 1._r8

                ! intitialize SNICAR variables for fresh snow:
                call aerosol_vars%Reset(column=c)
                ! call waterstate_vars%Reset(column=c)
                col_ws%snw_rds(c,0) = snw_rds_min
             end if
          else
             if (snl(c) == 0 .and. frac_sno(c)*snow_depth(c) >= 0.01_r8) then
                newnode = 1
                snl(c) = -1
                dz(c,0) = snow_depth(c)                       ! meter
                z(c,0) = -0.5_r8*dz(c,0)
                zi(c,-1) = -dz(c,0)
                t_soisno(c,0) = min(tfrz, forc_t(t))      ! K
                h2osoi_ice(c,0) = h2osno(c)               ! kg/m2
                h2osoi_liq(c,0) = 0._r8                   ! kg/m2
                frac_iceold(c,0) = 1._r8

                ! intitialize SNICAR variables for fresh snow:
                call aerosol_vars%Reset(column=c)
                ! call waterstate_vars%Reset(column=c)
                col_ws%snw_rds(c,0) = snw_rds_min
             end if             
          end if

          ! The change of ice partial density of surface node due to precipitation.
          ! Only ice part of snowfall is added here, the liquid part will be added
          ! later.

          if (snl(c) < 0 .and. newnode == 0) then
             h2osoi_ice(c,snl(c)+1) = h2osoi_ice(c,snl(c)+1)+newsnow(c)
             dz(c,snl(c)+1) = dz(c,snl(c)+1)+dz_snowf*dtime
          end if

       end do

       ! update surface water fraction (this may modify frac_sno)
       call FracH2oSfc(bounds, num_nolakec, filter_nolakec, &
             col_wf%qflx_h2osfc2topsoi, dtime)

     end associate

   end subroutine CanopyHydrology

   !-----------------------------------------------------------------------
   subroutine FracWet(numf, filter, canopystate_vars )
     !
     ! !DESCRIPTION:
     ! Determine fraction of vegetated surfaces which are wet and
     ! fraction of elai which is dry. The variable ``fwet'' is the
     ! fraction of all vegetation surfaces which are wet including
     ! stem area which contribute to evaporation. The variable ``fdry''
     ! is the fraction of elai which is dry because only leaves
     ! can transpire.  Adjusted for stem area which does not transpire.
     !
     ! !ARGUMENTS:
     integer                , intent(in)    :: numf                  ! number of filter non-lake points
     integer                , intent(in)    :: filter(numf)          ! patch filter for non-lake points
     type(canopystate_type) , intent(in)    :: canopystate_vars
     !
     ! !LOCAL VARIABLES:
     integer  :: fp,p             ! indices
     real(r8) :: vegt             ! lsai
     real(r8) :: dewmxi           ! inverse of maximum allowed dew [1/mm]
     !-----------------------------------------------------------------------

     associate(                                              & 
          frac_veg_nosno => canopystate_vars%frac_veg_nosno_patch , & ! Input:  [integer (:)]  fraction of veg not covered by snow (0/1 now) [-]
          dewmx          => canopystate_vars%dewmx_patch          , & ! Input:  [real(r8) (:) ]  Maximum allowed dew [mm]                
          elai           => canopystate_vars%elai_patch           , & ! Input:  [real(r8) (:) ]  one-sided leaf area index with burying by snow
          esai           => canopystate_vars%esai_patch           , & ! Input:  [real(r8) (:) ]  one-sided stem area index with burying by snow

          h2ocan         => veg_ws%h2ocan          , & ! Input:  [real(r8) (:) ]  total canopy water (mm H2O)             
          
          fwet           => veg_ws%fwet            , & ! Output: [real(r8) (:) ]  fraction of canopy that is wet (0 to 1) 
          fdry           => veg_ws%fdry              & ! Output: [real(r8) (:) ]  fraction of foliage that is green and dry [-] (new)
          )

       do fp = 1,numf
          p = filter(fp)
          if (frac_veg_nosno(p) == 1) then
             if (h2ocan(p) > 0._r8) then
                vegt    = frac_veg_nosno(p)*(elai(p) + esai(p))
                dewmxi  = 1.0_r8/dewmx(p)
                fwet(p) = ((dewmxi/vegt)*h2ocan(p))**0.666666666666_r8
                fwet(p) = min (fwet(p),1.0_r8)   ! Check for maximum limit of fwet
             else
                fwet(p) = 0._r8
             end if
             fdry(p) = (1._r8-fwet(p))*elai(p)/(elai(p)+esai(p))
          else
             fwet(p) = 0._r8
             fdry(p) = 0._r8
          end if
       end do

     end associate
   end subroutine FracWet

   !-----------------------------------------------------------------------
   subroutine FracH2OSfc(bounds, num_h2osfc, filter_h2osfc, &
         qflx_h2osfc2topsoi,dtime, no_update)
     !
     ! !DESCRIPTION:
     ! Determine fraction of land surfaces which are submerged  
     ! based on surface microtopography and surface water storage.
     !
     ! !USES:
     use elm_varcon      , only : rpi
     use shr_spfn_mod    , only : erf => shr_spfn_erf
     use landunit_varcon , only : istsoil, istcrop
     !
     ! !ARGUMENTS:
     type(bounds_type)     , intent(in)           :: bounds           
     integer               , intent(in)           :: num_h2osfc       ! number of column points in column filter
     integer               , intent(in)           :: filter_h2osfc(:) ! column filter 
     real(r8)              , intent(inout)        :: qflx_h2osfc2topsoi(bounds%begc:bounds%endc)     
     real(r8)              , intent(in)           :: dtime     
     integer               , intent(in), optional :: no_update        ! flag to make calculation w/o updating variables
     !
     ! !LOCAL VARIABLES:
     integer :: c,f,l,k          ! indices
     real(r8):: d,fd,dfdd        ! temporary variable for frac_h2oscs iteration
     real(r8):: sigma            ! microtopography pdf sigma in mm
     real(r8):: swc              ! surface water content in m
     real(r8):: min_h2osfc
     !-----------------------------------------------------------------------

     associate(                                 &
          micro_sigma  => col_pp%micro_sigma  , & ! Input:  [real(r8) (:)   ] microtopography pdf sigma (m)

          iwp_microrel => col_ws%iwp_microrel , & ! Input:  [real(r8) (:)   ] ice wedge polygon microtopographic relief (m)
          iwp_exclvol  => col_ws%iwp_exclvol  , & ! Input:  [real(r8) (:)   ] ice wedge polygon excluded volume (m)
          iwp_ddep     => col_ws%iwp_ddep     , & ! Input:  [real(r8) (:)   ] ice wedge polygon depression depth (m)

          h2osno       => col_ws%h2osno       , & ! Input:  [real(r8) (:)   ] snow water (mm H2O)

          h2osoi_liq   => col_ws%h2osoi_liq   , & ! Output: [real(r8) (:,:) ] liquid water (col,lyr) [kg/m2]
          h2osfc       => col_ws%h2osfc       , & ! Output: [real(r8) (:)   ] surface water (mm)
          frac_sno     => col_ws%frac_sno     , & ! Output: [real(r8) (:)   ] fraction of ground covered by snow (0 to 1)
          frac_sno_eff => col_ws%frac_sno_eff , & ! Output: [real(r8) (:)   ] eff. fraction of ground covered by snow (0 to 1)
          frac_h2osfc  => col_ws%frac_h2osfc  , & ! Output: [real(r8) (:)   ] col fractional area with surface water greater than zero
          frac_h2osfc_act => col_ws%frac_h2osfc_act & ! Output: [real(r8) (:)   ] col fractional area with surface water greater than zero
          )

       ! arbitrary lower limit on h2osfc for safer numerics...
       min_h2osfc=1.e-8_r8

       do f = 1, num_h2osfc
          c = filter_h2osfc(f)
          l = col_pp%landunit(c)
          qflx_h2osfc2topsoi(c) = 0._r8
          ! h2osfc only calculated for soil vegetated land units
          if (col_pp%is_soil(c) .or. col_pp%is_crop(c)) then

             !  Use newton-raphson method to iteratively determine frac_h20sfc
             !  based on amount of surface water storage (h2osfc) and
             !  microtopography variability (micro_sigma) if nonpolygonal, or
             !  amount of surface water (h2osfc) and microtopographic attributes
             !  (iwp_microrel, iwp_exclvol) if polygonal tundra

             if (h2osfc(c) > min_h2osfc) then
                ! a cutoff is needed for numerical reasons...(nonconvergence after 5 iterations)

                if (lun_pp%ispolygon(l)) then
                    ! calculate water depth and inundation fraction if column is polygonal
                    swc = h2osfc(c)/1000_r8 ! convert to m

                    if (swc > iwp_microrel(c) - iwp_exclvol(c)) then
                        d = swc + iwp_exclvol(c)
                    else
                        d = swc + iwp_exclvol(c)
                        do k=1,10
                            fd = (2_r8*iwp_exclvol(c) - iwp_microrel(c)) * (d/iwp_microrel(c))**3_r8 &
                                 + (2_r8*iwp_microrel(c) - 3_r8*iwp_exclvol(c)) * (d/iwp_microrel(c))**2_r8 &
                                 - swc
                            dfdd = (3_r8/iwp_microrel(c)) * (2_r8*iwp_exclvol(c) - iwp_microrel(c)) * (d/iwp_microrel(c))**2_r8 &
                                   + (2_r8/iwp_microrel(c)) * (2_r8*iwp_microrel(c) - 3_r8*iwp_exclvol(c)) * (d/iwp_microrel(c))
                            if (dfdd < 1.0e-12_r8) then
                              write(iulog,*) "careful! getting close to dividing by 0..."
                            end if
                            d = d - fd/dfdd
                        enddo
                    endif

                    !--  update the submerged areal fraction using the new d value
                    frac_h2osfc(c) = (3_r8/iwp_microrel(c)) * (2_r8*iwp_exclvol(c) - iwp_microrel(c)) * (d/iwp_microrel(c))**2_r8 &
                                     + (2_r8/iwp_microrel(c)) * (2_r8*iwp_microrel(c) - 3_r8*iwp_exclvol(c)) * (d/iwp_microrel(c))

                else ! calculate water depth and inudation fraction if column is non-polygonal
                    d=0.0
                    sigma=1.0e3_r8 * micro_sigma(c) ! convert to mm
                    do k=1,10
                       fd = 0.5*d*(1.0_r8+erf(d/(sigma*sqrt(2.0)))) &
                            +sigma/sqrt(2.0*rpi)*exp(-d**2/(2.0*sigma**2)) &
                            -h2osfc(c)
                       dfdd = 0.5*(1.0_r8+erf(d/(sigma*sqrt(2.0))))

                       d = d - fd/dfdd
                    enddo
                    !--  update the submerged areal fraction using the new d value
                    frac_h2osfc(c) = 0.5*(1.0_r8+erf(d/(sigma*sqrt(2.0))))
                endif ! end if polygonal test
             else ! if h2osfc(c) <= min_h2osfc
                frac_h2osfc(c) = 0._r8
                h2osoi_liq(c,1) = h2osoi_liq(c,1) + h2osfc(c)
                qflx_h2osfc2topsoi(c) = h2osfc(c)/dtime                
                h2osfc(c)=0._r8
             endif
             
             frac_h2osfc_act(c) = frac_h2osfc(c)

             if (.not. present(no_update)) then

                ! adjust fh2o, fsno when sum is greater than zero
                if (frac_sno(c) > (1._r8 - frac_h2osfc(c)) .and. h2osno(c) > 0) then

                   if (frac_h2osfc(c) > 0.01_r8) then             
                      frac_h2osfc(c) = max(1.0_r8 - frac_sno(c),0.01_r8)
                      frac_sno(c) = 1.0_r8 - frac_h2osfc(c)
                   else
                      frac_sno(c) = 1.0_r8 - frac_h2osfc(c)
                   endif
                   frac_sno_eff(c)=frac_sno(c)

                endif
             endif ! end of no_update construct

          else !if landunit not istsoil/istcrop, set frac_h2osfc to zero

             frac_h2osfc(c) = 0._r8
             frac_h2osfc_act(c) = 0._r8
             
          endif

       end do

     end associate

   end subroutine FracH2OSfc

end module CanopyHydrologyMod
