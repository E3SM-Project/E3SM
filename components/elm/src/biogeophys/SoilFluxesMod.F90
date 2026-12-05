module SoilFluxesMod
  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Updates surface fluxes based on the new ground temperature.
  !
  ! !USES:
  use shr_kind_mod	, only : r8 => shr_kind_r8
  use shr_log_mod	, only : errMsg => shr_log_errMsg
  use decompMod		, only : bounds_type
  use abortutils	, only : endrun
  use elm_varctl	, only : iulog, use_firn_percolation_and_compaction, use_finetop_rad
  use perf_mod, only: t_startf, t_stopf
  use elm_varpar	, only : nlevsno, nlevgrnd, nlevurb, max_patch_per_col
  use atm2lndType	, only : atm2lnd_type
  use CanopyStateType   , only : canopystate_type
  use EnergyFluxType    , only : energyflux_type
  use SolarAbsorbedType , only : solarabs_type
  use TopounitDataType  , only : top_af
  use LandunitType	   , only : lun_pp
  use ColumnType	      , only : col_pp
  use ColumnDataType    , only : col_es, col_ef, col_ws
  use VegetationType    , only : veg_pp
  use VegetationDataType, only : veg_ef, veg_wf
  use GridcellType      , only : grc_pp

  use timeinfoMod , only : dtime_mod
  !
  ! !PUBLIC TYPES:
  implicit none
  save
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: SoilFluxes   ! Calculate soil/snow and ground temperatures
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  subroutine SoilFluxes (bounds, num_urbanl, filter_urbanl, &
       num_nolakec, filter_nolakec, num_nolakep, filter_nolakep, &
       atm2lnd_vars, solarabs_vars, canopystate_vars, &
       energyflux_vars)
    !
    ! !DESCRIPTION:
    ! Update surface fluxes based on the new ground temperature
    !
    ! !USES:
      !$acc routine seq
    use elm_varcon       , only : hvap, cpair, grav, vkc, tfrz, sb
    use landunit_varcon  , only : istsoil, istcrop
    use column_varcon    , only : icol_roof, icol_sunwall, icol_shadewall, icol_road_perv
    use subgridAveMod    , only : p2c
    use shr_const_mod      , only : SHR_CONST_PI
    !
    ! !ARGUMENTS:
    type(bounds_type)      , intent(in)    :: bounds
    integer                , intent(in)    :: num_nolakec                      ! number of column non-lake points in column filter
    integer                , intent(in)    :: filter_nolakec(:)                ! column filter for non-lake points
    integer                , intent(in)    :: num_urbanl                       ! number of urban landunits in clump
    integer                , intent(in)    :: filter_urbanl(:)                 ! urban landunit filter
    integer                , intent(in)    :: num_nolakep                      ! number of column non-lake points in pft filter
    integer                , intent(in)    :: filter_nolakep(:)                ! patch filter for non-lake points
    type(atm2lnd_type)     , intent(in)    :: atm2lnd_vars
    type(solarabs_type)    , intent(in)    :: solarabs_vars
    type(canopystate_type) , intent(in)    :: canopystate_vars
    type(energyflux_type)  , intent(inout) :: energyflux_vars
    real(r8) :: dtime                                              ! land model time step (sec)
    real(r8) :: slope_rad, deg2rad

    !
    ! !LOCAL VARIABLES:
    integer  :: p,c,t,g,j,pi,l                                     ! indices
    integer  :: fc,fp                                              ! lake filtered column and pft indices
    real(r8) :: egsmax(bounds%begc:bounds%endc)                    ! max. evaporation which soil can provide at one time step
    real(r8) :: egirat(bounds%begc:bounds%endc)                    ! ratio of topsoil_evap_tot : egsmax
    real(r8) :: tinc(bounds%begc:bounds%endc)                      ! temperature difference of two time step
    real(r8) :: sumwt(bounds%begc:bounds%endc)                     ! temporary
    real(r8) :: evaprat(bounds%begp:bounds%endp)                   ! ratio of qflx_evap_soi/topsoil_evap_tot
    real(r8) :: save_qflx_evap_soi                                 ! temporary storage for qflx_evap_soi
    real(r8) :: topsoil_evap_tot(bounds%begc:bounds%endc)          ! column-level total evaporation from top soil layer
    real(r8) :: eflx_lwrad_del(bounds%begp:bounds%endp)            ! update due to eflx_lwrad
    real(r8) :: t_grnd0(bounds%begc:bounds%endc)                   ! t_grnd of previous time step
    real(r8) :: lw_grnd
    real(r8) :: fsno_eff
    real(r8) :: temp

    !-----------------------------------------------------------------------

    associate(                                                                &
         eflx_h2osfc_to_snow_col => col_ef%eflx_h2osfc_to_snow , & ! Input:  [real(r8) (:)   ]  col snow melt to h2osfc heat flux (W/m**2)
         forc_lwrad              => top_af%lwrad                            , & ! Input:  [real(r8) (:)   ]  downward infrared (longwave) radiation (W/m**2)

         frac_veg_nosno          => canopystate_vars%frac_veg_nosno_patch   , & ! Input:  [integer (:)    ]  fraction of veg not covered by snow (0/1 now) [-]

         frac_sno_eff            => col_ws%frac_sno_eff        , & ! Input:  [real(r8) (:)   ]  eff. fraction of ground covered by snow (0 to 1)
         frac_sno                => col_ws%frac_sno            , & ! Input:  [real(r8) (:)   ]  fraction of ground covered by snow (0 to 1)
         frac_h2osfc             => col_ws%frac_h2osfc         , & ! Input:  [real(r8) (:)   ]  fraction of ground covered by surface water (0 to 1)
         do_capsnow              => col_ws%do_capsnow          , & ! Input:  [logical  (:)   ]  true => do snow capping
         h2osfc                  => col_ws%h2osfc              , & ! Input:  [real(r8) (:)   ]  surface water (mm)
         h2osoi_ice              => col_ws%h2osoi_ice          , & ! Input:  [real(r8) (:,:) ]  ice lens (kg/m2) (new)
         h2osoi_liq              => col_ws%h2osoi_liq          , & ! Input:  [real(r8) (:,:) ]  liquid water (kg/m2) (new)

         sabg_soil               => solarabs_vars%sabg_soil_patch           , & ! Input:  [real(r8) (:)   ]  solar radiation absorbed by soil (W/m**2)
         sabg_snow               => solarabs_vars%sabg_snow_patch           , & ! Input:  [real(r8) (:)   ]  solar radiation absorbed by snow (W/m**2)
         sabg                    => solarabs_vars%sabg_patch                , & ! Input:  [real(r8) (:)   ]  solar radiation absorbed by ground (W/m**2)

         emg                     => col_es%emg                , & ! Input:  [real(r8) (:)   ]  ground emissivity
         t_h2osfc                => col_es%t_h2osfc           , & ! Input:  [real(r8) (:)   ]  surface water temperature (K)
         tssbef                  => col_es%t_ssbef            , & ! Input:  [real(r8) (:,:) ]  soil/snow temperature before update (K)
         t_h2osfc_bef            => col_es%t_h2osfc_bef       , & ! Input:  [real(r8) (:)   ]  saved surface water temperature (K)
         t_grnd                  => col_es%t_grnd             , & ! Input:  [real(r8) (:)   ]  ground temperature (Kelvin)
         t_soisno                => col_es%t_soisno           , & ! Input:  [real(r8) (:,:) ]  soil temperature (Kelvin)
         xmf                     => col_ef%xmf                , & ! Input:  [real(r8) (:)   ]
         xmf_h2osfc              => col_ef%xmf_h2osfc         , & ! Input:  [real(r8) (:)   ]
         fact                    => col_es%fact               , & ! Input:  [real(r8) (:)   ]
         c_h2osfc                => col_es%c_h2osfc           , & ! Input:  [real(r8) (:)   ]

         htvp                    => col_ef%htvp                , & ! Input:  [real(r8) (:)   ]  latent heat of vapor of water (or sublimation) [j/kg]
         eflx_building_heat      => col_ef%eflx_building_heat  , & ! Input:  [real(r8) (:)   ]  heat flux from urban building interior to walls, roof
         eflx_wasteheat_patch    => veg_ef%eflx_wasteheat    , & ! Input:  [real(r8) (:)   ]  sensible heat flux from urban heating/cooling sources of waste heat (W/m**2)
         eflx_heat_from_ac_patch => veg_ef%eflx_heat_from_ac , & ! Input:  [real(r8) (:)   ]  sensible heat flux put back into canyon due to removal by AC (W/m**2)
         eflx_traffic_patch      => veg_ef%eflx_traffic      , & ! Input:  [real(r8) (:)   ]  traffic sensible heat flux (W/m**2)
         dlrad                   => veg_ef%dlrad             , & ! Input:  [real(r8) (:)   ]  downward longwave radiation below the canopy [W/m2]
         ulrad                   => veg_ef%ulrad             , & ! Input:  [real(r8) (:)   ]  upward longwave radiation above the canopy [W/m2]
         cgrnds                  => veg_ef%cgrnds            , & ! Input:  [real(r8) (:)   ]  deriv, of soil sensible heat flux wrt soil temp [w/m2/k]
         cgrndl                  => veg_ef%cgrndl            , & ! Input:  [real(r8) (:)   ]  deriv of soil latent heat flux wrt soil temp [w/m**2/k]

         qflx_evap_can           => veg_wf%qflx_evap_can      , & ! Output: [real(r8) (:)   ]  evaporation from leaves and stems (mm H2O/s) (+ = to atm)
         qflx_evap_soi           => veg_wf%qflx_evap_soi      , & ! Output: [real(r8) (:)   ]  soil evaporation (mm H2O/s) (+ = to atm)
         qflx_evap_veg           => veg_wf%qflx_evap_veg      , & ! Output: [real(r8) (:)   ]  vegetation evaporation (mm H2O/s) (+ = to atm)
         qflx_tran_veg           => veg_wf%qflx_tran_veg      , & ! Output: [real(r8) (:)   ]  vegetation transpiration (mm H2O/s) (+ = to atm)
         qflx_snwcp_liq          => veg_wf%qflx_snwcp_liq     , & ! Output: [real(r8) (:)   ]  excess rainfall due to snow capping (mm H2O /s)
         qflx_snwcp_ice          => veg_wf%qflx_snwcp_ice     , & ! Output: [real(r8) (:)   ]  excess snowfall due to snow capping (mm H2O /s)
         qflx_evap_tot           => veg_wf%qflx_evap_tot      , & ! Output: [real(r8) (:)   ]  qflx_evap_soi + qflx_evap_veg + qflx_tran_veg
         qflx_evap_grnd          => veg_wf%qflx_evap_grnd     , & ! Output: [real(r8) (:)   ]  ground surface evaporation rate (mm H2O/s) [+]
         qflx_sub_snow           => veg_wf%qflx_sub_snow      , & ! Output: [real(r8) (:)   ]  sublimation rate from snow pack (mm H2O /s) [+]
         qflx_dew_snow           => veg_wf%qflx_dew_snow      , & ! Output: [real(r8) (:)   ]  surface dew added to snow pack (mm H2O /s) [+]
         qflx_dew_grnd           => veg_wf%qflx_dew_grnd      , & ! Output: [real(r8) (:)   ]  ground surface dew formation (mm H2O /s) [+]
         qflx_ev_snow            => veg_wf%qflx_ev_snow       , & ! Output: [real(r8) (:)   ]  evaporation flux from snow (W/m**2) [+ to atm]
         qflx_ev_soil            => veg_wf%qflx_ev_soil       , & ! Output: [real(r8) (:)   ]  evaporation flux from soil (W/m**2) [+ to atm]
         qflx_ev_h2osfc          => veg_wf%qflx_ev_h2osfc     , & ! Output: [real(r8) (:)   ]  evaporation flux from soil (W/m**2) [+ to atm]

         eflx_sh_grnd            => veg_ef%eflx_sh_grnd      , & ! Output: [real(r8) (:)   ]  sensible heat flux from ground (W/m**2) [+ to atm]
         eflx_sh_veg             => veg_ef%eflx_sh_veg       , & ! Output: [real(r8) (:)   ]  sensible heat flux from leaves (W/m**2) [+ to atm]
         eflx_soil_grnd          => veg_ef%eflx_soil_grnd    , & ! Output: [real(r8) (:)   ]  soil heat flux (W/m**2) [+ = into soil]
         eflx_soil_grnd_u        => veg_ef%eflx_soil_grnd_u  , & ! Output: [real(r8) (:)   ]  urban soil heat flux (W/m**2) [+ = into soil]
         eflx_soil_grnd_r        => veg_ef%eflx_soil_grnd_r  , & ! Output: [real(r8) (:)   ]  rural soil heat flux (W/m**2) [+ = into soil]
         eflx_sh_tot             => veg_ef%eflx_sh_tot       , & ! Output: [real(r8) (:)   ]  total sensible heat flux (W/m**2) [+ to atm]
         eflx_sh_tot_u           => veg_ef%eflx_sh_tot_u     , & ! Output: [real(r8) (:)   ]  urban total sensible heat flux (W/m**2) [+ to atm]
         eflx_sh_tot_r           => veg_ef%eflx_sh_tot_r     , & ! Output: [real(r8) (:)   ]  rural total sensible heat flux (W/m**2) [+ to atm]
         eflx_lh_tot             => veg_ef%eflx_lh_tot       , & ! Output: [real(r8) (:)   ]  total latent heat flux (W/m**2)  [+ to atm]
         eflx_lh_tot_u           => veg_ef%eflx_lh_tot_u     , & ! Output: [real(r8) (:)   ]  urban total latent heat flux (W/m**2)  [+ to atm]
         eflx_lh_tot_r           => veg_ef%eflx_lh_tot_r     , & ! Output: [real(r8) (:)   ]  rural total latent heat flux (W/m**2)  [+ to atm]
         eflx_lwrad_out          => veg_ef%eflx_lwrad_out    , & ! Output: [real(r8) (:)   ]  emitted infrared (longwave) radiation (W/m**2)
         eflx_lwrad_net          => veg_ef%eflx_lwrad_net    , & ! Output: [real(r8) (:)   ]  net infrared (longwave) rad (W/m**2) [+ = to atm]
         eflx_lwrad_net_r        => veg_ef%eflx_lwrad_net_r  , & ! Output: [real(r8) (:)   ]  rural net infrared (longwave) rad (W/m**2) [+ = to atm]
         eflx_lwrad_out_r        => veg_ef%eflx_lwrad_out_r  , & ! Output: [real(r8) (:)   ]  rural emitted infrared (longwave) rad (W/m**2)
         eflx_lwrad_net_u        => veg_ef%eflx_lwrad_net_u  , & ! Output: [real(r8) (:)   ]  urban net infrared (longwave) rad (W/m**2) [+ = to atm]
         eflx_lwrad_out_u        => veg_ef%eflx_lwrad_out_u  , & ! Output: [real(r8) (:)   ]  urban emitted infrared (longwave) rad (W/m**2)
         eflx_lh_vege            => veg_ef%eflx_lh_vege      , & ! Output: [real(r8) (:)   ]  veg evaporation heat flux (W/m**2) [+ to atm]
         eflx_lh_vegt            => veg_ef%eflx_lh_vegt      , & ! Output: [real(r8) (:)   ]  veg transpiration heat flux (W/m**2) [+ to atm]
         eflx_lh_grnd            => veg_ef%eflx_lh_grnd      , & ! Output: [real(r8) (:)   ]  ground evaporation heat flux (W/m**2) [+ to atm]
         errsoi_col              => col_ef%errsoi            , & ! Output: [real(r8) (:)   ]  column-level soil/lake energy conservation error (W/m**2)
         errsoi_patch            => veg_ef%errsoi            , & ! Output: [real(r8) (:)   ]  pft-level soil/lake energy conservation error (W/m**2)
         slope_deg               => grc_pp%slope_deg           &
         )

      deg2rad = SHR_CONST_PI/180._r8

         dtime = dtime_mod
      call t_startf('bgp2_loop_1')
      do fc = 1,num_nolakec
         c = filter_nolakec(fc)
         j = col_pp%snl(c)+1

         ! Calculate difference in soil temperature from last time step, for
         ! flux corrections

         if (col_pp%snl(c) < 0) then
            t_grnd0(c) = frac_sno_eff(c) * tssbef(c,col_pp%snl(c)+1) &
                 + (1 - frac_sno_eff(c) - frac_h2osfc(c)) * tssbef(c,1) &
                 + frac_h2osfc(c) * t_h2osfc_bef(c)
         else
            t_grnd0(c) = (1 - frac_h2osfc(c)) * tssbef(c,1) + frac_h2osfc(c) * t_h2osfc_bef(c)
         endif

         tinc(c) = t_grnd(c) - t_grnd0(c)

         ! Determine ratio of topsoil_evap_tot

         egsmax(c) = (h2osoi_ice(c,j)+h2osoi_liq(c,j)) / dtime

         ! added to trap very small negative soil water,ice

         if (egsmax(c) < 0._r8) then
            egsmax(c) = 0._r8
         end if
      end do

      ! A preliminary pft loop to determine if corrections are required for
      ! excess evaporation from the top soil layer... Includes new logic
      ! to distribute the corrections between patches on the basis of their
      ! evaporative demands.
      ! egirat holds the ratio of demand to availability if demand is
      ! greater than availability, or 1.0 otherwise.
      ! Correct fluxes to present soil temperature

      do fp = 1,num_nolakep
         p = filter_nolakep(fp)
         c = veg_pp%column(p)
         eflx_sh_grnd(p) = eflx_sh_grnd(p) + tinc(c)*cgrnds(p)
         qflx_evap_soi(p) = qflx_evap_soi(p) + tinc(c)*cgrndl(p)

         ! set ev_snow, ev_soil for urban landunits here
         l = veg_pp%landunit(p)
         if (lun_pp%urbpoi(l)) then
            qflx_ev_snow(p) = qflx_evap_soi(p)
            qflx_ev_soil(p) = 0._r8
            qflx_ev_h2osfc(p) = 0._r8
         else
            qflx_ev_snow(p) = qflx_ev_snow(p) + tinc(c)*cgrndl(p)
            qflx_ev_soil(p) = qflx_ev_soil(p) + tinc(c)*cgrndl(p)
            qflx_ev_h2osfc(p) = qflx_ev_h2osfc(p) + tinc(c)*cgrndl(p)
         endif
      end do

      ! Set the column-average qflx_evap_soi as the weighted average over all patches
      ! but only count the patches that are evaporating

      do fc = 1,num_nolakec
         c = filter_nolakec(fc)
         topsoil_evap_tot(c) = 0._r8
         sumwt(c) = 0._r8
      end do

      do pi = 1,max_patch_per_col
         do fc = 1,num_nolakec
            c = filter_nolakec(fc)
            if ( pi <= col_pp%npfts(c) ) then
               p = col_pp%pfti(c) + pi - 1
               if (veg_pp%active(p)) then
                  topsoil_evap_tot(c) = topsoil_evap_tot(c) + qflx_evap_soi(p) * veg_pp%wtcol(p)
               end if
            end if
         end do
      end do

      call t_stopf('bgp2_loop_1')
      call t_startf('bgp2_loop_2')
      ! Calculate ratio for rescaling pft-level fluxes to meet availability

      do fc = 1,num_nolakec
         c = filter_nolakec(fc)
         if (topsoil_evap_tot(c) > egsmax(c)) then
            egirat(c) = (egsmax(c)/topsoil_evap_tot(c))
         else
            egirat(c) = 1.0_r8
         end if
      end do

      do fp = 1,num_nolakep
         p = filter_nolakep(fp)
         c = veg_pp%column(p)
         l = veg_pp%landunit(p)
         t = veg_pp%topounit(p)
         g = veg_pp%gridcell(p)
         j = col_pp%snl(c)+1

         ! Correct soil fluxes for possible evaporation in excess of top layer water
         ! excess energy is added to the sensible heat flux from soil

         if (egirat(c) < 1.0_r8) then
            save_qflx_evap_soi = qflx_evap_soi(p)
            qflx_evap_soi(p) = qflx_evap_soi(p) * egirat(c)
            eflx_sh_grnd(p) = eflx_sh_grnd(p) + (save_qflx_evap_soi - qflx_evap_soi(p))*htvp(c)
            qflx_ev_snow(p) = qflx_ev_snow(p) * egirat(c)
            qflx_ev_soil(p) = qflx_ev_soil(p) * egirat(c)
            qflx_ev_h2osfc(p) = qflx_ev_h2osfc(p) * egirat(c)
         end if

         ! Ground heat flux

         if (.not. lun_pp%urbpoi(l)) then
            lw_grnd=(frac_sno_eff(c)*tssbef(c,col_pp%snl(c)+1)**4 &
                 +(1._r8-frac_sno_eff(c)-frac_h2osfc(c))*tssbef(c,1)**4 &
                 +frac_h2osfc(c)*t_h2osfc_bef(c)**4)
            
            if (use_finetop_rad) then
               slope_rad = slope_deg(g) * deg2rad
               eflx_soil_grnd(p) = ((1._r8- frac_sno_eff(c))*sabg_soil(p) + frac_sno_eff(c)*sabg_snow(p)) + dlrad(p) &
                    + (1-frac_veg_nosno(p))*emg(c)*forc_lwrad(t) &
                    - emg(c)*sb*lw_grnd/cos(slope_rad)- emg(c)*sb*t_grnd0(c)**3*(4._r8*tinc(c))/cos(slope_rad) &
                    - (eflx_sh_grnd(p)+qflx_evap_soi(p)*htvp(c))
            else
               eflx_soil_grnd(p) = ((1._r8- frac_sno_eff(c))*sabg_soil(p) + frac_sno_eff(c)*sabg_snow(p)) + dlrad(p) &
                    + (1-frac_veg_nosno(p))*emg(c)*forc_lwrad(t) &
                    - emg(c)*sb*lw_grnd - emg(c)*sb*t_grnd0(c)**3*(4._r8*tinc(c)) &
                    - (eflx_sh_grnd(p)+qflx_evap_soi(p)*htvp(c))
            endif

            if (veg_pp%is_on_soil_col(p) .or. veg_pp%is_on_crop_col(p)) then
               eflx_soil_grnd_r(p) = eflx_soil_grnd(p)
            end if
         else
            ! For all urban columns we use the net longwave radiation (eflx_lwrad_net) since
            ! the term (emg*sb*tssbef(col_pp%snl+1)**4) is not the upward longwave flux because of
            ! interactions between urban columns.

            eflx_lwrad_del(p) = 4._r8*emg(c)*sb*t_grnd0(c)**3*tinc(c)

            ! Include transpiration term because needed for pervious road
            ! and wasteheat and traffic flux
            eflx_soil_grnd(p) = sabg(p) + dlrad(p) &
                - eflx_lwrad_net(p) - eflx_lwrad_del(p) &
                - (eflx_sh_grnd(p) + qflx_evap_soi(p)*htvp(c) + qflx_tran_veg(p)*hvap) &
                + eflx_wasteheat_patch(p) + eflx_heat_from_ac_patch(p) + eflx_traffic_patch(p)
            eflx_soil_grnd_u(p) = eflx_soil_grnd(p)
         end if

         ! Total fluxes (vegetation + ground)

         eflx_sh_tot(p) = eflx_sh_veg(p) + eflx_sh_grnd(p)
         qflx_evap_tot(p) = qflx_evap_veg(p) + qflx_evap_soi(p)
         eflx_lh_tot(p)= hvap*qflx_evap_veg(p) + htvp(c)*qflx_evap_soi(p)
         if (veg_pp%is_on_soil_col(p) .or. veg_pp%is_on_crop_col(p)) then
            eflx_lh_tot_r(p)= eflx_lh_tot(p)
            eflx_sh_tot_r(p)= eflx_sh_tot(p)
         else if (lun_pp%urbpoi(l)) then
            eflx_lh_tot_u(p)= eflx_lh_tot(p)
            eflx_sh_tot_u(p)= eflx_sh_tot(p)
         end if

         ! Assign ground evaporation to sublimation from soil ice or to dew
         ! on snow or ground

         qflx_evap_grnd(p) = 0._r8
         qflx_sub_snow(p) = 0._r8
         qflx_dew_snow(p) = 0._r8
         qflx_dew_grnd(p) = 0._r8

         if (qflx_ev_snow(p) >= 0._r8) then
            ! for evaporation partitioning between liquid evap and ice sublimation,
            ! use the ratio of liquid to (liquid+ice) in the top layer to determine split
            if ((h2osoi_liq(c,j)+h2osoi_ice(c,j)) > 0.) then
               qflx_evap_grnd(p) = max(qflx_ev_snow(p)*(h2osoi_liq(c,j)/(h2osoi_liq(c,j)+h2osoi_ice(c,j))), 0._r8)
            else
               qflx_evap_grnd(p) = 0.
            end if
            qflx_sub_snow(p) = qflx_ev_snow(p) - qflx_evap_grnd(p)
         else
            if (t_grnd(c) < tfrz) then
               qflx_dew_snow(p) = abs(qflx_ev_snow(p))
            else
               qflx_dew_grnd(p) = abs(qflx_ev_snow(p))
            end if
         end if

         ! Update the pft-level qflx_snwcp
         ! This was moved in from Hydrology2 to keep all pft-level
         ! calculations out of Hydrology2

         if (col_pp%snl(c) < 0 .and. do_capsnow(c) .and. .not. use_firn_percolation_and_compaction) then
            qflx_snwcp_liq(p) = qflx_snwcp_liq(p)+frac_sno_eff(c)*qflx_dew_grnd(p)
            qflx_snwcp_ice(p) = qflx_snwcp_ice(p)+frac_sno_eff(c)*qflx_dew_snow(p)
         end if

         ! Variables needed by history tape

         qflx_evap_can(p)  = qflx_evap_veg(p) - qflx_tran_veg(p)
         eflx_lh_vege(p)   = (qflx_evap_veg(p) - qflx_tran_veg(p)) * hvap
         eflx_lh_vegt(p)   = qflx_tran_veg(p) * hvap
         eflx_lh_grnd(p)   = qflx_evap_soi(p) * htvp(c)

      end do
      call t_stopf('bgp2_loop_2')

      call t_startf('bgp2_loop_3')
      ! Soil Energy balance check

      do fp = 1,num_nolakep
         p = filter_nolakep(fp)
         c = veg_pp%column(p)
         errsoi_patch(p) = eflx_soil_grnd(p) - xmf(c) - xmf_h2osfc(c) &
         - frac_h2osfc(c)*(t_h2osfc(c)-t_h2osfc_bef(c)) &
              *(c_h2osfc(c)/dtime)
         errsoi_patch(p) =  errsoi_patch(p)+eflx_h2osfc_to_snow_col(c)
         ! For urban sunwall, shadewall, and roof columns, the "soil" energy balance check
         ! must include the heat flux from the interior of the building.
         if (col_pp%itype(c) == icol_sunwall .or. col_pp%itype(c) == icol_shadewall .or. col_pp%itype(c) == icol_roof) then
            errsoi_patch(p) = errsoi_patch(p) + eflx_building_heat(c)
         end if
      end do
      do j = -nlevsno+1,nlevgrnd
         do fp = 1,num_nolakep
            p = filter_nolakep(fp)
            c = veg_pp%column(p)

            if ((col_pp%itype(c) /= icol_sunwall .and. col_pp%itype(c) /= icol_shadewall &
                 .and. col_pp%itype(c) /= icol_roof) .or. ( j <= nlevurb)) then
               ! area weight heat absorbed by snow layers
               if (j >= col_pp%snl(c)+1 .and. j < 1) then
                       errsoi_patch(p) = errsoi_patch(p) &
                         - frac_sno_eff(c)*(t_soisno(c,j)-tssbef(c,j))/fact(c,j)
                end if

                if (j >= 1) then
                       temp = t_soisno(c,j)-tssbef(c,j)
                       temp = temp/fact(c,j)
                       errsoi_patch(p) = errsoi_patch(p) - temp
                end if

            end if
         end do
      end do
      call t_stopf('bgp2_loop_3')

      call t_startf('bgp2_loop_4')
      ! Outgoing long-wave radiation from vegetation + ground
      ! For conservation we put the increase of ground longwave to outgoing
      ! For urban patches, ulrad=0 and (1-fracveg_nosno)=1, and eflx_lwrad_out and eflx_lwrad_net
      ! are calculated in UrbanRadiation. The increase of ground longwave is added directly
      ! to the outgoing longwave and the net longwave.

      do fp = 1,num_nolakep
         p = filter_nolakep(fp)
         c = veg_pp%column(p)
         l = veg_pp%landunit(p)
         t = veg_pp%topounit(p)
         g = veg_pp%gridcell(p)
         j = col_pp%snl(c)+1

         if (.not. lun_pp%urbpoi(l)) then
            lw_grnd=(frac_sno_eff(c)*tssbef(c,col_pp%snl(c)+1)**4 &
                 +(1._r8-frac_sno_eff(c)-frac_h2osfc(c))*tssbef(c,1)**4 &
                 +frac_h2osfc(c)*t_h2osfc_bef(c)**4)

            if (use_finetop_rad) then
               slope_rad = slope_deg(g) * deg2rad
               eflx_lwrad_out(p) = ulrad(p) &
                    + (1-frac_veg_nosno(p))*(1.-emg(c))*forc_lwrad(t) &
                    + (1-frac_veg_nosno(p))*emg(c)*sb*lw_grnd / cos(slope_rad) &
                    + 4._r8*emg(c)*sb*t_grnd0(c)**3*tinc(c) / cos(slope_rad)
            else
               eflx_lwrad_out(p) = ulrad(p) &
                    + (1-frac_veg_nosno(p))*(1.-emg(c))*forc_lwrad(t) &
                    + (1-frac_veg_nosno(p))*emg(c)*sb*lw_grnd &
                    + 4._r8*emg(c)*sb*t_grnd0(c)**3*tinc(c)
            endif

            eflx_lwrad_net(p) = eflx_lwrad_out(p) - forc_lwrad(t)
            if (veg_pp%is_on_soil_col(p) .or. veg_pp%is_on_crop_col(p)) then
               eflx_lwrad_net_r(p) = eflx_lwrad_out(p) - forc_lwrad(t)
               eflx_lwrad_out_r(p) = eflx_lwrad_out(p)
            end if
         else
            eflx_lwrad_out(p) = eflx_lwrad_out(p) + eflx_lwrad_del(p)
            eflx_lwrad_net(p) = eflx_lwrad_net(p) + eflx_lwrad_del(p)
            eflx_lwrad_net_u(p) = eflx_lwrad_net_u(p) + eflx_lwrad_del(p)
            eflx_lwrad_out_u(p) = eflx_lwrad_out(p)
         end if
      end do

      ! lake balance for errsoi is not over pft
      ! therefore obtain column-level radiative temperature

      call p2c(bounds, num_nolakec, filter_nolakec, &
           errsoi_patch(bounds%begp:bounds%endp), &
           errsoi_col(bounds%begc:bounds%endc))

      ! DBGSOI begin: diagnose the soil energy balance error (temporary)
      call dbgsoi_print(bounds, num_nolakec, filter_nolakec, egirat, tinc, t_grnd0, dtime)
      ! DBGSOI end

      call t_stopf('bgp2_loop_4')

    end associate

  end subroutine SoilFluxes

  !------------------------------------------------------------------------
  ! DBGSOI begin: temporary diagnostics for the soil energy balance error
  subroutine dbgsoi_print(bounds, num_nolakec, filter_nolakec, egirat, tinc, t_grnd0, dtime)
    !
    ! Every 48 steps, print per clump the number of columns with |errsoi_col| above
    ! 1e-5 and 5e-5 and the largest |errsoi_col|. For every column with
    ! |errsoi_col| > dbg_thresh, print each term of errsoi_col (see the
    ! "Soil Energy balance check" loop in SoilFluxes) and each patch.
    !
    ! errsoi_col = sum_{p: wtcol>0} wtcol(p)*errsoi_patch(p)               (p2c_1d_filter)
    ! errsoi_patch(p) = eflx_soil_grnd(p) - xmf - xmf_h2osfc - h2osfc_stor
    !                   + eflx_h2osfc_to_snow - sno_stor - soi_stor [+ building heat]
    !
    use elm_time_manager , only : get_nstep
    use decompMod        , only : ldecomp
    use LandunitType     , only : lun_pp
    !
    type(bounds_type), intent(in) :: bounds
    integer , intent(in) :: num_nolakec
    integer , intent(in) :: filter_nolakec(:)
    real(r8), intent(in) :: egirat(bounds%begc:)
    real(r8), intent(in) :: tinc(bounds%begc:)
    real(r8), intent(in) :: t_grnd0(bounds%begc:)
    real(r8), intent(in) :: dtime
    !
    real(r8), parameter :: dbg_thresh = 7.e-5_r8
    integer  :: fc, c, p, g, l, j, nstep, n1, n5
    real(r8) :: emax, sno_stor, soi_stor, h2osfc_stor, sumw_all, sumw_act
    real(r8) :: flx_all, flx_act, gnet_act
    !-----------------------------------------------------------------------


    nstep = get_nstep()

    ! ---- summary every 48 steps (daily)
    if (mod(nstep, 48) == 0) then
       n1 = 0; n5 = 0; emax = 0._r8
       do fc = 1, num_nolakec
          c = filter_nolakec(fc)
          if (abs(col_ef%errsoi(c)) > 1.e-5_r8) n1 = n1 + 1
          if (abs(col_ef%errsoi(c)) > 5.e-5_r8) n5 = n5 + 1
          emax = max(emax, abs(col_ef%errsoi(c)))
       end do
       if (n1 > 0) then
          write(iulog,'(a,i8,a,i8,a,i6,a,i6,a,i6,a,es12.4)') 'DBGSOI SUM nstep=', nstep, &
               ' begc=', bounds%begc, ' ncol=', num_nolakec, ' n>1e-5=', n1, ' n>5e-5=', n5, &
               ' max=', emax
       end if
    end if

    ! ---- detail for large errors
    do fc = 1, num_nolakec
       c = filter_nolakec(fc)
       if (abs(col_ef%errsoi(c)) <= dbg_thresh) cycle

       g = col_pp%gridcell(c)
       l = col_pp%landunit(c)

       h2osfc_stor = col_ws%frac_h2osfc(c) * (col_es%t_h2osfc(c) - col_es%t_h2osfc_bef(c)) * (col_es%c_h2osfc(c)/dtime)
       sno_stor = 0._r8
       do j = col_pp%snl(c)+1, 0
          sno_stor = sno_stor + col_ws%frac_sno_eff(c)*(col_es%t_soisno(c,j)-col_es%t_ssbef(c,j))/col_es%fact(c,j)
       end do
       soi_stor = 0._r8
       do j = 1, nlevgrnd
          soi_stor = soi_stor + (col_es%t_soisno(c,j)-col_es%t_ssbef(c,j))/col_es%fact(c,j)
       end do

       sumw_all = 0._r8; sumw_act = 0._r8; flx_all = 0._r8; flx_act = 0._r8; gnet_act = 0._r8
       do p = col_pp%pfti(c), col_pp%pftf(c)
          if (veg_pp%wtcol(p) > 0._r8) then
             sumw_all = sumw_all + veg_pp%wtcol(p)
             flx_all  = flx_all  + veg_pp%wtcol(p)*veg_ef%eflx_soil_grnd(p)
          end if
          if (veg_pp%active(p)) then
             sumw_act = sumw_act + veg_pp%wtcol(p)
             flx_act  = flx_act  + veg_pp%wtcol(p)*veg_ef%eflx_soil_grnd(p)
             gnet_act = gnet_act + veg_pp%wtcol(p)*veg_ef%eflx_gnet(p)
          end if
       end do

       write(iulog,'(a,i8,a,i9,a,i9,2(a,f9.3),a,i3,a,i3,a,l2,a,i3,a,i3)') 'DBGSOI COL nstep=', nstep, &
            ' c=', c, ' gglo=', ldecomp%gdc2glo(g), ' lat=', grc_pp%latdeg(g), ' lon=', grc_pp%londeg(g), &
            ' ltype=', lun_pp%itype(l), ' ctype=', col_pp%itype(c), ' active=', col_pp%active(c), &
            ' snl=', col_pp%snl(c), ' npfts=', col_pp%npfts(c)
       write(iulog,'(a,i8,a,es23.15,a,es23.15,a,es23.15)') 'DBGSOI ERR nstep=', nstep, &
            ' errsoi_col=', col_ef%errsoi(c), ' sumw_all=', sumw_all, ' sumw_act=', sumw_act
       write(iulog,'(a,i8,8(a,es16.8))') 'DBGSOI TRM nstep=', nstep, &
            ' flx_all=', flx_all, ' flx_act=', flx_act, ' gnet_act=', gnet_act, &
            ' xmf=', col_ef%xmf(c), ' xmf_h2osfc=', col_ef%xmf_h2osfc(c), ' h2osfc_stor=', h2osfc_stor, &
            ' h2osfc2sno=', col_ef%eflx_h2osfc_to_snow(c), ' sno_stor=', sno_stor
       write(iulog,'(a,i8,a,es16.8,a,es23.15)') 'DBGSOI TRM nstep=', nstep, &
            ' soi_stor=', soi_stor, &
            ' resid(flx_all-xmf-xmfh-h2osfc+h2o2sno-sno-soi)=', &
            flx_all - sumw_all*(col_ef%xmf(c) + col_ef%xmf_h2osfc(c) + h2osfc_stor &
            - col_ef%eflx_h2osfc_to_snow(c) + sno_stor + soi_stor)
       write(iulog,'(a,i8,11(a,es14.6))') 'DBGSOI STA nstep=', nstep, &
            ' fsno_eff=', col_ws%frac_sno_eff(c), ' fsno=', col_ws%frac_sno(c), &
            ' fh2osfc=', col_ws%frac_h2osfc(c), ' h2osno=', col_ws%h2osno(c), ' h2osfc=', col_ws%h2osfc(c), &
            ' t_grnd=', col_es%t_grnd(c), ' t_grnd0=', t_grnd0(c), ' tinc=', tinc(c), &
            ' tsno_top=', col_es%t_soisno(c,col_pp%snl(c)+1), ' tsoi1=', col_es%t_soisno(c,1), &
            ' egirat=', egirat(c)
       do p = col_pp%pfti(c), col_pp%pftf(c)
          write(iulog,'(a,i8,a,i9,a,i3,a,l2,4(a,es16.8))') 'DBGSOI PFT nstep=', nstep, &
               ' p=', p, ' itype=', veg_pp%itype(p), ' active=', veg_pp%active(p), &
               ' wtcol=', veg_pp%wtcol(p), ' eflx_soil_grnd=', veg_ef%eflx_soil_grnd(p), &
               ' eflx_gnet=', veg_ef%eflx_gnet(p), ' errsoi_p=', veg_ef%errsoi(p)
       end do
    end do


  end subroutine dbgsoi_print
  ! DBGSOI end

end module SoilFluxesMod
