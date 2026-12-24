module TopounitHydrologyMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Subroutines for topounit-level hydrology aggregation from column level
  ! This module computes surface and subsurface runoff at the topounit level
  ! by aggregating column-level fluxes weighted by column area within each topounit.
  !
  ! !USES:
  use shr_kind_mod   , only : r8 => shr_kind_r8
  use shr_infnan_mod , only : nan => shr_infnan_nan, assignment(=)
  use shr_log_mod    , only : errMsg => shr_log_errMsg
  use decompMod      , only : bounds_type
  use ColumnType     , only : col_pp
  use ColumnDataType , only : col_wf
  use TopounitType   , only : top_pp
  use TopounitDataType, only : topounit_water_flux, top_wf
  use WaterfluxType  , only : waterflux_type
  use elm_varcon     , only : spval
  !
  implicit none
  save
  private
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: computeTopounitRunoff
  !
  ! !PRIVATE MEMBER FUNCTIONS:
  !
  character(len=*), parameter, private :: subname = 'TopounitHydrologyMod'
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  subroutine computeTopounitRunoff(bounds, waterflux)
    !
    ! !DESCRIPTION:
    ! Compute topounit-level surface and subsurface runoff from column-level fluxes
    ! Aggregation is weighted by column area within each topounit
    !
    ! !ARGUMENTS:
    type(bounds_type)     , intent(in)    :: bounds
    type(waterflux_type)  , intent(in)    :: waterflux
    !
    ! !LOCAL VARIABLES:
    integer  :: t, c                       ! indices for topounit, column
    real(r8) :: col_weight                 ! column weight relative to topounit
    real(r8) :: qflx_surf_sum              ! sum of surface runoff
    real(r8) :: qflx_drain_sum             ! sum of subsurface runoff
    real(r8) :: qflx_runoff_sum            ! sum of total runoff
    real(r8) :: qflx_runoff_r_sum          ! sum of rural runoff
    real(r8) :: qflx_runoff_u_sum          ! sum of urban runoff
    real(r8) :: qflx_h2osfc_surf_sum       ! sum of surface water runoff
    real(r8) :: qflx_drain_perched_sum     ! sum of perched water drainage
    real(r8) :: qflx_qrgwl_sum             ! sum of groundwater runoff
    real(r8) :: qflx_rain_grnd_sum         ! sum of rainfall
    real(r8) :: qflx_snow_grnd_sum         ! sum of snowfall
    real(r8) :: total_weight               ! sum of column weights for topounit
    !-----------------------------------------------------------------------

    ! For each topounit, aggregate column-level runoff
    do t = bounds%begt, bounds%endt
       if (.not. top_pp%active(t)) then
          top_wf%qflx_surf(t) = nan
          top_wf%qflx_drain(t) = nan
          top_wf%qflx_runoff(t) = nan
          top_wf%qflx_runoff_r(t) = nan
          top_wf%qflx_runoff_u(t) = nan
          top_wf%qflx_h2osfc_surf(t) = nan
          top_wf%qflx_drain_perched(t) = nan
          top_wf%qflx_qrgwl(t) = nan
          top_wf%qflx_rain_grnd(t) = nan
          top_wf%qflx_snow_grnd(t) = nan
          top_wf%index_r(t) = nan
          cycle
       end if

       ! Set topounit index (as real value)
       top_wf%index_r(t) = real(top_pp%topo_grc_ind(t), r8)

       qflx_surf_sum = 0._r8
       qflx_drain_sum = 0._r8
       qflx_runoff_sum = 0._r8
       qflx_runoff_r_sum = 0._r8
       qflx_runoff_u_sum = 0._r8
       qflx_h2osfc_surf_sum = 0._r8
       qflx_drain_perched_sum = 0._r8
       qflx_qrgwl_sum = 0._r8
       qflx_rain_grnd_sum = 0._r8
       qflx_snow_grnd_sum = 0._r8
       total_weight = 0._r8

       ! Loop over all columns in this topounit
       do c = bounds%begc, bounds%endc
          if (col_pp%active(c) .and. col_pp%topounit(c) == t) then
             col_weight = col_pp%wttopounit(c)
             total_weight = total_weight + col_weight

             qflx_surf_sum = qflx_surf_sum + &
                  col_wf%qflx_surf(c) * col_weight
             qflx_drain_sum = qflx_drain_sum + &
                  col_wf%qflx_drain(c) * col_weight
             qflx_runoff_sum = qflx_runoff_sum + &
                  col_wf%qflx_runoff(c) * col_weight
             qflx_runoff_r_sum = qflx_runoff_r_sum + &
                  col_wf%qflx_runoff_r(c) * col_weight
             qflx_runoff_u_sum = qflx_runoff_u_sum + &
                  col_wf%qflx_runoff_u(c) * col_weight
             qflx_h2osfc_surf_sum = qflx_h2osfc_surf_sum + &
                  col_wf%qflx_h2osfc_surf(c) * col_weight
             qflx_drain_perched_sum = qflx_drain_perched_sum + &
                  col_wf%qflx_drain_perched(c) * col_weight
             qflx_qrgwl_sum = qflx_qrgwl_sum + &
                  col_wf%qflx_qrgwl(c) * col_weight
             qflx_rain_grnd_sum = qflx_rain_grnd_sum + &
                  col_wf%qflx_rain_grnd(c) * col_weight
             qflx_snow_grnd_sum = qflx_snow_grnd_sum + &
                  col_wf%qflx_snow_grnd(c) * col_weight
          end if
       end do

       ! Assign aggregated values
       if (total_weight > 0._r8) then
          top_wf%qflx_surf(t) = qflx_surf_sum / total_weight
          top_wf%qflx_drain(t) = qflx_drain_sum / total_weight
          top_wf%qflx_runoff(t) = qflx_runoff_sum / total_weight
          top_wf%qflx_runoff_r(t) = qflx_runoff_r_sum / total_weight
          top_wf%qflx_runoff_u(t) = qflx_runoff_u_sum / total_weight
          top_wf%qflx_h2osfc_surf(t) = qflx_h2osfc_surf_sum / total_weight
          top_wf%qflx_drain_perched(t) = qflx_drain_perched_sum / total_weight
          top_wf%qflx_qrgwl(t) = qflx_qrgwl_sum / total_weight
          top_wf%qflx_rain_grnd(t) = qflx_rain_grnd_sum / total_weight
          top_wf%qflx_snow_grnd(t) = qflx_snow_grnd_sum / total_weight
       else
          top_wf%qflx_surf(t) = 0._r8
          top_wf%qflx_drain(t) = 0._r8
          top_wf%qflx_runoff(t) = 0._r8
          top_wf%qflx_runoff_r(t) = 0._r8
          top_wf%qflx_runoff_u(t) = 0._r8
          top_wf%qflx_h2osfc_surf(t) = 0._r8
          top_wf%qflx_drain_perched(t) = 0._r8
          top_wf%qflx_qrgwl(t) = 0._r8
          top_wf%qflx_rain_grnd(t) = 0._r8
          top_wf%qflx_snow_grnd(t) = 0._r8
       end if
    end do

  end subroutine computeTopounitRunoff

end module TopounitHydrologyMod
