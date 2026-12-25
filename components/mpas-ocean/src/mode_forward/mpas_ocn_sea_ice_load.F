! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_sea_ice_load
!
!> \brief Applies the sea-ice load on the ocean without a time lag
!> \author Hyun Kang (Oak Ridge National Laboratory)
!> \date   December 2026
!> \details
!>  Sea ice takes part in the external gravity waves of the ocean. If its
!>  load on the ocean lags the waves, the waves can grow (Hallberg 2014).
!>  By default, the split-explicit steppers use a lagged load:
!>  the pressure is computed at the end of a time step, before the load
!>  of the next step is received, the AB2 and AB3 steppers extrapolate the
!>  load in time, and the load is constant during the barotropic subcycles.
!>
!>  With config_sync_seaice_pressure_in_time,
!>   1. the pressure is recomputed with the latest surface pressures at
!>      the start of the step (ocn_sea_ice_load_start),
!>   2. the acceleration by the sea-ice load is removed from the velocity
!>      tendency of AB2 and AB3 and added to the barotropic forcing, so
!>      that it is not extrapolated (ocn_sea_ice_load_remove_from_tend
!>      and ocn_sea_ice_load_add_to_forcing),
!>   3. the load changes with the SSH during the subcycles as if the ice
!>      moved with the depth-mean flow (ocn_sea_ice_load_btr_vel):
!>        load/(rho_sw*gravity) = h_ice + h_ice/H*(ssh - sshStart)
!>      where h_ice is the load in meters of water, H is the bottom depth
!>      and sshStart is the SSH at the start of the step.
!>  The predicted change is discarded at the end of the step, when the
!>  sea-ice model provides the next load.
!>
!>  Reference: Hallberg (2014), Numerical instabilities of the ice/ocean
!>  coupled system, CLIVAR Exchanges, 65, 38-42.
!
!-----------------------------------------------------------------------

module ocn_sea_ice_load

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_threading
   use mpas_log

   use ocn_constants
   use ocn_config
   use ocn_mesh
   use ocn_diagnostics
   use ocn_diagnostics_variables

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_sea_ice_load_init, &
             ocn_sea_ice_load_start, &
             ocn_sea_ice_load_remove_from_tend, &
             ocn_sea_ice_load_add_to_forcing, &
             ocn_sea_ice_load_btr_vel

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   ! smallest depth used in loadRatio [m]. The coupler limits the load to
   ! 5 m of water, so loadRatio does not exceed one.
   real (kind=RKIND), parameter :: minDepth = 5.0_RKIND

   real (kind=RKIND), dimension(:), allocatable :: &
      loadRatio,       &! sea-ice load in meters of water / bottom depth
      loadAcceleration  ! acceleration by the sea-ice load [m s^-2]

   ! mask the barotropic velocity with layer 1 instead of the first active
   ! layer of the edge, as the stepper that is used does
   logical :: maskWithLayer1

!***********************************************************************

   contains

!***********************************************************************
!
!  routine ocn_sea_ice_load_init
!
!> \brief Checks the options and allocates the arrays of this module
!
!-----------------------------------------------------------------------

   subroutine ocn_sea_ice_load_init(err)!{{{

      integer, intent(out) :: err !< [out] error flag

      err = 0
      if (.not. config_sync_seaice_pressure_in_time) return

      if (trim(config_time_integrator) /= 'split_explicit' .and. &
          trim(config_time_integrator) /= 'split_explicit_ab2' .and. &
          trim(config_time_integrator) /= 'split_explicit_ab3') then
         call mpas_log_write('config_sync_seaice_pressure_in_time ' // &
            'requires config_time_integrator = split_explicit, ' // &
            'split_explicit_ab2 or split_explicit_ab3', MPAS_LOG_CRIT)
         err = 1
      end if

      ! The Montgomery potential does not include the surface pressure
      if (trim(config_pressure_gradient_type) == 'MontgomeryPotential') then
         call mpas_log_write('config_sync_seaice_pressure_in_time ' // &
            'does not support config_pressure_gradient_type = ' // &
            'MontgomeryPotential', MPAS_LOG_CRIT)
         err = 1
      end if

      ! Wetting and drying scales the velocity tendency of each layer
      if (config_use_wetting_drying) then
         call mpas_log_write('config_sync_seaice_pressure_in_time ' // &
            'does not support config_use_wetting_drying', MPAS_LOG_CRIT)
         err = 1
      end if

#ifdef MPAS_OPENACC
      call mpas_log_write('config_sync_seaice_pressure_in_time ' // &
         'does not support OpenACC', MPAS_LOG_CRIT)
      err = 1
#endif

      if (err /= 0) return

      allocate(loadRatio(nCellsAll+1), loadAcceleration(nEdgesAll+1))
      loadRatio(:) = 0.0_RKIND
      loadAcceleration(:) = 0.0_RKIND

      maskWithLayer1 = &
         trim(config_time_integrator) == 'split_explicit' .and. &
         trim(config_btr_stepper) == 'predictor-corrector'

      call mpas_log_write('The sea-ice load on the ocean is ' // &
                          'synchronized in time')

   end subroutine ocn_sea_ice_load_init!}}}

!***********************************************************************
!
!  routine ocn_sea_ice_load_start
!
!> \brief Updates the pressure with the latest load at the start of a step
!> \details
!>  The surface pressure and the pressure in the layers are recomputed
!>  with the routines that computed them at the end of the last step. They
!>  only change if a surface pressure has changed since then.
!
!-----------------------------------------------------------------------

   subroutine ocn_sea_ice_load_start(statePool, forcingPool)!{{{

      type (mpas_pool_type), intent(in) :: &
         statePool,     &!< [in] ocean state
         forcingPool     !< [in] surface forcing

      integer :: iCell, iEdge, cell1, cell2

      real (kind=RKIND) :: density0Inv

      real (kind=RKIND), dimension(:), pointer :: &
         seaIcePressure, atmosphericPressure
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness

      call mpas_pool_get_array(statePool, 'layerThickness', &
                                           layerThickness, 1)
      call mpas_pool_get_array(forcingPool, 'seaIcePressure', &
                                             seaIcePressure)
      call mpas_pool_get_array(forcingPool, 'atmosphericPressure', &
                                             atmosphericPressure)

      call ocn_diagnostic_solve_surface_pressure(forcingPool, &
              atmosphericPressure, seaIcePressure, surfacePressure)
      call ocn_diagnostic_solve_pressure(layerThickness, density, &
              surfacePressure, montgomeryPotential, pressure)

      density0Inv = 1.0_RKIND/rho_sw

      !$omp parallel
      !$omp do schedule(runtime)
      do iCell = 1, nCellsAll
         loadRatio(iCell) = seaIcePressure(iCell)/ &
                (rho_sw*gravity*max(bottomDepth(iCell), minDepth))
      end do
      !$omp end do

      !$omp do schedule(runtime) private(cell1, cell2)
      do iEdge = 1, nEdgesOwned
         loadAcceleration(iEdge) = 0.0_RKIND
         if (maxLevelEdgeTop(iEdge) < minLevelEdgeBot(iEdge)) cycle
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         loadAcceleration(iEdge) = -density0Inv* &
            (seaIcePressure(cell2) - seaIcePressure(cell1))/dcEdge(iEdge)
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_sea_ice_load_start!}}}

!***********************************************************************
!
!  routine ocn_sea_ice_load_remove_from_tend
!
!> \brief Removes the sea-ice load from the velocity tendency
!> \details
!>  The history of the tendency then does not contain the sea-ice load, so
!>  that no extra variable is needed to restart the model.
!
!-----------------------------------------------------------------------

   subroutine ocn_sea_ice_load_remove_from_tend(normalVelocityTend)!{{{

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         normalVelocityTend !< [inout] normal velocity tendency

      integer :: iEdge, k

      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdgesOwned
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            normalVelocityTend(k,iEdge) = normalVelocityTend(k,iEdge) &
                              - edgeMask(k,iEdge)*loadAcceleration(iEdge)
         end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_sea_ice_load_remove_from_tend!}}}

!***********************************************************************
!
!  routine ocn_sea_ice_load_add_to_forcing
!
!> \brief Adds the sea-ice load to the barotropic forcing
!> \details
!>  The acceleration by a load on the surface is the same in all layers,
!>  so it belongs to the barotropic mode alone. A halo exchange of
!>  barotropicForcing has to follow.
!
!-----------------------------------------------------------------------

   subroutine ocn_sea_ice_load_add_to_forcing(btrForcing)!{{{

      real (kind=RKIND), dimension(:), intent(inout) :: &
         btrForcing !< [inout] barotropic forcing

      integer :: iEdge

      !$omp parallel
      !$omp do schedule(runtime)
      do iEdge = 1, nEdgesOwned
         btrForcing(iEdge) = btrForcing(iEdge) + loadAcceleration(iEdge)
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_sea_ice_load_add_to_forcing!}}}

!***********************************************************************
!
!  routine ocn_sea_ice_load_btr_vel
!
!> \brief Adds the change of the load during the subcycles
!> \details
!>  Accelerates the barotropic velocity of a subcycle by the change of the
!>  sea-ice load since the start of the baroclinic step. The SSH is
!>  weighted between the old and new subcycle as in the gradient of the
!>  SSH. The tidal potential is not part of this change.
!
!-----------------------------------------------------------------------

   subroutine ocn_sea_ice_load_btr_vel(statePool, oldTime, newTime, &
                                 weightNew, btrDt, nEdges, btrVelocity)!{{{

      type (mpas_pool_type), intent(in) :: &
         statePool       !< [in] ocean state

      integer, intent(in) :: &
         oldTime,       &!< [in] time level of the old subcycle
         newTime,       &!< [in] time level of the new subcycle
         nEdges          !< [in] number of edges to update

      real (kind=RKIND), intent(in) :: &
         weightNew,     &!< [in] weight of the SSH of the new subcycle
         btrDt           !< [in] time step of the subcycles [s]

      real (kind=RKIND), dimension(:), intent(inout) :: &
         btrVelocity     !< [inout] barotropic velocity

      integer :: iEdge, cell1, cell2, k

      real (kind=RKIND) :: change1, change2

      real (kind=RKIND), dimension(:), pointer :: &
         sshStart, sshOld, sshNew

      call mpas_pool_get_array(statePool, 'ssh', sshStart, 1)
      call mpas_pool_get_array(statePool, 'sshSubcycle', sshOld, oldTime)
      call mpas_pool_get_array(statePool, 'sshSubcycle', sshNew, newTime)

      ! In the velocity predictor, the new SSH is not known yet
      if (weightNew == 0.0_RKIND) sshNew => sshOld

      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp private(cell1, cell2, k, change1, change2)
      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         change1 = loadRatio(cell1)* &
                   ((1.0_RKIND - weightNew)*sshOld(cell1) &
                    + weightNew*sshNew(cell1) - sshStart(cell1))
         change2 = loadRatio(cell2)* &
                   ((1.0_RKIND - weightNew)*sshOld(cell2) &
                    + weightNew*sshNew(cell2) - sshStart(cell2))
         k = minLevelEdgeBot(iEdge)
         if (maskWithLayer1) k = 1
         btrVelocity(iEdge) = btrVelocity(iEdge) - edgeMask(k,iEdge) &
                            *btrDt*gravity*(change2 - change1)/dcEdge(iEdge)
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_sea_ice_load_btr_vel!}}}

!***********************************************************************

end module ocn_sea_ice_load

! vim: foldmethod=marker
