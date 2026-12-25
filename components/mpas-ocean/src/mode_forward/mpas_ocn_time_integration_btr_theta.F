! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integration_btr_theta
!
!> \brief Variable dissipation for the DFB barotropic stepper
!> \author Hyun Kang (Oak Ridge National Laboratory)
!> \date   December 2026
!> \details
!>  The dissipative forward-backward (DFB) barotropic stepper of Demange
!>  et al. (2019) damps barotropic divergence at the rate
!>  theta*btrDt*gravity*H, so a constant theta damps little where the
!>  water is shallow. The forcing by sea ice lags the ocean by one
!>  baroclinic time step, which feeds fast barotropic waves in shallow
!>  water under sea ice if they are damped too little.
!>
!>  With config_btr_dfb_variable_theta, theta is raised under sea ice in
!>  inverse proportion to the bottom depth H, such that the damping
!>  there is that of water with a depth of refDepth:
!>    theta(H) = theta0*refDepth/H
!>    theta    = theta0 + min(1, sea-ice pressure/refIcePressure)
!>                       *(min(theta(H), thetaMax, stability) - theta0)
!>  where theta0 is config_btr_dissipation_theta, thetaMax is
!>  config_btr_dfb_variable_theta_max and stability is the largest theta
!>  for which the subcycles are stable. The increase is proportional to
!>  the sea-ice pressure up to 2 m of ice, because thicker ice needs more
!>  damping. theta equals theta0 where there is no sea ice.
!>
!>  theta0 stays in the continuity equation, as in Demange et al. (2019).
!>  The increase is applied in the pressure gradient instead, which uses
!>    ssh^{m} + (theta - theta0)*(ssh^{m} - ssh^{m-1})
!>  Both places are equivalent if theta is constant and there is no
!>  rotation. They differ if theta varies in space: in the continuity
!>  equation, it can then amplify slow topographic waves, while in the
!>  pressure gradient, it damps the SSH tendency for any distribution.
!>
!>  Reference: Demange et al. (2019, doi:10.1016/j.jcp.2019.108875)
!
!-----------------------------------------------------------------------

module ocn_time_integration_btr_theta

   use mpas_derived_types
   use mpas_constants
   use mpas_dmpar
   use mpas_threading
   use mpas_log

   use ocn_config
   use ocn_mesh
   use ocn_diagnostics_variables

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_btr_theta_init, &
             ocn_btr_theta_update, &
             ocn_btr_theta_ssh_start, &
             ocn_btr_theta_pressure

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   real (kind=RKIND), parameter :: &
      refDepth       = 5000.0_RKIND, &! depth with the same damping (m)
      refIcePressure = 18000.0_RKIND,&! sea-ice pressure with the full
                                      ! increase of theta, 2 m of ice (Pa)
      stabilityLimit = 4.0_RKIND,    &! see ocn_btr_theta_init
      safetyFactor   = 0.8_RKIND      ! fraction of stabilityLimit used

   real (kind=RKIND), dimension(:), allocatable :: &
      thetaIncrease   ! increase of theta under thick sea ice

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_btr_theta_init
!
!> \brief   Initialize the dissipation parameter of the DFB stepper
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine checks theta against the stability limit of the
!>  subcycles, computes the increase of theta under sea ice, and sets
!>  theta for the sea ice at the start.
!>
!>  Without rotation, the subcycles are stable if the eigenvalues of
!>  -btrDt**2*div(gravity*H*grad) stay below 4/(1 + 2*theta) for a
!>  constant theta, or below 4/((1 + 2*theta0)*(1 + 2*increase)) for an
!>  increase in the pressure gradient. By Gershgorin's theorem, twice the
!>  diagonal of this operator is an upper bound of its eigenvalues, also
!>  locally if the increase varies in space. The bound is about 4/3 of
!>  the largest eigenvalue on a mesh of regular hexagons, so theta may
!>  exceed it slightly and still be stable.
!>
!>  H at an edge is the mean bottom depth of its two cells. If
!>  config_thickness_flux_type is 'upwind', the flux may use the thicker
!>  cell in each layer, so H is at least the sum of these thicknesses.
!>  Thicknesses at rest are used, such that the limit does not depend on
!>  the time of a restart. For the increase, safetyFactor leaves room for
!>  a water column that is up to 1/4 thicker because of the SSH.
!
!-----------------------------------------------------------------------

   subroutine ocn_btr_theta_init(domain, btrDt)!{{{

      type (domain_type), intent(inout) :: &
         domain           !< [inout] model state

      real (kind=RKIND), intent(in) :: &
         btrDt            !< [in] barotropic time step (s)

      type (mpas_pool_type), pointer :: &
         forcingPool, verticalMeshPool

      real (kind=RKIND), dimension(:), pointer :: &
         seaIcePressure   ! pressure of sea ice on the surface (Pa)

      real (kind=RKIND), dimension(:,:), pointer :: &
         restingThickness ! layer thickness at rest (m)

      logical :: useUpwind ! thickness flux uses the upwind thickness

      integer :: i, k, iCell, iEdge, cell1, cell2

      real (kind=RKIND) :: &
         theta0,        &! theta without sea ice
         edgeDepth,     &! upper bound of the depth used in the flux
         sumThickness,  &! sum of the larger layer thicknesses at an edge
         diagonal,      &! diagonal of the operator, see details
         bound,         &! upper bound of its eigenvalues in a cell
         maxBound,      &! same, maximum of all cells
         localMax,      &! maximum on this MPI rank
         maxTheta        ! largest theta under sea ice

      theta0 = config_btr_dissipation_theta
      useUpwind = trim(config_thickness_flux_type) == 'upwind'

      call mpas_pool_get_subpool(domain % blocklist % structs, &
                                 'verticalMesh', verticalMeshPool)
      call mpas_pool_get_array(verticalMeshPool, 'restingThickness', &
                               restingThickness)

      if (config_btr_dfb_variable_theta) then
         if (config_btr_dfb_variable_theta_max < theta0) then
            call mpas_log_write( &
               'config_btr_dfb_variable_theta_max = $r must not be ' // &
               'smaller than config_btr_dissipation_theta = $r', &
               MPAS_LOG_CRIT, &
               realArgs=(/ config_btr_dfb_variable_theta_max, theta0 /))
         end if
         if (theta0 == 0.0_RKIND) then
            call mpas_log_write( &
               'config_btr_dfb_variable_theta has no effect with ' // &
               'config_btr_dissipation_theta = 0', MPAS_LOG_WARN)
         end if
      end if

      ! btrDissipationThetaCell holds the increase until the halo is
      ! updated. Only owned cells have both neighbors of all edges.
      btrDissipationThetaCell(:) = 0.0_RKIND
      localMax = 0.0_RKIND
      do iCell = 1, nCellsOwned
         diagonal = 0.0_RKIND
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if (maxLevelEdgeTop(iEdge) == 0) cycle
            cell1 = cellsOnEdge(1, iEdge)
            cell2 = cellsOnEdge(2, iEdge)
            edgeDepth = 0.5_RKIND*(bottomDepth(cell1) + bottomDepth(cell2))
            if (useUpwind) then
               sumThickness = 0.0_RKIND
               do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                  sumThickness = sumThickness + &
                                 max(restingThickness(k,cell1), &
                                     restingThickness(k,cell2))
               end do
               edgeDepth = max(edgeDepth, sumThickness)
            end if
            diagonal = diagonal + edgeDepth*dvEdge(iEdge)/dcEdge(iEdge)
         end do
         bound = 2.0_RKIND*btrDt**2*gravity*diagonal/areaCell(iCell)
         localMax = max(localMax, bound)

         if (config_btr_dfb_variable_theta .and. bound > 0.0_RKIND) then
            btrDissipationThetaCell(iCell) = max(0.0_RKIND, min( &
               theta0*refDepth/max(bottomDepth(iCell), 1.0_RKIND) - theta0, &
               config_btr_dfb_variable_theta_max - theta0, &
               0.5_RKIND*(safetyFactor*stabilityLimit/ &
                          ((1.0_RKIND + 2.0_RKIND*theta0)*bound) - 1.0_RKIND)))
         end if
      end do

      call mpas_dmpar_max_real(domain % dminfo, localMax, maxBound)

      if ((1.0_RKIND + 2.0_RKIND*theta0)*maxBound > stabilityLimit) then
         call mpas_log_write( &
            'The dissipative forward-backward barotropic stepper may be ' // &
            'unstable. (1 + 2*config_btr_dissipation_theta)*$r should be ' // &
            'smaller than 4. Reduce config_btr_dt or ' // &
            'config_btr_dissipation_theta = $r.', &
            MPAS_LOG_WARN, realArgs=(/ maxBound, theta0 /))
      end if

      if (config_btr_dfb_variable_theta) then
         call mpas_dmpar_field_halo_exch(domain, 'btrDissipationThetaCell')

         if (.not. allocated(thetaIncrease)) &
            allocate(thetaIncrease(nCellsAll+1))
         thetaIncrease(:) = 0.0_RKIND
         thetaIncrease(1:nCellsAll) = btrDissipationThetaCell(1:nCellsAll)

         localMax = maxval(thetaIncrease)
         call mpas_dmpar_max_real(domain % dminfo, localMax, maxTheta)
         call mpas_log_write( &
            'theta increases under sea ice with decreasing depth, up to $r', &
            realArgs=(/ theta0 + maxTheta /))
      end if

      ! Set theta for output before the first time step
      btrDissipationThetaCell(:) = theta0
      if (config_btr_dfb_variable_theta) then
         call mpas_pool_get_subpool(domain % blocklist % structs, &
                                    'forcing', forcingPool)
         call mpas_pool_get_array(forcingPool, 'seaIcePressure', &
                                  seaIcePressure)
         call ocn_btr_theta_update(seaIcePressure)
      end if

   end subroutine ocn_btr_theta_init!}}}

!***********************************************************************
!
!  routine ocn_btr_theta_update
!
!> \brief   Update the dissipation parameter for the current sea ice
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes theta at cell centers from the sea-ice pressure
!>  of the current baroclinic time step.
!
!-----------------------------------------------------------------------

   subroutine ocn_btr_theta_update(seaIcePressure)!{{{

      real (kind=RKIND), dimension(:), intent(in) :: &
         seaIcePressure   !< [in] pressure of sea ice on the surface (Pa)

      integer :: iCell

      !$omp parallel
      !$omp do schedule(runtime)
      do iCell = 1, nCellsAll
         btrDissipationThetaCell(iCell) = config_btr_dissipation_theta &
            + min(1.0_RKIND, max(0.0_RKIND, &
                  seaIcePressure(iCell)/refIcePressure))*thetaIncrease(iCell)
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_btr_theta_update!}}}

!***********************************************************************
!
!  routine ocn_btr_theta_ssh_start
!
!> \brief   Compute the SSH one subcycle before the start
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes the SSH one subcycle before the first one from
!>  the divergence of the thickness flux at the start, so no SSH history
!>  is carried between baroclinic time steps.
!
!-----------------------------------------------------------------------

   subroutine ocn_btr_theta_ssh_start(nCells, btrDt, btrVelocity, &
                                      wctEdge, sshBtr, sshBtrOld)!{{{

      integer, intent(in) :: &
         nCells           !< [in] number of cells to compute

      real (kind=RKIND), intent(in) :: &
         btrDt            !< [in] barotropic time step (s)

      real (kind=RKIND), dimension(:), intent(in) :: &
         btrVelocity,    &!< [in] barotropic velocity at the start
         wctEdge,        &!< [in] water column thickness at edges
         sshBtr           !< [in] ssh at the start

      real (kind=RKIND), dimension(:), intent(inout) :: &
         sshBtrOld        !< [inout] ssh one subcycle before the start

      integer :: i, iCell, iEdge

      real (kind=RKIND) :: sshTend

      !$omp parallel
      !$omp do schedule(runtime) private(i, iEdge, sshTend)
      do iCell = 1, nCells
         sshTend = 0.0_RKIND
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            sshTend = sshTend + edgeSignOnCell(i, iCell)* &
                      btrVelocity(iEdge)*wctEdge(iEdge)*dvEdge(iEdge)
         end do
         sshBtrOld(iCell) = sshBtr(iCell) - btrDt*sshTend/areaCell(iCell)
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_btr_theta_ssh_start!}}}

!***********************************************************************
!
!  routine ocn_btr_theta_pressure
!
!> \brief   Add the increase of theta to the SSH of the pressure gradient
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine extrapolates the SSH for the barotropic pressure
!>  gradient by the increase of theta times the last SSH change. The SSH
!>  of the pressure gradient may include other terms, like tides.
!
!-----------------------------------------------------------------------

   subroutine ocn_btr_theta_pressure(nCells, sshBtr, sshBtrOld, &
                                     sshPressure, sshPressureDamped)!{{{

      integer, intent(in) :: &
         nCells           !< [in] number of cells to compute

      real (kind=RKIND), dimension(:), intent(in) :: &
         sshBtr,         &!< [in] ssh of the current subcycle
         sshBtrOld,      &!< [in] ssh of the last subcycle
         sshPressure      !< [in] ssh for the pressure gradient

      real (kind=RKIND), dimension(:), intent(inout) :: &
         sshPressureDamped !< [inout] same, with the damping term

      integer :: iCell

      !$omp parallel
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         sshPressureDamped(iCell) = sshPressure(iCell) &
            + (btrDissipationThetaCell(iCell) - config_btr_dissipation_theta)* &
              (sshBtr(iCell) - sshBtrOld(iCell))
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_btr_theta_pressure!}}}

!***********************************************************************

end module ocn_time_integration_btr_theta

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
