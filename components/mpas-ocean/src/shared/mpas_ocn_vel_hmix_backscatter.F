! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_vel_hmix_backscatter
!
!> \brief Ocean horizontal mixing - kinetic energy backscatter
!> \date   December 2026
!> \details
!>  This module returns part of the energy that the horizontal viscosity
!>  and the GM parameterization remove from the resolved flow.
!>  Three schemes are available through config_backscatter_type:
!>
!>  'kinematic'     The viscous (del2 + del4) operator V is averaged over
!>                  neighboring cells and vertices, F(V), and the
!>                  fraction alpha of it is returned: -alpha F(V).
!>                  There is no energy equation.
!>                  (Juricke et al. 2020, JAMES, eqs. 7, 20 and 21)
!>  'gm_e'          A negative viscosity proportional to the GM
!>                  coefficient, C kappa_GM, that acts on the
!>                  depth-averaged flow only.
!>                  (GM+E, Bachman 2019, Ocean Modelling)
!>  'energy_budget' The energy removed by the viscosity and by GM is
!>                  collected in the depth-integrated eddy energy E of
!>                  the GEOMETRIC closure and returned with a negative
!>                  viscosity c phi(z)^2 sqrt(2 E/H) sqrt(areaCell).
!>                  phi is the equivalent barotropic mode.
!>                  (Jansen et al. 2019, JAMES; Yankovsky et al. 2024,
!>                  JAMES, eq. 8)
!>
!>  All schemes are written with thickness-weighted potentials P at cells
!>  and vertices. The tendency at an edge with thickness h is
!>
!>     du/dt = -( grad(P_cell) + k x grad(P_vertex) ) / h
!>
!>  with P_cell = w_c nu D and P_vertex = w_v nu zeta for a negative
!>  viscosity nu, divergence D and relative vorticity zeta. The viscosity
!>  is inside the derivative, so the domain-integrated energy returned
!>  to the flow is exactly the sum of nu ( w_c D^2 + w_v zeta^2 ).
!>  The weight w is the smallest layer thickness of the surrounding
!>  edges, and it is zero next to a wall. The local viscosity at an edge
!>  is therefore never larger than nu, also over steep topography.
!
!-----------------------------------------------------------------------

module ocn_vel_hmix_backscatter

   use mpas_timer
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_log
   use ocn_constants
   use ocn_config
   use ocn_mesh
   use ocn_diagnostics_variables

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   !> True if the scheme exchanges energy with the eddy energy of the
   !> GEOMETRIC closure (totalParamEddyEnergy)
   logical, public, protected :: backscatterUsesEddyEnergy = .false.

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_vel_hmix_backscatter_tend, &
             ocn_vel_hmix_backscatter_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: &
      backscatterOff = .true., &!< on/off flag for backscatter
      useDivergence             !< act on the divergent flow as well

   integer :: &
      backscatterChoice         !< chosen backscatter scheme

   integer, parameter ::       &
      backscatterKinematic = 1, &
      backscatterGMe       = 2, &
      backscatterEnergy    = 3

   real (kind=RKIND) :: &
      viscDel2,         &!< Laplacian viscosity (zero if del2 is off)
      viscDel4,         &!< biharmonic viscosity (zero if del4 is off)
      del4DivFactor,    &!< factor for the divergence term of del4
      divFactor          !< factor for the divergence term of backscatter

   ! number of iterations for the equivalent barotropic mode. The error
   ! drops by about a factor of 9 in each iteration
   integer, parameter :: nIterStructure = 5

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_vel_hmix_backscatter_tend
!
!> \brief   Computes the momentum tendency due to backscatter
!> \date    December 2026
!> \details
!>  This routine calls the chosen backscatter scheme and saves the
!>  viscosity and the depth-integrated energy rates. The energy rates are
!>  overwritten in each call, so they always belong to the most recent
!>  velocity tendency.
!
!-----------------------------------------------------------------------

   subroutine ocn_vel_hmix_backscatter_tend(statePool, timeLevel, dt, &
                                            normalVelocity,           &
                                            layerThickness,           &
                                            layerThickEdge, div,      &
                                            relVort, tend, err)!{{{

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         statePool       !< [in] state, used for the GEOMETRIC eddy energy

      integer, intent(in) :: &
         timeLevel       !< [in] time level of the state

      real (kind=RKIND), intent(in) :: &
         dt              !< [in] time step

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity,  &!< [in] normal velocity at edges
         layerThickness,  &!< [in] layer thickness at cells
         layerThickEdge,  &!< [in] mean layer thickness at edges
         div,             &!< [in] velocity divergence
         relVort           !< [in] relative vorticity

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend            !< [inout] accumulated velocity tendency

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< [out] error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:), pointer, contiguous :: &
         eddyEnergy      ! depth-integrated eddy energy (GEOMETRIC)

      ! End preamble
      !-----------------------------------------------------------------
      ! Begin code

      err = 0
      if (backscatterOff) return
      call mpas_timer_start("vel backscatter")

      ! Like GM, this parameterization is computed on the host.
      !$acc update host(tend)

      nullify(eddyEnergy)
      if (backscatterUsesEddyEnergy) &
         call mpas_pool_get_array(statePool, 'totalParamEddyEnergy', &
                                  eddyEnergy, timeLevel)

      select case (backscatterChoice)

      case (backscatterKinematic)
         call backscatter_kinematic(layerThickness, layerThickEdge, div, &
                                    relVort, tend)

      case (backscatterGMe)
         call backscatter_gm_e(dt, normalVelocity, layerThickness, &
                               layerThickEdge, eddyEnergy, tend)

      case (backscatterEnergy)
         call backscatter_energy_budget(dt, normalVelocity,        &
                                        layerThickness,            &
                                        layerThickEdge, eddyEnergy, &
                                        div, relVort, tend)

      end select

      !$acc update device(tend)

      call mpas_timer_stop("vel backscatter")

   !--------------------------------------------------------------------

   end subroutine ocn_vel_hmix_backscatter_tend!}}}

!***********************************************************************
!
!  routine backscatter_kinematic
!
!> \brief   Backscatter from the averaged viscous operator
!> \date    December 2026
!> \details
!>  The viscous tendency is grad(A) + k x grad(B) with the potentials
!>     A = nu_2 D    - nu_4 div (del2 u)     at cells
!>     B = nu_2 zeta - nu_4 curl(del2 u)     at vertices.
!>  Averaging the potentials is the same as averaging the tendency, but
!>  no vector has to be reconstructed. A is averaged from cells to
!>  vertices and back, B from vertices to cells and back, with the areas
!>  as weights. The average removes grid-scale noise, so the viscosity
!>  is unchanged at the grid scale. Points next to a wall do not take
!>  part (free slip in Juricke et al. 2020).
!
!-----------------------------------------------------------------------

   subroutine backscatter_kinematic(layerThickness, layerThickEdge, &
                                    div, relVort, tend)!{{{

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickness,  &!< [in] layer thickness at cells
         layerThickEdge,  &!< [in] mean layer thickness at edges
         div,             &!< [in] velocity divergence
         relVort           !< [in] relative vorticity

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend              !< [inout] accumulated velocity tendency

      integer :: &
         iCell, iEdge, iVertex, i, j, k, &! loop indices
         kmin, kmax                       ! first and last level

      real (kind=RKIND) :: &
         areaInv,      &! inverse area
         visc2, visc4, &! viscosities scaled with the mesh
         taper          ! taper for shallow water

      real (kind=RKIND), dimension(nVertLevels) :: &
         weight,    &! smallest layer thickness of the surrounding edges
         average     ! average of the potential

      real (kind=RKIND), dimension(:), allocatable :: &
         taperCell   ! taper for shallow water

      real (kind=RKIND), dimension(:,:), allocatable :: &
         del2u,       &! Laplacian of velocity
         viscCell,    &! viscous potential at cells
         viscVertex,  &! viscous potential at vertices
         avgCell,     &! viscVertex averaged to cells
         avgVertex,   &! viscCell averaged to vertices
         potCell,     &! thickness-weighted potential at cells
         potVertex     ! thickness-weighted potential at vertices

      allocate(viscVertex(nVertLevels, nVerticesAll+1), &
               avgCell   (nVertLevels, nCellsAll+1),    &
               potCell   (nVertLevels, nCellsAll+1),    &
               potVertex (nVertLevels, nVerticesAll+1), &
               taperCell (nCellsAll+1))
      if (useDivergence) &
         allocate(viscCell (nVertLevels, nCellsAll+1),  &
                  avgVertex(nVertLevels, nVerticesAll+1))

      ! The Laplacian is computed here again because the average needs one
      ! more halo layer than ocn_vel_hmix_del4_tend provides. The time
      ! integrators only update this layer of the divergence if del4 is on.
      if (viscDel4 > 0.0_RKIND) then
         allocate(del2u(nVertLevels, nEdgesAll+1))
         call laplacian_velocity(nEdgesHalo(3), div, relVort, del2u)
      end if

      !$omp parallel

      !*** potential of the viscous tendency at vertices

      !$omp do schedule(runtime) &
      !$omp    private(i, k, iEdge, kmin, kmax, areaInv, visc2, visc4)
      do iVertex = 1, nVerticesHalo(2)
         viscVertex(:,iVertex) = 0.0_RKIND
         kmin = minLevelVertexBot(iVertex)
         kmax = maxLevelVertexTop(iVertex)
         if (kmax < kmin) cycle
         areaInv = 1.0_RKIND/areaTriangle(iVertex)
         visc2 = 0.0_RKIND
         visc4 = 0.0_RKIND
         do i = 1, vertexDegree
            iEdge = edgesOnVertex(i,iVertex)
            visc2 = visc2 + viscDel2*meshScalingDel2(iEdge)/vertexDegree
            visc4 = visc4 + viscDel4*meshScalingDel4(iEdge)/vertexDegree
         end do
         if (viscDel4 > 0.0_RKIND) then
            do i = 1, vertexDegree
               iEdge = edgesOnVertex(i,iVertex)
               do k = kmin, kmax
                  viscVertex(k,iVertex) = viscVertex(k,iVertex) &
                     - visc4*edgeSignOnVertex(i,iVertex)*dcEdge(iEdge) &
                            *del2u(k,iEdge)*areaInv
               end do
            end do
         end if
         do k = kmin, kmax
            viscVertex(k,iVertex) = viscVertex(k,iVertex) &
                                  + visc2*relVort(k,iVertex)
         end do
      end do
      !$omp end do

      !*** average from vertices to cells

      !$omp do schedule(runtime) private(i, j, k, iVertex, areaInv)
      do iCell = 1, nCellsHalo(1)
         avgCell(:,iCell) = 0.0_RKIND
         potCell(:,iCell) = 0.0_RKIND
         taperCell(iCell) = depth_taper(iCell, layerThickness)
         areaInv = invAreaCell(iCell)
         do i = 1, nEdgesOnCell(iCell)
            iVertex = verticesOnCell(i,iCell)
            j = kiteIndexOnCell(i,iCell)
            do k = minLevelCell(iCell), maxLevelCell(iCell)
               avgCell(k,iCell) = avgCell(k,iCell) &
                  + kiteAreasOnVertex(j,iVertex)*viscVertex(k,iVertex) &
                   *areaInv
            end do
         end do
      end do
      !$omp end do

      !*** and back to vertices

      !$omp do schedule(runtime) &
      !$omp    private(i, k, iCell, kmin, kmax, areaInv, taper, weight, &
      !$omp            average)
      do iVertex = 1, nVerticesHalo(1)
         potVertex(:,iVertex) = 0.0_RKIND
         kmin = minLevelVertexBot(iVertex)
         kmax = maxLevelVertexTop(iVertex)
         if (kmax < kmin) cycle
         areaInv = 1.0_RKIND/areaTriangle(iVertex)
         taper = 1.0_RKIND
         average(:) = 0.0_RKIND
         do i = 1, vertexDegree
            iCell = cellsOnVertex(i,iVertex)
            taper = min(taper, taperCell(iCell))
            do k = kmin, kmax
               average(k) = average(k) + kiteAreasOnVertex(i,iVertex) &
                                        *avgCell(k,iCell)*areaInv
            end do
         end do
         call vertex_weight(iVertex, layerThickEdge, weight)
         do k = kmin, kmax
            potVertex(k,iVertex) = config_backscatter_kinematic_alpha &
                                  *taper*weight(k)*average(k)
         end do
      end do
      !$omp end do

      !$omp end parallel

      !*** the same for the potential at cells

      if (useDivergence) then

         !$omp parallel
         !$omp do schedule(runtime) &
         !$omp    private(i, k, iEdge, kmin, kmax, areaInv, visc2, visc4)
         do iCell = 1, nCellsHalo(2)
            viscCell(:,iCell) = 0.0_RKIND
            kmin = minLevelCell(iCell)
            kmax = maxLevelCell(iCell)
            areaInv = invAreaCell(iCell)
            visc2 = 0.0_RKIND
            visc4 = 0.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               visc2 = visc2 + viscDel2*meshScalingDel2(iEdge) &
                              /nEdgesOnCell(iCell)
               visc4 = visc4 + viscDel4*meshScalingDel4(iEdge) &
                              *del4DivFactor/nEdgesOnCell(iCell)
            end do
            if (viscDel4 > 0.0_RKIND) then
               do i = 1, nEdgesOnCell(iCell)
                  iEdge = edgesOnCell(i,iCell)
                  do k = kmin, kmax
                     viscCell(k,iCell) = viscCell(k,iCell) &
                        + visc4*edgeSignOnCell(i,iCell)*dvEdge(iEdge) &
                               *del2u(k,iEdge)*areaInv
                  end do
               end do
            end if
            do k = kmin, kmax
               viscCell(k,iCell) = viscCell(k,iCell) + visc2*div(k,iCell)
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) &
         !$omp    private(i, k, iCell, kmin, kmax, areaInv)
         do iVertex = 1, nVerticesHalo(2)
            avgVertex(:,iVertex) = 0.0_RKIND
            kmin = minLevelVertexBot(iVertex)
            kmax = maxLevelVertexTop(iVertex)
            if (kmax < kmin) cycle
            areaInv = 1.0_RKIND/areaTriangle(iVertex)
            do i = 1, vertexDegree
               iCell = cellsOnVertex(i,iVertex)
               do k = kmin, kmax
                  avgVertex(k,iVertex) = avgVertex(k,iVertex) &
                     + kiteAreasOnVertex(i,iVertex)*viscCell(k,iCell) &
                      *areaInv
               end do
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) &
         !$omp    private(i, j, k, iVertex, areaInv, weight, average)
         do iCell = 1, nCellsHalo(1)
            areaInv = invAreaCell(iCell)
            average(:) = 0.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               iVertex = verticesOnCell(i,iCell)
               j = kiteIndexOnCell(i,iCell)
               do k = minLevelCell(iCell), maxLevelCell(iCell)
                  average(k) = average(k) + kiteAreasOnVertex(j,iVertex) &
                                           *avgVertex(k,iVertex)*areaInv
               end do
            end do
            call cell_weight(iCell, layerThickEdge, weight)
            do k = minLevelCell(iCell), maxLevelCell(iCell)
               potCell(k,iCell) = config_backscatter_kinematic_alpha &
                                 *divFactor*taperCell(iCell)          &
                                 *weight(k)*average(k)
            end do
         end do
         !$omp end do
         !$omp end parallel

      end if

      call apply_potentials(layerThickEdge, potCell, potVertex, tend)

      !*** energy returned to the flow. Because of the average it can
      !*** be negative locally. There is no viscosity to report.

      !$omp parallel
      !$omp do schedule(runtime) private(i, j, k, iVertex)
      do iCell = 1, nCellsOwned
         backscatterEnergyRate(iCell) = 0.0_RKIND
         do i = 1, nEdgesOnCell(iCell)
            iVertex = verticesOnCell(i,iCell)
            j = kiteIndexOnCell(i,iCell)
            do k = minLevelCell(iCell), maxLevelCell(iCell)
               backscatterEnergyRate(iCell) = &
               backscatterEnergyRate(iCell) + kiteAreasOnVertex(j,iVertex) &
                  *potVertex(k,iVertex)*relVort(k,iVertex) &
                  *invAreaCell(iCell)
            end do
         end do
         do k = minLevelCell(iCell), maxLevelCell(iCell)
            backscatterEnergyRate(iCell) = &
            backscatterEnergyRate(iCell) + potCell(k,iCell)*div(k,iCell)
         end do
      end do
      !$omp end do
      !$omp end parallel

      deallocate(viscVertex, avgCell, potCell, potVertex, taperCell)
      if (allocated(del2u)) deallocate(del2u)
      if (useDivergence) deallocate(viscCell, avgVertex)

   !--------------------------------------------------------------------

   end subroutine backscatter_kinematic!}}}

!***********************************************************************
!
!  routine backscatter_gm_e
!
!> \brief   Backscatter of the energy removed by GM (GM+E)
!> \date    December 2026
!> \details
!>  A negative viscosity C kappa_GM acts on the depth-averaged flow. The
!>  tendency is the same in all layers. With the GEOMETRIC closure the
!>  returned energy is taken from the eddy energy E, and the viscosity is
!>  limited by the energy that is left in E. The other closures have no
!>  eddy energy, so only the limit from the grid-scale viscosity applies.
!
!-----------------------------------------------------------------------

   subroutine backscatter_gm_e(dt, normalVelocity, layerThickness, &
                               layerThickEdge, eddyEnergy, tend)!{{{

      real (kind=RKIND), intent(in) :: &
         dt                !< [in] time step

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity,  &!< [in] normal velocity at edges
         layerThickness,  &!< [in] layer thickness at cells
         layerThickEdge    !< [in] mean layer thickness at edges

      real (kind=RKIND), dimension(:), pointer, contiguous, intent(in) :: &
         eddyEnergy        !< [in] eddy energy, not associated if unused

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend              !< [inout] accumulated velocity tendency

      integer :: &
         iCell, iEdge, iVertex, i, j, k, &! loop indices
         cell1, cell2, vertex1, vertex2   ! neighbors of an edge

      real (kind=RKIND) :: &
         areaInv,      &! inverse area
         edgeArea,     &! part of the edge area in a cell
         edgeAreaSum,  &! sum of edgeArea over active edges
         kappaCell,    &! depth-averaged GM coefficient at a cell
         strain,       &! thickness * (vorticity^2 + divergence^2)
         weightCell,   &! smallest column thickness of the edges
         visc,         &! viscosity at a vertex
         tendBtr        ! tendency of the depth-averaged flow

      real (kind=RKIND), dimension(:), allocatable :: &
         thickEdge,     &! column thickness at edges (zero on land)
         velEdge,       &! depth-averaged velocity
         kappaEdge,     &! depth-averaged GM coefficient
         vortVertex,    &! vorticity of the depth-averaged flow
         weightVertex,  &! smallest column thickness of the edges
         viscCell,      &! backscatter viscosity (positive)
         potCell,       &! thickness-weighted potential at cells
         potVertex       ! thickness-weighted potential at vertices

      allocate(thickEdge   (nEdgesAll+1),    &
               velEdge     (nEdgesAll+1),    &
               kappaEdge   (nEdgesAll+1),    &
               vortVertex  (nVerticesAll+1), &
               weightVertex(nVerticesAll+1), &
               potVertex   (nVerticesAll+1), &
               viscCell    (nCellsAll+1),    &
               potCell     (nCellsAll+1))

      thickEdge(nEdgesAll+1) = 0.0_RKIND
      velEdge  (nEdgesAll+1) = 0.0_RKIND
      kappaEdge(nEdgesAll+1) = 0.0_RKIND
      viscCell (nCellsAll+1) = 0.0_RKIND

      !$omp parallel

      !*** depth averages at edges. gmBolusKappa and gmKappaScaling were
      !*** computed before this time step

      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdgesHalo(3)
         thickEdge(iEdge) = 0.0_RKIND
         velEdge  (iEdge) = 0.0_RKIND
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            thickEdge(iEdge) = thickEdge(iEdge) + layerThickEdge(k,iEdge)
            velEdge(iEdge) = velEdge(iEdge) &
                           + layerThickEdge(k,iEdge)*normalVelocity(k,iEdge)
         end do
         if (thickEdge(iEdge) > 0.0_RKIND) &
            velEdge(iEdge) = velEdge(iEdge)/thickEdge(iEdge)
      end do
      !$omp end do

      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdgesHalo(2)
         kappaEdge(iEdge) = 0.0_RKIND
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            kappaEdge(iEdge) = kappaEdge(iEdge) + layerThickEdge(k,iEdge) &
                             *gmBolusKappa(iEdge)*gmKappaScaling(k,iEdge)
         end do
         if (thickEdge(iEdge) > 0.0_RKIND) &
            kappaEdge(iEdge) = gmHorizontalTaper(iEdge)*kappaEdge(iEdge) &
                              /thickEdge(iEdge)
      end do
      !$omp end do

      !*** vorticity of the depth-averaged flow, away from walls

      !$omp do schedule(runtime) private(i, iEdge)
      do iVertex = 1, nVerticesHalo(2)
         vortVertex  (iVertex) = 0.0_RKIND
         weightVertex(iVertex) = huge(1.0_RKIND)
         do i = 1, vertexDegree
            iEdge = edgesOnVertex(i,iVertex)
            weightVertex(iVertex) = min(weightVertex(iVertex), &
                                        thickEdge(iEdge))
            vortVertex(iVertex) = vortVertex(iVertex) &
               + edgeSignOnVertex(i,iVertex)*dcEdge(iEdge)*velEdge(iEdge)
         end do
         if (weightVertex(iVertex) > 0.0_RKIND) then
            vortVertex(iVertex) = vortVertex(iVertex)/areaTriangle(iVertex)
         else
            vortVertex(iVertex) = 0.0_RKIND
         end if
      end do
      !$omp end do

      !*** viscosity at cells

      !$omp do schedule(runtime) &
      !$omp    private(i, j, iEdge, iVertex, areaInv, edgeArea, &
      !$omp            edgeAreaSum, kappaCell, strain, weightCell)
      do iCell = 1, nCellsHalo(1)
         areaInv = invAreaCell(iCell)
         kappaCell   = 0.0_RKIND
         edgeAreaSum = 0.0_RKIND
         strain      = 0.0_RKIND
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            if (thickEdge(iEdge) > 0.0_RKIND) then
               edgeArea = 0.25_RKIND*dcEdge(iEdge)*dvEdge(iEdge)
               edgeAreaSum = edgeAreaSum + edgeArea
               kappaCell = kappaCell + edgeArea*kappaEdge(iEdge)
            end if
            iVertex = verticesOnCell(i,iCell)
            j = kiteIndexOnCell(i,iCell)
            strain = strain + kiteAreasOnVertex(j,iVertex)*areaInv &
                             *weightVertex(iVertex)*vortVertex(iVertex)**2
         end do
         if (edgeAreaSum > 0.0_RKIND) kappaCell = kappaCell/edgeAreaSum

         ! potCell holds divergence * weight until the viscosity is known
         potCell(iCell) = 0.0_RKIND
         if (useDivergence) then
            weightCell = huge(1.0_RKIND)
            do i = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               weightCell = min(weightCell, thickEdge(iEdge))
               potCell(iCell) = potCell(iCell) - edgeSignOnCell(i,iCell) &
                              *dvEdge(iEdge)*velEdge(iEdge)*areaInv
            end do
            strain = strain + divFactor*weightCell*potCell(iCell)**2
            potCell(iCell) = weightCell*potCell(iCell)
         end if

         viscCell(iCell) = config_backscatter_gm_e_coeff*kappaCell
         call limit_viscosity(iCell, dt, strain, layerThickness, &
                              eddyEnergy, viscCell(iCell))
         potCell(iCell) = divFactor*viscCell(iCell)*potCell(iCell)

         backscatterViscosity (iCell) = viscCell(iCell)
         backscatterEnergyRate(iCell) = viscCell(iCell)*strain
      end do
      !$omp end do

      !$omp do schedule(runtime) private(i, visc)
      do iVertex = 1, nVerticesHalo(1)
         potVertex(iVertex) = 0.0_RKIND
         if (weightVertex(iVertex) <= 0.0_RKIND) cycle
         visc = 0.0_RKIND
         do i = 1, vertexDegree
            visc = visc + kiteAreasOnVertex(i,iVertex) &
                         *viscCell(cellsOnVertex(i,iVertex))
         end do
         potVertex(iVertex) = visc/areaTriangle(iVertex) &
                             *weightVertex(iVertex)*vortVertex(iVertex)
      end do
      !$omp end do

      !*** The split time integrators move the depth average of the
      !*** tendency to the barotropic equation, so nothing else is needed
      !*** to act on the depth-averaged flow.

      !$omp do schedule(runtime) &
      !$omp    private(k, cell1, cell2, vertex1, vertex2, tendBtr)
      do iEdge = 1, nEdgesOwned
         if (thickEdge(iEdge) <= 0.0_RKIND) cycle
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         vertex1 = verticesOnEdge(1,iEdge)
         vertex2 = verticesOnEdge(2,iEdge)
         tendBtr = -( (potCell(cell2) - potCell(cell1))/dcEdge(iEdge) &
                    - (potVertex(vertex2) - potVertex(vertex1)) &
                      /dvEdge(iEdge) )/thickEdge(iEdge)
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            tend(k,iEdge) = tend(k,iEdge) + edgeMask(k,iEdge)*tendBtr
         end do
      end do
      !$omp end do

      !$omp end parallel

      deallocate(thickEdge, velEdge, kappaEdge, vortVertex, weightVertex, &
                 potVertex, viscCell, potCell)

   !--------------------------------------------------------------------

   end subroutine backscatter_gm_e!}}}

!***********************************************************************
!
!  routine backscatter_energy_budget
!
!> \brief   Backscatter from the eddy energy of the GEOMETRIC closure
!> \date    December 2026
!> \details
!>  The viscosity is c phi(z)^2 sqrt(2 E/H) sqrt(areaCell), limited by
!>  the energy left in E and by the grid-scale viscosity. The energy
!>  that del2 and del4 remove from the flow is a source of E.
!>  ocn_GM_eddyEnergy_tendency adds both.
!
!-----------------------------------------------------------------------

   subroutine backscatter_energy_budget(dt, normalVelocity,         &
                                        layerThickness,             &
                                        layerThickEdge, eddyEnergy, &
                                        div, relVort, tend)!{{{

      real (kind=RKIND), intent(in) :: &
         dt                !< [in] time step

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity,  &!< [in] normal velocity at edges
         layerThickness,  &!< [in] layer thickness at cells
         layerThickEdge,  &!< [in] mean layer thickness at edges
         div,             &!< [in] velocity divergence
         relVort           !< [in] relative vorticity

      real (kind=RKIND), dimension(:), pointer, contiguous, intent(in) :: &
         eddyEnergy        !< [in] depth-integrated eddy energy

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend              !< [inout] accumulated velocity tendency

      integer :: &
         iCell, iVertex, i, j, k, &! loop indices
         kmin, kmax                ! first and last level

      real (kind=RKIND) :: &
         kiteFraction,   &! part of the cell area in a kite
         strain,         &! integral of phi^2 h (vorticity^2 + divergence^2)
         visc,           &! viscosity at the surface or at a vertex
         columnThickness  ! column thickness

      real (kind=RKIND), dimension(nVertLevels) :: &
         weight,         &! smallest layer thickness of surrounding edges
         structure        ! phi^2

      real (kind=RKIND), dimension(:,:), allocatable :: &
         weightVertex,   &! smallest layer thickness of surrounding edges
         viscCell,       &! backscatter viscosity (positive)
         potCell,        &! thickness-weighted potential at cells
         potVertex        ! thickness-weighted potential at vertices

      allocate(weightVertex(nVertLevels, nVerticesAll+1), &
               potVertex   (nVertLevels, nVerticesAll+1), &
               viscCell    (nVertLevels, nCellsAll+1),    &
               potCell     (nVertLevels, nCellsAll+1))

      call viscous_energy_loss(normalVelocity, layerThickEdge, div, &
                               relVort, backscatterViscousSource)

      !$omp parallel
      !$omp do schedule(runtime)
      do iVertex = 1, nVerticesHalo(2)
         call vertex_weight(iVertex, layerThickEdge, weightVertex(:,iVertex))
      end do
      !$omp end do

      !$omp do schedule(runtime) &
      !$omp    private(i, j, k, iVertex, kmin, kmax, kiteFraction, &
      !$omp            strain, visc, columnThickness, weight, structure)
      do iCell = 1, nCellsHalo(1)
         viscCell(:,iCell) = 0.0_RKIND
         potCell (:,iCell) = 0.0_RKIND
         backscatterViscosity (iCell) = 0.0_RKIND
         backscatterEnergyRate(iCell) = 0.0_RKIND
         backscatterViscousSource(iCell) = config_backscatter_visc_fraction &
                                          *backscatterViscousSource(iCell)
         kmin = minLevelCell(iCell)
         kmax = maxLevelCell(iCell)
         if (kmax < kmin .or. kmax == 0) cycle

         columnThickness = 0.0_RKIND
         do k = kmin, kmax
            columnThickness = columnThickness + layerThickness(k,iCell)
         end do
         call mode_structure(iCell, layerThickness, structure)
         call cell_weight(iCell, layerThickEdge, weight)

         strain = 0.0_RKIND
         do i = 1, nEdgesOnCell(iCell)
            iVertex = verticesOnCell(i,iCell)
            j = kiteIndexOnCell(i,iCell)
            kiteFraction = kiteAreasOnVertex(j,iVertex)*invAreaCell(iCell)
            do k = kmin, kmax
               strain = strain + structure(k)*kiteFraction &
                       *weightVertex(k,iVertex)*relVort(k,iVertex)**2
            end do
         end do
         do k = kmin, kmax
            strain = strain + structure(k)*divFactor*weight(k) &
                             *div(k,iCell)**2
         end do

         visc = config_backscatter_energy_coeff*sqrt(areaCell(iCell)) &
               *sqrt(2.0_RKIND*max(eddyEnergy(iCell), 0.0_RKIND) &
                     /columnThickness)
         call limit_viscosity(iCell, dt, strain, layerThickness, &
                              eddyEnergy, visc)

         do k = kmin, kmax
            viscCell(k,iCell) = visc*structure(k)
            potCell (k,iCell) = divFactor*viscCell(k,iCell)*weight(k) &
                               *div(k,iCell)
         end do
         backscatterViscosity (iCell) = visc
         backscatterEnergyRate(iCell) = visc*strain
      end do
      !$omp end do

      !$omp do schedule(runtime) private(i, k, visc)
      do iVertex = 1, nVerticesHalo(1)
         potVertex(:,iVertex) = 0.0_RKIND
         do k = minLevelVertexBot(iVertex), maxLevelVertexTop(iVertex)
            visc = 0.0_RKIND
            do i = 1, vertexDegree
               visc = visc + kiteAreasOnVertex(i,iVertex) &
                            *viscCell(k,cellsOnVertex(i,iVertex))
            end do
            potVertex(k,iVertex) = visc/areaTriangle(iVertex) &
                       *weightVertex(k,iVertex)*relVort(k,iVertex)
         end do
      end do
      !$omp end do

      !$omp end parallel

      call apply_potentials(layerThickEdge, potCell, potVertex, tend)

      deallocate(weightVertex, potVertex, viscCell, potCell)

   !--------------------------------------------------------------------

   end subroutine backscatter_energy_budget!}}}

!***********************************************************************
!
!  routine limit_viscosity
!
!> \brief   Tapers and limits the backscatter viscosity of a cell
!> \date    December 2026
!> \details
!>  1. Taper in shallow water.
!>  2. The viscosity must stay below a fraction of the viscosity that
!>     del2 and del4 have at a wavelength of two grid cells, so that
!>     waves of this length are damped. With the discrete operators on a
!>     hexagonal mesh, the smallest eigenvalue of -del2 for these waves
!>     is 4 sqrt(3)/A for rotational and 8/sqrt(3)/A for divergent flow,
!>     where A is the cell area. Both limits apply if backscatter acts
!>     on the divergence.
!>  3. If the scheme uses the eddy energy, it cannot take more than the
!>     energy above the background value within the time scale
!>     config_backscatter_min_timescale. The factor of two time steps
!>     keeps the eddy energy above the background value with AB2.
!
!-----------------------------------------------------------------------

   subroutine limit_viscosity(iCell, dt, strain, layerThickness, &
                              eddyEnergy, visc)!{{{

      integer, intent(in) :: iCell          !< [in] cell index

      real (kind=RKIND), intent(in) :: &
         dt,            &!< [in] time step
         strain          !< [in] returned energy for a unit viscosity

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickness  !< [in] layer thickness at cells

      real (kind=RKIND), dimension(:), pointer, contiguous, intent(in) :: &
         eddyEnergy      !< [in] eddy energy, not associated if unused

      real (kind=RKIND), intent(inout) :: &
         visc            !< [inout] backscatter viscosity (positive)

      integer :: i, iEdge

      real (kind=RKIND), parameter ::                  &
         eigenVort = 4.0_RKIND*sqrt(3.0_RKIND),        &! eigenvalues of
         eigenDiv  = 8.0_RKIND/sqrt(3.0_RKIND)          ! -del2, times A

      real (kind=RKIND) :: &
         viscGrid,       &! viscosity at the grid scale
         scale2, scale4, &! smallest mesh scaling of the viscosities
         energyLeft,     &! eddy energy above the background value
         timeScale        ! shortest time to return the energy

      visc = visc*depth_taper(iCell, layerThickness)

      scale2 = huge(1.0_RKIND)
      scale4 = huge(1.0_RKIND)
      do i = 1, nEdgesOnCell(iCell)
         iEdge = edgesOnCell(i,iCell)
         scale2 = min(scale2, meshScalingDel2(iEdge))
         scale4 = min(scale4, meshScalingDel4(iEdge))
      end do
      viscGrid = viscDel2*scale2 &
               + viscDel4*scale4*eigenVort*invAreaCell(iCell)
      if (useDivergence) &
         viscGrid = min(viscGrid, ( viscDel2*scale2 &
                    + viscDel4*scale4*del4DivFactor*eigenDiv &
                                     *invAreaCell(iCell) )/divFactor)
      visc = min(visc, config_backscatter_max_visc_ratio*viscGrid)

      if (backscatterUsesEddyEnergy) then
         energyLeft = max(eddyEnergy(iCell) &
                    - config_GM_geometric_backgroundEddyEnergy, 0.0_RKIND)
         timeScale = max(config_backscatter_min_timescale, 2.0_RKIND*dt)
         if (visc*strain*timeScale > energyLeft) &
            visc = energyLeft/(strain*timeScale)
      end if

   !--------------------------------------------------------------------

   end subroutine limit_viscosity!}}}

!***********************************************************************
!
!  function depth_taper
!
!> \brief   Quadratic taper of backscatter in shallow water
!> \date    December 2026
!
!-----------------------------------------------------------------------

   function depth_taper(iCell, layerThickness) result(taper)!{{{

      integer, intent(in) :: iCell          !< [in] cell index

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickness  !< [in] layer thickness at cells

      real (kind=RKIND) :: taper            ! 0 to 1

      integer :: k
      real (kind=RKIND) :: columnThickness

      taper = 1.0_RKIND
      if (config_backscatter_taper_depth <= 0.0_RKIND) return

      columnThickness = 0.0_RKIND
      do k = minLevelCell(iCell), maxLevelCell(iCell)
         columnThickness = columnThickness + layerThickness(k,iCell)
      end do
      taper = min(1.0_RKIND, columnThickness/config_backscatter_taper_depth)**2

   !--------------------------------------------------------------------

   end function depth_taper!}}}

!***********************************************************************
!
!  routine mode_structure
!
!> \brief   Vertical structure of the backscatter viscosity
!> \date    December 2026
!> \details
!>  Computes phi^2, where phi is the equivalent barotropic mode
!>     d/dz( 1/N^2 dphi/dz ) = -lambda^2 phi,
!>     dphi/dz = 0 at the surface, phi = 0 at the bottom,
!>  normalized to one in the top layer. The gravest mode is found by
!>  inverse iteration. In each iteration the equation is integrated twice:
!>  dphi/dz = N^2 (integral of phi from z to the surface), and phi is the
!>  integral of dphi/dz from the bottom. An unstratified column has no
!>  mode, so the structure is zero there.
!
!-----------------------------------------------------------------------

   subroutine mode_structure(iCell, layerThickness, structure)!{{{

      integer, intent(in) :: iCell          !< [in] cell index

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickness  !< [in] layer thickness at cells

      real (kind=RKIND), dimension(:), intent(out) :: &
         structure       !< [out] phi^2

      integer :: k, kmin, kmax, iter

      real (kind=RKIND), dimension(nVertLevels) :: &
         integralAbove   ! integral of phi from the surface

      real (kind=RKIND) :: integral, norm

      kmin = minLevelCell(iCell)
      kmax = maxLevelCell(iCell)

      structure(:) = 0.0_RKIND
      structure(kmin:kmax) = 1.0_RKIND

      do iter = 1, nIterStructure

         integral = 0.0_RKIND
         do k = kmin, kmax
            integral = integral + layerThickness(k,iCell)*structure(k)
            integralAbove(k) = integral
         end do

         ! half of the bottom layer, with the last known stratification
         structure(kmax) = 0.5_RKIND*layerThickness(kmax,iCell) &
              *max(BruntVaisalaFreqTop(kmax,iCell), 0.0_RKIND) &
              *integralAbove(kmax)
         do k = kmax-1, kmin, -1
            structure(k) = structure(k+1) + 0.5_RKIND &
              *(layerThickness(k,iCell) + layerThickness(k+1,iCell)) &
              *max(BruntVaisalaFreqTop(k+1,iCell), 0.0_RKIND) &
              *integralAbove(k)
         end do

         norm = structure(kmin)
         if (norm <= 0.0_RKIND) then
            structure(:) = 0.0_RKIND
            return
         end if
         do k = kmin, kmax
            structure(k) = structure(k)/norm
         end do

      end do

      do k = kmin, kmax
         structure(k) = structure(k)**2
      end do

   !--------------------------------------------------------------------

   end subroutine mode_structure!}}}

!***********************************************************************
!
!  routine vertex_weight
!
!> \brief   Smallest layer thickness of the edges at a vertex
!> \date    December 2026
!> \details
!>  The weight is zero in all levels where one of the cells around the
!>  vertex is land.
!
!-----------------------------------------------------------------------

   subroutine vertex_weight(iVertex, layerThickEdge, weight)!{{{

      integer, intent(in) :: iVertex        !< [in] vertex index

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickEdge  !< [in] mean layer thickness at edges

      real (kind=RKIND), dimension(:), intent(out) :: &
         weight          !< [out] thickness

      integer :: i, k, iEdge

      weight(:) = 0.0_RKIND
      do k = minLevelVertexBot(iVertex), maxLevelVertexTop(iVertex)
         weight(k) = huge(1.0_RKIND)
      end do
      do i = 1, vertexDegree
         iEdge = edgesOnVertex(i,iVertex)
         do k = minLevelVertexBot(iVertex), maxLevelVertexTop(iVertex)
            weight(k) = min(weight(k), layerThickEdge(k,iEdge))
         end do
      end do

   !--------------------------------------------------------------------

   end subroutine vertex_weight!}}}

!***********************************************************************
!
!  routine cell_weight
!
!> \brief   Smallest layer thickness of the edges of a cell
!> \date    December 2026
!> \details
!>  The weight is zero in all levels where one of the neighbors is land.
!
!-----------------------------------------------------------------------

   subroutine cell_weight(iCell, layerThickEdge, weight)!{{{

      integer, intent(in) :: iCell          !< [in] cell index

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickEdge  !< [in] mean layer thickness at edges

      real (kind=RKIND), dimension(:), intent(out) :: &
         weight          !< [out] thickness

      integer :: i, k, iEdge

      weight(:) = 0.0_RKIND
      do k = minLevelCell(iCell), maxLevelCell(iCell)
         weight(k) = huge(1.0_RKIND)
      end do
      do i = 1, nEdgesOnCell(iCell)
         iEdge = edgesOnCell(i,iCell)
         do k = minLevelCell(iCell), maxLevelCell(iCell)
            if (edgeMask(k,iEdge) > 0.0_RKIND) then
               weight(k) = min(weight(k), layerThickEdge(k,iEdge))
            else
               weight(k) = 0.0_RKIND
            end if
         end do
      end do

   !--------------------------------------------------------------------

   end subroutine cell_weight!}}}

!***********************************************************************
!
!  routine laplacian_velocity
!
!> \brief   Laplacian of velocity as used inside the del4 operator
!> \date    December 2026
!> \details
!>  This is the first step of ocn_vel_hmix_del4_tend, including the lower
!>  limit of dvEdge.
!
!-----------------------------------------------------------------------

   subroutine laplacian_velocity(nEdges, div, relVort, del2u)!{{{

      integer, intent(in) :: nEdges         !< [in] number of edges

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         div,             &!< [in] velocity divergence
         relVort           !< [in] relative vorticity

      real (kind=RKIND), dimension(:,:), intent(out) :: &
         del2u             !< [out] Laplacian of velocity

      integer :: iEdge, k, cell1, cell2, vertex1, vertex2

      real (kind=RKIND) :: dcEdgeInv, dvEdgeInv

      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp    private(k, cell1, cell2, vertex1, vertex2, dcEdgeInv, &
      !$omp            dvEdgeInv)
      do iEdge = 1, nEdges
         del2u(:,iEdge) = 0.0_RKIND
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         vertex1 = verticesOnEdge(1,iEdge)
         vertex2 = verticesOnEdge(2,iEdge)
         dcEdgeInv = 1.0_RKIND/dcEdge(iEdge)
         dvEdgeInv = 1.0_RKIND/max(dvEdge(iEdge), &
                                   0.25_RKIND*dcEdge(iEdge))
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            del2u(k,iEdge) = (div(k,cell2) - div(k,cell1))*dcEdgeInv &
                 - (relVort(k,vertex2) - relVort(k,vertex1))*dvEdgeInv
         end do
      end do
      !$omp end do
      !$omp end parallel

   !--------------------------------------------------------------------

   end subroutine laplacian_velocity!}}}

!***********************************************************************
!
!  routine viscous_energy_loss
!
!> \brief   Depth-integrated energy that del2 and del4 remove
!> \date    December 2026
!> \details
!>  The energy loss is the sum of -h u T over all edges, where T is the
!>  tendency of del2 and del4. This sum is rearranged (summation by
!>  parts), because -u T itself also contains the transport of kinetic
!>  energy and is often negative. With q = nu h u and the Laplacian L(u)
!>  used in del4:
!>
!>     del2:  div(q) div(u) at cells + curl(q) curl(u) at vertices
!>     del4:  L(u) ( grad(div(q)) + k x grad(curl(q)) ) at edges
!>
!>  The domain sum is exactly the energy that the two operators remove,
!>  also if h and nu are not uniform. Single terms can be negative, for
!>  example if config_mom_del4_div_factor is not one. They must not be
!>  set to zero, because that would change the sum. The terms at vertices
!>  are divided between the active cells, the terms at edges between the
!>  two cells.
!
!-----------------------------------------------------------------------

   subroutine viscous_energy_loss(normalVelocity, layerThickEdge, div, &
                                  relVort, loss)!{{{

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity,  &!< [in] normal velocity at edges
         layerThickEdge,  &!< [in] mean layer thickness at edges
         div,             &!< [in] velocity divergence
         relVort           !< [in] relative vorticity

      real (kind=RKIND), dimension(:), intent(out) :: &
         loss              !< [out] energy loss at owned cells

      integer :: iCell, iEdge, iVertex, i, j, k, &! loop indices
                 cell1, cell2, vertex1, vertex2   ! neighbors of an edge

      real (kind=RKIND) :: &
         areaInv,        &! inverse area
         activeArea,     &! area of the active cells around a vertex
         lossCell         ! energy loss at a cell

      real (kind=RKIND), dimension(:,:), allocatable :: &
         del2u,          &! Laplacian of velocity
         flux,           &! viscosity * thickness * velocity
         fluxDiv,        &! divergence of flux
         fluxCurl,       &! curl of flux
         lossVertex,     &! energy loss of del2 at vertices
         lossEdge         ! energy loss of del4 at edges

      allocate(flux      (nVertLevels, nEdgesAll+1),    &
               fluxDiv   (nVertLevels, nCellsAll+1),    &
               fluxCurl  (nVertLevels, nVerticesAll+1), &
               lossVertex(nVertLevels, nVerticesAll+1), &
               lossEdge  (nVertLevels, nEdgesAll+1),    &
               del2u     (nVertLevels, nEdgesAll+1))

      loss(:) = 0.0_RKIND

      !*** del2

      if (viscDel2 > 0.0_RKIND) then

         call viscous_flux(viscDel2, meshScalingDel2)

         !$omp parallel

         !$omp do schedule(runtime) &
         !$omp    private(i, k, iCell, activeArea)
         do iVertex = 1, nVerticesHalo(1)
            lossVertex(:,iVertex) = 0.0_RKIND
            do k = minLevelVertexTop(iVertex), maxLevelVertexBot(iVertex)
               activeArea = 0.0_RKIND
               do i = 1, vertexDegree
                  iCell = cellsOnVertex(i,iVertex)
                  if (k >= minLevelCell(iCell) .and. &
                      k <= maxLevelCell(iCell))      &
                     activeArea = activeArea + kiteAreasOnVertex(i,iVertex)
               end do
               if (activeArea > 0.0_RKIND) &
                  lossVertex(k,iVertex) = fluxCurl(k,iVertex) &
                     *relVort(k,iVertex)*areaTriangle(iVertex)/activeArea
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) &
         !$omp    private(i, j, k, iVertex, lossCell)
         do iCell = 1, nCellsOwned
            lossCell = 0.0_RKIND
            do k = minLevelCell(iCell), maxLevelCell(iCell)
               lossCell = lossCell + fluxDiv(k,iCell)*div(k,iCell)
            end do
            do i = 1, nEdgesOnCell(iCell)
               iVertex = verticesOnCell(i,iCell)
               j = kiteIndexOnCell(i,iCell)
               do k = minLevelCell(iCell), maxLevelCell(iCell)
                  lossCell = lossCell + kiteAreasOnVertex(j,iVertex) &
                           *lossVertex(k,iVertex)*invAreaCell(iCell)
               end do
            end do
            loss(iCell) = loss(iCell) + lossCell
         end do
         !$omp end do

         !$omp end parallel

      end if

      !*** del4. Its curl is zero next to a wall.

      if (viscDel4 > 0.0_RKIND) then

         call laplacian_velocity(nEdgesHalo(1), div, relVort, del2u)
         call viscous_flux(viscDel4, meshScalingDel4)

         !$omp parallel

         !$omp do schedule(runtime) private(k)
         do iVertex = 1, nVerticesHalo(1)
            do k = 1, nVertLevels
               if (k < minLevelVertexBot(iVertex) .or. &
                   k > maxLevelVertexTop(iVertex))     &
                  fluxCurl(k,iVertex) = 0.0_RKIND
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) &
         !$omp    private(k, cell1, cell2, vertex1, vertex2)
         do iEdge = 1, nEdgesHalo(1)
            lossEdge(:,iEdge) = 0.0_RKIND
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            vertex1 = verticesOnEdge(1,iEdge)
            vertex2 = verticesOnEdge(2,iEdge)
            do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
               lossEdge(k,iEdge) = del2u(k,iEdge)*( del4DivFactor  &
                    *(fluxDiv(k,cell2) - fluxDiv(k,cell1))         &
                    *dvEdge(iEdge)                                 &
                  - (fluxCurl(k,vertex2) - fluxCurl(k,vertex1))    &
                    *dcEdge(iEdge) )
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) &
         !$omp    private(i, k, iEdge, areaInv, lossCell)
         do iCell = 1, nCellsOwned
            areaInv = invAreaCell(iCell)
            lossCell = 0.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               do k = minLevelCell(iCell), maxLevelCell(iCell)
                  lossCell = lossCell &
                           + 0.5_RKIND*lossEdge(k,iEdge)*areaInv
               end do
            end do
            loss(iCell) = loss(iCell) + lossCell
         end do
         !$omp end do

         !$omp end parallel

      end if

      deallocate(flux, fluxDiv, fluxCurl, lossVertex, lossEdge, del2u)

   !--------------------------------------------------------------------

   contains

      ! viscosity * thickness * velocity with its divergence and curl

      subroutine viscous_flux(visc, meshScaling)
         real (kind=RKIND), intent(in) :: visc
         real (kind=RKIND), dimension(:), intent(in) :: meshScaling
         integer :: iCell, iEdge, iVertex, i, k

         ! edges that do not exist (at the boundary of a regional mesh)
         flux(:,nEdgesAll+1) = 0.0_RKIND

         !$omp parallel

         !$omp do schedule(runtime) private(k)
         do iEdge = 1, nEdgesHalo(2)
            flux(:,iEdge) = 0.0_RKIND
            do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
               flux(k,iEdge) = visc*meshScaling(iEdge)*edgeMask(k,iEdge) &
                       *layerThickEdge(k,iEdge)*normalVelocity(k,iEdge)
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) private(i, k, iEdge)
         do iCell = 1, nCellsHalo(1)
            fluxDiv(:,iCell) = 0.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               do k = minLevelCell(iCell), maxLevelCell(iCell)
                  fluxDiv(k,iCell) = fluxDiv(k,iCell) &
                     - edgeSignOnCell(i,iCell)*dvEdge(iEdge) &
                      *flux(k,iEdge)*invAreaCell(iCell)
               end do
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) private(i, k, iEdge)
         do iVertex = 1, nVerticesHalo(1)
            fluxCurl(:,iVertex) = 0.0_RKIND
            do i = 1, vertexDegree
               iEdge = edgesOnVertex(i,iVertex)
               do k = minLevelVertexTop(iVertex), maxLevelVertexBot(iVertex)
                  fluxCurl(k,iVertex) = fluxCurl(k,iVertex) &
                     + edgeSignOnVertex(i,iVertex)*dcEdge(iEdge) &
                      *flux(k,iEdge)/areaTriangle(iVertex)
               end do
            end do
         end do
         !$omp end do

         !$omp end parallel

      end subroutine viscous_flux

   end subroutine viscous_energy_loss!}}}

!***********************************************************************
!
!  routine apply_potentials
!
!> \brief   Adds the tendency of the thickness-weighted potentials
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine apply_potentials(layerThickEdge, potCell, potVertex, tend)!{{{

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickEdge,  &!< [in] mean layer thickness at edges
         potCell,         &!< [in] potential at cells
         potVertex         !< [in] potential at vertices

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend              !< [inout] accumulated velocity tendency

      integer :: iEdge, k, cell1, cell2, vertex1, vertex2

      real (kind=RKIND) :: dcEdgeInv, dvEdgeInv

      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp    private(k, cell1, cell2, vertex1, vertex2, dcEdgeInv, &
      !$omp            dvEdgeInv)
      do iEdge = 1, nEdgesOwned
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         vertex1 = verticesOnEdge(1,iEdge)
         vertex2 = verticesOnEdge(2,iEdge)
         dcEdgeInv = 1.0_RKIND/dcEdge(iEdge)
         dvEdgeInv = 1.0_RKIND/dvEdge(iEdge)
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            tend(k,iEdge) = tend(k,iEdge) - edgeMask(k,iEdge)              &
               *( (potCell(k,cell2) - potCell(k,cell1))*dcEdgeInv          &
                - (potVertex(k,vertex2) - potVertex(k,vertex1))*dvEdgeInv ) &
               /layerThickEdge(k,iEdge)
         end do
      end do
      !$omp end do
      !$omp end parallel

   !--------------------------------------------------------------------

   end subroutine apply_potentials!}}}

!***********************************************************************
!
!  routine ocn_vel_hmix_backscatter_init
!
!> \brief   Initializes backscatter and checks its options
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine ocn_vel_hmix_backscatter_init(err)!{{{

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< [out] error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      logical :: geometricGM   ! the GEOMETRIC closure is used

      ! End preamble
      !-----------------------------------------------------------------
      ! Begin code

      err = 0
      backscatterOff = .true.
      backscatterUsesEddyEnergy = .false.

      if (.not. config_use_backscatter) return

      ! Each scheme only sets the fields that it uses, and the eddy energy
      ! equation reads them, so all of them must start from zero.
      backscatterViscosity(:)     = 0.0_RKIND
      backscatterEnergyRate(:)    = 0.0_RKIND
      backscatterViscousSource(:) = 0.0_RKIND

      if (config_disable_vel_hmix .or. config_disable_vel_all_tend .or. &
          config_prescribe_velocity) then
         call mpas_log_write('Backscatter is turned off because ' // &
              'config_disable_vel_hmix, config_disable_vel_all_tend ' // &
              'or config_prescribe_velocity is true.', MPAS_LOG_WARN)
         return
      end if

      backscatterOff = .false.
      geometricGM = config_use_GM .and. config_GM_closure == 'geometric'

      viscDel2      = 0.0_RKIND
      viscDel4      = 0.0_RKIND
      del4DivFactor = 1.0_RKIND
      if (config_use_mom_del2) viscDel2 = config_mom_del2
      if (config_use_mom_del4) then
         viscDel4      = config_mom_del4
         del4DivFactor = config_mom_del4_div_factor
      end if
      divFactor     = config_backscatter_div_factor
      useDivergence = divFactor > 0.0_RKIND

      select case (trim(config_backscatter_type))

      case ('kinematic')
         backscatterChoice = backscatterKinematic
         call check(config_backscatter_kinematic_alpha >= 0.0_RKIND, &
              'config_backscatter_kinematic_alpha must not be negative')
         if (config_backscatter_kinematic_alpha > 1.5_RKIND) &
            call mpas_log_write('config_backscatter_kinematic_alpha is ' // &
                 'above 1.5, the largest value that Juricke et al. ' // &
                 '(2020) found to be stable.', MPAS_LOG_WARN)

      case ('gm_e')
         backscatterChoice = backscatterGMe
         backscatterUsesEddyEnergy = geometricGM
         call check(config_use_GM, &
              "config_backscatter_type = 'gm_e' needs config_use_GM")
         call check(config_backscatter_gm_e_coeff >= 0.0_RKIND, &
              'config_backscatter_gm_e_coeff must not be negative')
         if (.not. geometricGM) &
            call mpas_log_write("config_backscatter_type = 'gm_e' is " // &
                 "used without config_GM_closure = 'geometric', so the " // &
                 'returned energy is not limited by an energy budget.', &
                 MPAS_LOG_WARN)

      case ('energy_budget')
         backscatterChoice = backscatterEnergy
         backscatterUsesEddyEnergy = .true.
         call check(geometricGM, "config_backscatter_type = " // &
              "'energy_budget' needs config_use_GM and " // &
              "config_GM_closure = 'geometric'")
         call check(config_backscatter_energy_coeff >= 0.0_RKIND, &
              'config_backscatter_energy_coeff must not be negative')
         call check(config_backscatter_visc_fraction >= 0.0_RKIND .and. &
                    config_backscatter_visc_fraction <= 1.0_RKIND, &
              'config_backscatter_visc_fraction must be between 0 and 1')

      case default
         call check(.false., 'unknown config_backscatter_type: ' // &
              trim(config_backscatter_type))

      end select

      ! The eddy energy is only integrated in time by split_explicit_ab2.
      ! The other integrators have not been tested with backscatter.
      ! Its old tendency is only set if a new run starts with at least two
      ! iterations.
      if (backscatterUsesEddyEnergy) then
         call check(config_time_integrator == 'split_explicit_ab2', &
              'backscatter with the GEOMETRIC eddy energy needs ' // &
              "config_time_integrator = 'split_explicit_ab2'")
         call check(config_do_restart .or. config_n_ts_iter >= 2, &
              'backscatter with the GEOMETRIC eddy energy needs ' // &
              'config_n_ts_iter >= 2')
      else
         call check(config_time_integrator == 'split_explicit_ab2' .or. &
                    config_time_integrator == 'split_explicit', &
              "backscatter needs config_time_integrator = " // &
              "'split_explicit_ab2' or 'split_explicit'")
      end if

      call check(viscDel2 > 0.0_RKIND .or. viscDel4 > 0.0_RKIND, &
           'backscatter needs config_use_mom_del2 or config_use_mom_del4')
      call check(.not. (config_use_Leith_del2 .or. config_use_Leith_del4), &
           'backscatter does not support the Leith viscosity')
      call check(config_num_halos >= 3, &
           'backscatter needs config_num_halos >= 3')
      call check(divFactor >= 0.0_RKIND .and. divFactor <= 1.0_RKIND, &
           'config_backscatter_div_factor must be between 0 and 1')
      call check(config_backscatter_max_visc_ratio > 0.0_RKIND .and. &
                 config_backscatter_max_visc_ratio < 1.0_RKIND, &
           'config_backscatter_max_visc_ratio must be between 0 and 1')
      call check(config_backscatter_min_timescale > 0.0_RKIND, &
           'config_backscatter_min_timescale must be positive')
      call check(config_backscatter_taper_depth >= 0.0_RKIND, &
           'config_backscatter_taper_depth must not be negative')

      if (err == 0) call mpas_log_write('Kinetic energy backscatter: ' // &
                         trim(config_backscatter_type))

   !--------------------------------------------------------------------

   contains

      subroutine check(isValid, message)
         logical, intent(in) :: isValid
         character (len=*), intent(in) :: message
         if (isValid) return
         call mpas_log_write('vel_hmix_backscatter_init: ' // message, &
                             MPAS_LOG_ERR)
         err = 1
      end subroutine check

   end subroutine ocn_vel_hmix_backscatter_init!}}}

!***********************************************************************

end module ocn_vel_hmix_backscatter

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
