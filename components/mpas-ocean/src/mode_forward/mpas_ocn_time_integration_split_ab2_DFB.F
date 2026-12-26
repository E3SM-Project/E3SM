! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integration_split_ab2_dfb
!
!> \brief MPAS ocean split explicit AB2 time integration scheme with the
!>        dissipative forward-backward barotropic stepper
!> \author Hyun Kang (Oak Ridge National Laboratory)
!> \date   December 2026
!> \details
!>  This module contains the routine for the split explicit time
!>  integration scheme, where the second-order Adams Bashforth (AB2)
!>  time stepping method is applied to the momentum equation of
!>  the baroclinic system.
!>  It differs from ocn_time_integration_split_ab2 in Stage 2, and in the
!>  part of the pressure gradient that Stage 1 leaves to Stage 2: the
!>  barotropic system is subcycled with the dissipative forward-backward
!>  (DFB) scheme of Demange et al. (2019, doi:10.1016/j.jcp.2019.108875),
!>  as used by Banerjee et al. (2024, doi:10.5194/gmd-17-7051-2024),
!>  over a single baroclinic time step and without a time filter.
!>  It is selected by config_btr_stepper = 'dissipative-forward-backward'
!>  with config_baroclinic_stepper = 'AB2'.
!>  This module was developed based on the original split explicit code
!>  written by Mark Petersen, Doug Jacobsen, and Todd Ringler.
!>
!-----------------------------------------------------------------------

module ocn_time_integration_split_ab2_dfb

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_dmpar
   use mpas_vector_reconstruction
   use mpas_spline_interpolation
   use mpas_timer
   use mpas_threading
   use mpas_timekeeping
   use mpas_log

   use ocn_config
   use ocn_mesh
   use ocn_tendency
   use ocn_diagnostics_variables
   use ocn_diagnostics
   use ocn_gm
   use ocn_submesoscale_eddies

   use ocn_equation_of_state
   use ocn_vmix
   use ocn_vertical_advection
   use ocn_vertical_remap
   use ocn_time_average_coupled
   use ocn_time_integration_btr_density
   use ocn_time_integration_btr_theta

   use ocn_surface_land_ice_fluxes
   use ocn_transport_tests
   use ocn_sea_ice_load

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_time_integrator_split_ab2_dfb, &
             ocn_time_integration_split_ab2_dfb_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   character (len=*), parameter :: &
      subcycleGroupName = 'subcycleFields', &! name for cached halo exch
      finalBtrGroupName = 'finalBtrFields'   ! name for cached halo exch

   integer, dimension(:), allocatable :: &
      numClinicIterations  ! number of baroclinic iterations for each
                           ! outer timestep iteration

   integer :: &
      numTSIterations, &! number of outer timestep iterations
      nBtrSubcycles     ! number of barotropic subcycles

   real (kind=RKIND) :: pgf_sal_on
   integer :: &
      thickEdgeFluxChoice ! choice of thickness flux type
   integer, parameter :: &
      thickEdgeFluxCenter   = 1, &! use mean thickness of cell neighbors
      thickEdgeFluxUpwind   = 2, &! use upwind cell thickness at edge
      thickEdgeFluxConstant = 3   ! use constant thickness in time

   real (kind=RKIND) :: &
      useVelocityCorrection,&! mask for velocity correction
      splitFact, &! mask for terms in split cases
      self_attraction_and_loading_beta

    type(MPAS_Time_Type) :: nowTime ! Current model time
    character(len=STRKIND) :: initialTimeStamp, nowTimeStamp
                                    ! Initial and current time stamp

!***********************************************************************

   contains

!***********************************************************************
!
!  ocn_time_integration_split_ab2_dfb
!
!> \brief MPAS ocean split explicit AB2 time integration scheme with the
!>        dissipative forward-backward barotropic stepper
!> \author Hyun Kang (Oak Ridge National Laboratory)
!> \date   December 2026
!> \details
!>  This routine integrates the ocean model forward one master time
!>  step (dt) using a split-explicit AB2 method for the momentum
!>  equation of the baroclinic system in which the fast barotropic mode
!>  is sub-cycled using a shorter explicit time step with the
!>  dissipative forward-backward scheme (continuity: Forward-backward;
!>  tracer: Forward-Euler method).
!>  This routine was developed based on the original split explicit code
!>  written by Mark Petersen, Doug Jacobsen, and Todd Ringler.
!
!-----------------------------------------------------------------------

   subroutine ocn_time_integrator_split_ab2_dfb(domain, dt)!{{{

      !-----------------------------------------------------------------
      ! Input variables
      !-----------------------------------------------------------------

      real (kind=RKIND), intent(in) :: &
         dt              !< [in] time step (sec) to move forward

      !-----------------------------------------------------------------
      ! Input/output variables
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: &
         domain  !< [inout] model state to advance forward

      !-----------------------------------------------------------------
      ! Local variables
      !-----------------------------------------------------------------

      type (block_type), pointer :: &
         block ! structure with subdomain data

      type (mpas_pool_type), pointer :: &
         statePool,         &! structure holding state variables
         tracersPool,       &! structure holding tracers
         meshPool,          &! structure holding mesh variables
         verticalMeshPool,  &! structure holding vertical mesh variables
         tendPool,          &! structure holding tendencies
         tracersTendPool,   &! structure holding tracer tendencies
         forcingPool,       &! structure holding forcing variables
         scratchPool,       &! structure holding temporary variables
         swForcingPool,     &! structure holding short-wave forcing vars
         tracersIdealAgeFieldsPool     ! structure holding idealAge-related fields

      logical :: &
         activeTracersOnly   ! only compute tendencies for active tracers

      logical, pointer :: &
         config_use_tracerGroup  ! flag for using each tracer group

      integer :: &
         iCell, iEdge, k, &! loop iterators for cell, edge, vert loops
         nCells, nEdges,  &! number of cells or edges (incl halos)
         i,j,             &! generic loop iterators
         cell1, cell2,    &! neighbor cell addresses
         eoe,             &! index for edge on edge
         err,             &! local error flag
         splitExplicitStep, &! loop index for outer timestep loop
         stage1_tend_time,&! time index for stage 1 tendencies
         nValidHalos       ! halo layers on which subcycled fields are valid

      real (kind=RKIND) :: &
         normalThicknessFluxSum, &! sum of thickness flux in column
         thicknessSum,     &! sum of thicknesses in column
         btrDt,            &! barotropic time step
         btrTheta,         &! dissipation parameter of barotropic stepper
         btrVelTend,       &! temp for barotropic velocity tendency
         sshTend,          &! temp for sea-surface height tendency
         CoriolisTerm,     &! temp for computing coriolis term (fuperp)
         normalVelocityCorrection, &! velocity correction
         temp,             &! temp for holding vars at new time
         temp_h,           &! temporary for phi
         temp_mask,        &! temporary mask (edgeMask)
         lat,              &! cell latitude
         sshGrad            ! temp for holding ssh gradient

      real (kind=RKIND), dimension(:,:), allocatable:: &
         uTemp

      real (kind=RKIND), dimension(:), allocatable :: &
         btrvel_temp,      &! extrapolated barotropic velocity
         btrThickFlux,     &! barotropic thickness flux of one subcycle
         wctEdge,          &! flux water column thickness at edge
         bottomDepthEdge

      real (kind=RKIND), dimension(:), allocatable, target :: &
         sshPressureDamped  ! sshPressure with variable dissipation

      ! State Array Pointers
      real (kind=RKIND), dimension(:), pointer :: &
         sshSubcycle,                 &! subcycl ssh, updated in place
         sshSubcycleEnd,              &! subcycl ssh at end of subcycling
         sshSubcycleCurWithTides,     &! subcycl ssh minus tidal potential
         sshPressure,                 &! ssh used in the pressure gradient
         btrVelNew,                   &! subcycl barotropic vel at m+1,
         btrVelCur,                   &!                           m,
         btrVelOld,                   &!                           m-1,
         btrVelOlder,                 &!                           m-2
         sshCur,                      &! sea sfc height at current time
         sshNew,                      &! sea sfc height at new     time
         normalBarotropicVelocityCur, &! barotropic vel at current time
         normalBarotropicVelocityNew   ! barotropic vel at new     time

      real (kind=RKIND), dimension(:,:), pointer :: &
         normalBaroclinicVelocityCur, &! baroclinic vel at current time
         normalBaroclinicVelocityNew, &! baroclinic vel at new     time
         normalVelocityCur,           &! full velocity  at current time
         normalVelocityNew,           &! full velocity  at new     time
         layerThicknessCur,           &! layer thick    at current time
         layerThicknessNew,           &! layer thick    at new     time
         highFreqThicknessCur,        &! high frq thick at current time
         highFreqThicknessNew,        &! high frq thick at new     time
         lowFreqDivergenceCur,        &! low frq div    at current time
         lowFreqDivergenceNew,        &! low frq div    at new     time
         tracerGroupIdealAgeMask       ! mask for resetting surface ideal age

      ! State/Tracer arrays, info
      real (kind=RKIND), dimension(:,:,:), pointer ::      &!
         tracersGroupCur,      &! old, new tracer arrays
         tracersGroupNew

      integer :: &
         startIndex, endIndex, &! start, end index for tracer groups
         indexSalinity          ! tracer index for salinity

      integer :: iTracer, numTracers, numActiveTracers

      type (mpas_pool_iterator_type) :: &
         groupItr               ! iterator for tracer groups

      character (len=StrKIND) :: &
         modifiedGroupName,    &! constructed tracer group names
         configName             ! constructed config names for tracers

      ! Tendency Array Pointers

      real (kind=RKIND), dimension(:,:), pointer :: &
         normalVelocityTend,    &! normal velocity tendency
         highFreqThicknessTend, &! thickness tendency for high-freq iter
         lowFreqDivergenceTend, &! thickness tendency for low freq
         layerThicknessTend      ! main thickness tendency

      real (kind=RKIND), dimension(:,:,:), pointer :: &
         tracersGroupTend,      &! tendencies for tracer groups
         activeTracersTend       ! active tracer tendencies

      ! Forcing pool
      real (kind=RKIND), dimension(:), pointer :: tidalPotentialEta

      real (kind=RKIND), dimension(:), pointer :: &
        seaIcePressure, atmosphericPressure

      real (kind=RKIND), dimension(:), pointer :: &
        frazilSurfacePressure, landIcePressure, landIceDraft

      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracersNew

      ! Remap variables
      real (kind=RKIND), dimension(:,:), pointer :: &
         layerThicknessLagNew

      ! Variables for the GEOMETRIC GM parameterization
      logical:: useAB2
      integer:: gmTendTimeLevel
      real (kind=RKIND), dimension(:), pointer :: &
        totalParamEddyEnergyCur, totalParamEddyEnergyNew, totalParamEddyEnergyTend

      ! These are public variables used from the diagnostics module
      ! indexSurfaceVelocityZonal, indexSurfaceVelocityMeridional
      ! indexSSHGradientZonal, indexSSHGradientMeridional
      ! barotropicForcing, barotropicThicknessFlux
      ! layerThickEdgeFlux, layerThickEdgeMean,
      ! normalTransportVelocity, normalGMBolusVelocity
      ! vertAleTransportTop, normalMLEvelocity
      ! velocityX, velocityY, velocityZ
      ! velocityZonal, velocityMeridional
      ! gradSSH, gradSSHX, gradSSHY, gradSSHZ
      ! gradSSHZonal, gradSSHMeridional
      ! surfaceVelocity, SSHGradient
      ! temperatureShortWaveTendency
      ! activeTracerHorizontalAdvectionTendency
      ! activeTracerVerticalAdvectionTendency
      ! activeTracerSurfaceFluxTendency
      ! activeTracerNonLocalTendency
      ! activeTracerHorMixTendency
      ! activeTracerHorizontalAdvectionEdgeFlux
      ! vertVelocityTop

      ! End preamble
      !-----------------------------------------------------------------
      ! Begin code

      !*** Start main time step timer
      call mpas_timer_start("se timestep")

      ! Specify numTS and numClinic if not initial time
      if ( nowTimeStamp /= initialTimeStamp .or. config_do_restart ) then
         numTSIterations = 1
         numClinicIterations = 2
      endif

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !  Prep variables before first iteration
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      call mpas_timer_start("se prep")

      !*** Retrieve model state, pools
      !*** No longer support sub-blocks so this retrieves the only block

      block => domain%blocklist
      call mpas_pool_get_subpool(block%structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block%structs, 'verticalMesh', &
                                                 verticalMeshPool)
      call mpas_pool_get_subpool(block%structs, 'state', &
                                                 statePool)
      call mpas_pool_get_subpool(block%structs, 'forcing', &
                                                 forcingPool)
      call mpas_pool_get_subpool(block%structs, 'shortwave', &
                                                 swForcingPool)
      call mpas_pool_get_subpool(block%structs, 'tend', &
                                                 tendPool)
      call mpas_pool_get_subpool(block%structs, 'scratch', &
                                                 scratchPool)
      call mpas_pool_get_subpool(statePool, 'tracers', &
                                             tracersPool)
      call mpas_pool_get_subpool(tendPool,  'tracersTend', &
                                             tracersTendPool)

      !*** Retrieve state variables at two time levels

      call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity', &
                                           normalBaroclinicVelocityCur, 1)
      call mpas_pool_get_array(statePool, 'normalBarotropicVelocity', &
                                           normalBarotropicVelocityCur, 1)
      call mpas_pool_get_array(statePool, 'normalVelocity', &
                                           normalVelocityCur, 1)

      call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity', &
                                           normalBaroclinicVelocityNew, 2)
      call mpas_pool_get_array(statePool, 'normalBarotropicVelocity', &
                                           normalBarotropicVelocityNew, 2)
      call mpas_pool_get_array(statePool, 'normalVelocity', &
                                           normalVelocityNew, 2)

      call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
      call mpas_pool_get_array(statePool, 'ssh', sshNew, 2)

      call mpas_pool_get_array(statePool, 'layerThickness', &
                                           layerThicknessCur, 1)
      call mpas_pool_get_array(statePool, 'layerThickness', &
                                           layerThicknessNew, 2)

      call mpas_pool_get_array(statePool, 'highFreqThickness', &
                                           highFreqThicknessCur, 1)
      call mpas_pool_get_array(statePool, 'highFreqThickness', &
                                           highFreqThicknessNew, 2)

      call mpas_pool_get_array(statePool, 'lowFreqDivergence', &
                                           lowFreqDivergenceCur, 1)
      call mpas_pool_get_array(statePool, 'lowFreqDivergence', &
                                           lowFreqDivergenceNew, 2)

      call mpas_pool_get_dimension_scalar(tracersPool, 'index_salinity', &
                                                        indexSalinity)

      !*** Retrieve tendency variables

      call mpas_pool_get_array(tendPool, 'highFreqThickness', &
                                          highFreqThicknessTend)
      call mpas_pool_get_array(tendPool, 'normalVelocity', &
                                          normalVelocityTend)
      call mpas_pool_get_array(tendPool, 'layerThickness', &
                                          layerThicknessTend)
      call mpas_pool_get_array(tendPool, 'normalVelocity', &
                                          normalVelocityTend)
      call mpas_pool_get_array(tendPool, 'highFreqThickness', &
                                          highFreqThicknessTend)
      call mpas_pool_get_array(tendPool, 'lowFreqDivergence', &
                                          lowFreqDivergenceTend)

      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTracersNew, 2)

      !*** Retrieve the state and tendency vars for the GEOMETRIC parameterization
      if ( config_use_GM .and. config_GM_closure == 'geometric') then
         call mpas_pool_get_array(statePool, 'totalParamEddyEnergy', &
                                              totalParamEddyEnergyCur, 1)
         call mpas_pool_get_array(statePool, 'totalParamEddyEnergy', &
                                              totalParamEddyEnergyNew, 2)
         call mpas_pool_get_array(tendPool, 'totalParamEddyEnergy', &
                                             totalParamEddyEnergyTend)
      endif

      allocate(bottomDepthEdge(nEdgesAll+1))

      if (config_transport_tests_flow_id > 0) then
        ! This is a transport test. Write advection velocity from prescribed
        ! flow field.
        call ocn_transport_test_velocity(meshPool, daysSinceStartOfSim, &
          0.5*dt, normalVelocityCur)
      endif

#ifdef MPAS_OPENACC
      !$acc enter data copyin(normalVelocityCur, normalBarotropicVelocityCur, &
      !$acc   sshCur, layerThicknessCur)
      !$acc enter data create(normalBaroClinicVelocityCur, normalVelocityNew, &
      !$acc   normalBaroclinicVelocityNew, sshNew, layerThicknessNew)
      if (associated(highFreqThicknessNew)) then
         !$acc enter data copyin(highFreqThicknessCur)
         !$acc enter data create(highFreqThicknessNew)
      endif
      if (associated(lowFreqDivergenceNew)) then
         !$acc enter data copyin(lowFreqDivergenceCur)
         !$acc enter data create(lowFreqDivergenceNew)
      endif
#endif

      ! Initialize * variables that are used to compute baroclinic
      ! tendencies below.

      ! The baroclinic velocity needs be recomputed at the beginning
      ! of a timestep because the implicit vertical mixing is
      ! conducted on the total u.  We keep normalBarotropicVelocity
      ! from the previous timestep.
      ! Note that normalBaroclinicVelocity may now include a
      ! barotropic component, because the weights layerThickness
      ! have changed.  That is OK, because the barotropicForcing
      ! variable subtracts out the barotropic component from the
      ! baroclinic.

#ifdef MPAS_OPENACC
      !$acc parallel present(normalVelocityCur, normalBarotropicVelocityCur, &
      !$acc    sshCur, layerThicknessCur, normalBaroClinicVelocityCur, &
      !$acc    normalVelocityNew, normalBaroclinicVelocityNew, sshNew, &
      !$acc    layerThicknessNew, minLevelCell, maxLevelCell)
#endif

#ifdef MPAS_OPENACC
      !$acc loop collapse(2)
#else
      !$omp parallel
      !$omp do schedule(runtime) private(k)
#endif
      do iEdge = 1,nEdgesAll
      do k = 1,nVertLevels

         normalBaroclinicVelocityCur(k,iEdge) = &
                                 normalVelocityCur(k,iEdge) - &
                         normalBarotropicVelocityCur(iEdge)

         normalVelocityNew(k,iEdge) = normalVelocityCur(k,iEdge)

         normalBaroclinicVelocityNew(k,iEdge) = &
         normalBaroclinicVelocityCur(k,iEdge)
      end do
      end do
#ifndef MPAS_OPENACC
      !$omp end do
#endif

#ifdef MPAS_OPENACC
      !$acc loop gang
#else
      !$omp do schedule(runtime) private(k)
#endif
      do iCell = 1, nCellsAll
         sshNew(iCell) = sshCur(iCell)
#ifdef MPAS_OPENACC
         !$acc loop vector
#endif
         do k = 1,nVertLevels
            layerThicknessNew(k,iCell) = layerThicknessCur(k,iCell)
         end do
      end do
#ifdef MPAS_OPENACC
      !$acc end parallel
#else
      !$omp end do
      !$omp end parallel
#endif

      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr))
         if ( groupItr % memberType == MPAS_POOL_FIELD ) then
            call mpas_pool_get_array(tracersPool, groupItr%memberName,&
                                     tracersGroupCur, 1)
            call mpas_pool_get_array(tracersPool, groupItr%memberName,&
                                     tracersGroupNew, 2)

            if ( associated(tracersGroupCur) .and. &
                 associated(tracersGroupNew) ) then

#ifdef MPAS_OPENACC
               !$acc enter data create(tracersGroupNew)
               !$acc enter data copyin(tracersGroupCur)
               !$acc parallel loop gang present(minLevelCell, maxLevelCell, &
               !$acc    tracersGroupNew, tracersGroupCur)
#else
               !$omp parallel
               !$omp do schedule(runtime) private(k)
#endif
               do iCell = 1, nCellsAll
               do k = minLevelCell(iCell), maxLevelCell(iCell)
#ifdef MPAS_OPENACC
               !$acc loop vector
#endif
                  do iTracer = 1,size(tracersGroupCur,1)
                     tracersGroupNew(iTracer,k,iCell) = &
                     tracersGroupCur(iTracer,k,iCell)
                  end do
               end do
               end do
#ifdef MPAS_OPENACC
               !$acc exit data copyout(tracersGroupNew)
               !$acc exit data delete(tracersGroupCur)
#else
               !$omp end do
               !$omp end parallel
#endif
            end if
         end if
      end do

      if (associated(highFreqThicknessNew)) then
#ifdef MPAS_OPENACC
         !$acc parallel loop gang &
         !$acc    present(highFreqThicknessCur, highFreqThicknessNew)
#else
         !$omp parallel
         !$omp do schedule(runtime) private(k)
#endif
         do iCell = 1, nCellsAll
#ifdef MPAS_OPENACC
         !$acc loop vector
#endif
         do k = 1,nVertLevels
            highFreqThicknessNew(k,iCell) = &
            highFreqThicknessCur(k,iCell)
         end do
         end do
#ifndef MPAS_OPENACC
         !$omp end do
         !$omp end parallel
#endif
      end if

      if (associated(lowFreqDivergenceNew)) then
#ifdef MPAS_OPENACC
         !$acc parallel loop gang &
         !$acc    present(lowFreqDivergenceCur, lowFreqDivergenceNew)
#else
         !$omp parallel
         !$omp do schedule(runtime) private(k)
#endif
         do iCell = 1, nCellsAll
#ifdef MPAS_OPENACC
         !$acc loop vector
#endif
         do k = 1,nVertLevels
            lowFreqDivergenceNew(k,iCell) = &
            lowFreqDivergenceCur(k,iCell)
         end do
         end do
#ifndef MPAS_OPENACC
         !$omp end do
         !$omp end parallel
#endif
      endif

      call mpas_timer_stop("se prep")

      call mpas_pool_get_array(forcingPool, 'seaIcePressure', seaIcePressure)
      call mpas_pool_get_array(forcingPool, 'atmosphericPressure', atmosphericPressure)
      call mpas_pool_get_array(forcingPool, 'frazilSurfacePressure', frazilSurfacePressure)

      if (landIcePressureOn) then
         call mpas_pool_get_array(forcingPool, 'landIcePressure', landIcePressure)
         call mpas_pool_get_array(forcingPool, 'landIceDraft', landIceDraft)
      endif

#ifdef MPAS_OPENACC
      !$acc exit data delete(normalVelocityCur, normalBarotropicVelocityCur, &
      !$acc    sshCur, layerThicknessCur)
      !$acc exit data copyout(normalBaroClinicVelocityCur, normalVelocityNew, &
      !$acc    normalBaroclinicVelocityNew, sshNew, layerThicknessNew)
      if (associated(highFreqThicknessNew)) then
         !$acc exit data delete(highFreqThicknessCur)
         !$acc exit data copyout(highFreqThicknessNew)
      endif
      if (associated(lowFreqDivergenceNew)) then
         !$acc exit data delete(lowFreqDivergenceCur)
         !$acc exit data copyout(lowFreqDivergenceNew)
      endif
#endif

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! BEGIN large outer timestep iteration loop
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      do splitExplicitStep = 1, numTSIterations

         if (config_disable_thick_all_tend .and. &
             config_disable_vel_all_tend .and. &
             config_disable_tr_all_tend) then
            exit ! don't compute in loop meant to update velocity,
                 ! thickness, and tracers
         end if

         call mpas_timer_start('se loop')

         stage1_tend_time = min(splitExplicitStep,2)

         call mpas_pool_get_array(statePool, 'normalVelocity', &
                           normalVelocityCur, stage1_tend_time)

#ifdef MPAS_OPENACC
         !$acc enter data copyin(layerThicknessCur, normalVelocityCur, sshCur)
         !$acc update device(layerThickEdgeFlux)
         if (config_use_freq_filtered_thickness .or. associated(highFreqThicknessNew) ) then
            !$acc enter data create(highFreqThicknessNew)
            !$acc enter data copyin(highFreqThicknessCur, highFreqThicknessTend)
         endif
#endif

         ! ---  update halos for diagnostic ocean boundary layer depth
         if (config_use_cvmix_kpp) then
            call mpas_timer_start("se halo diag obd")
            call mpas_dmpar_field_halo_exch(domain,'boundaryLayerDepth')
            call mpas_timer_stop("se halo diag obd")
         end if

         ! ---  update halos for diagnostic variables
         call mpas_timer_start("se halo diag")

         call mpas_dmpar_field_halo_exch(domain, &
                                 'normalizedRelativeVorticityEdge')
         if (config_mom_del4 > 0.0_RKIND) then
            call mpas_dmpar_field_halo_exch(domain, 'divergence')
            call mpas_dmpar_field_halo_exch(domain, 'relativeVorticity')
         end if
         call mpas_timer_stop("se halo diag")

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !  Stage 1: Baroclinic velocity (3D) prediction, explicit with
         !           long timestep
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         if (config_use_freq_filtered_thickness) then

            call mpas_timer_start("se freq-filtered-thick computations")

            call ocn_tend_freq_filtered_thickness(tendPool, statePool, &
                                                  stage1_tend_time)

            call mpas_timer_stop("se freq-filtered-thick computations")

            call mpas_timer_start("se freq-filtered-thick halo update")

            call mpas_dmpar_field_halo_exch(domain,'tendHighFreqThickness')
            call mpas_dmpar_field_halo_exch(domain,'tendLowFreqDivergence')

            call mpas_timer_stop("se freq-filtered-thick halo update")

#ifdef MPAS_OPENACC
            !$acc parallel loop gang present(minLevelCell, maxLevelCell, &
            !$acc    highFreqThicknessNew, highFreqThicknessCur, highFreqThicknessTend)
#else
            !$omp parallel
            !$omp do schedule(runtime) private(k)
#endif
            do iCell = 1, nCellsAll
#ifdef MPAS_OPENACC
            !$acc loop vector
#endif
            do k = minLevelCell(iCell), maxLevelCell(iCell)
               ! this is h^{hf}_{n+1}
               highFreqThicknessNew(k,iCell) = &
               highFreqThicknessCur(k,iCell) + dt* &
               highFreqThicknessTend(k,iCell)
            end do
            end do
#ifndef MPAS_OPENACC
            !$omp end do
            !$omp end parallel
#endif

         endif ! freq filtered thickness

         ! compute velocity tendencies, T(u*,w*,p*)
         call mpas_timer_start("se bcl vel")
         call mpas_timer_start('se bcl vel tend')

         ! compute vertAleTransportTop.  Use u (rather than &
         ! normalTransportVelocity) for momentum advection.
         ! Use the most recent time level available.

         if (associated(highFreqThicknessNew)) then
            call ocn_vert_transport_velocity_top( &
                 verticalMeshPool, layerThicknessCur, &
                 layerThickEdgeFlux, normalVelocityCur, sshCur, dt, &
                 vertAleTransportTop, err, highFreqThicknessNew)
         else
            call ocn_vert_transport_velocity_top( &
                 verticalMeshPool, layerThicknessCur, &
                 layerThickEdgeFlux, normalVelocityCur, sshCur, dt, &
                 vertAleTransportTop, err)
         endif

#ifdef MPAS_OPENACC
         !$acc exit data delete(layerThicknessCur, normalVelocityCur, sshCur)
         !$acc update host(vertAleTransportTop)
         if (config_use_freq_filtered_thickness .or. associated(highFreqThicknessNew) ) then
            !$acc exit data copyout(highFreqThicknessNew)
            !$acc exit data delete(highFreqThicknessCur, highFreqThicknessTend)
         endif
#endif

         ! Density in the pressure gradient of the barotropic system
         if (splitExplicitStep == 1) then
            call ocn_btr_density_update(statePool)
            call ocn_btr_density_convert_tend(statePool)
         end if

         ! Use the sea-ice load that was received for this step
         if (config_sync_seaice_pressure_in_time .and. splitExplicitStep == 1) then
            call ocn_sea_ice_load_start(statePool, forcingPool)
         end if

         call ocn_tend_vel(domain, tendPool, statePool, forcingPool, &
                           stage1_tend_time, domain % dminfo, dt)

         ! Do not extrapolate the sea-ice load with AB2
         if (config_sync_seaice_pressure_in_time) then
            call ocn_sea_ice_load_remove_from_tend(normalVelocityTend)
         end if

         call mpas_timer_stop('se bcl vel tend')

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! BEGIN baroclinic iterations on linear Coriolis term
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         do j=1,numClinicIterations(splitExplicitStep)

            call mpas_timer_start('bcl iters on linear Coriolis')

            ! Put f*normalBaroclinicVelocity^{perp} in
            ! normalVelocityNew as a work variable
            if (config_disable_vel_coriolis) then
               !$omp parallel
               !$omp do schedule(runtime)
               do iEdge = 1, nEdgesOwned
                  normalVelocityNew(:,iEdge) = 0.0_RKIND
               end do
               !$omp end do
               !$omp end parallel
            else
               call ocn_fuperp(statePool, meshPool, 2)
            end if

            !TODO: look at loop optimizations here
            ! Only need to loop over owned cells, since there is a halo
            ! exchange immediately after this computation.

            allocate(uTemp(nVertLevels,nEdgesOwned))

            if ( nowTimeStamp == initialTimeStamp .and. .not. config_do_restart ) then

               !$omp parallel
               !$omp do schedule(runtime) &
               !$omp private(k, cell1, cell2, sshGrad)
               do iEdge = 1, nEdgesOwned
                  cell1 = cellsOnEdge(1,iEdge)
                  cell2 = cellsOnEdge(2,iEdge)
                  ! could put this after with uTemp(maxleveledgetop+1:nvertlevels)=0
                  uTemp(:,iEdge) = 0.0_RKIND
                  sshGrad = splitFact * gravity * &
                            (1.0_RKIND + btrDensityRatio(iEdge)) * &
                            (sshNew(cell2) - sshNew(cell1)) &
                            /dcEdge(iEdge)
                  do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)

                     ! normalBaroclinicVelocityNew =
                     ! normalBaroclinicVelocityOld +
                     !                dt*(-f*normalBaroclinicVelocityPerp
                     !                    + T(u*,w*,p*) + g*grad(SSH*) )
                     ! Here uNew is a work variable containing
                     !  -fEdge(iEdge)*normalBaroclinicVelocityPerp(k,iEdge)
                     uTemp(k,iEdge) = normalBaroclinicVelocityCur(k,iEdge) &
                              + dt * (normalVelocityTend(k,iEdge) &
                              + normalVelocityNew(k,iEdge) &
                              + sshGrad )
                  enddo ! vertical

                  if ( j == 1 ) then
                     do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                        normalVelocityTendOld(k,iEdge)  = &
                                   normalVelocityTend(k,iEdge) &
                                 + sshGrad
                        CoriolisTermOld(k,iEdge) = normalVelocityNew(k,iEdge)
                     enddo ! vertical
                  end if

               enddo ! iEdge
               !$omp end do
               !$omp end parallel

            else ! nowTimeStamp

               if ( j == 1 ) then
                  !$omp parallel
                  !$omp do schedule(runtime) &
                  !$omp private(k, cell1, cell2, sshGrad)
                  do iEdge = 1, nEdgesOwned
                     cell1 = cellsOnEdge(1,iEdge)
                     cell2 = cellsOnEdge(2,iEdge)
                     ! could put this after with uTemp(maxleveledgetop+1:nvertlevels)=0
                     uTemp(:,iEdge) = 0.0_RKIND
                     sshGrad = splitFact * gravity * &
                               (1.0_RKIND + btrDensityRatio(iEdge)) * &
                               (sshNew(cell2) - sshNew(cell1)) &
                               /dcEdge(iEdge)
                     do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)

                        ! normalBaroclinicVelocityNew =
                        ! normalBaroclinicVelocityOld +
                        !                dt*(-f*normalBaroclinicVelocityPerp
                        !                    + T(u*,w*,p*) + g*grad(SSH*) )
                        ! Here uNew is a work variable containing
                        !  -fEdge(iEdge)*normalBaroclinicVelocityPerp(k,iEdge)
                        uTemp(k,iEdge) = normalBaroclinicVelocityCur(k,iEdge) &
                                 + 1.5_RKIND * dt * (normalVelocityTend(k,iEdge) &
                                 + normalVelocityNew(k,iEdge) &
                                 + sshGrad) &
                                 - 0.5_RKIND * dt * ( normalVelocityTendOld(k,iEdge) &
                                                     +CoriolisTermOld(k,iEdge) )
                     enddo ! vertical

                     do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                        CoriolisTermOld(k,iEdge) = normalVelocityNew(k,iEdge)
                     enddo ! vertical

                  enddo ! iEdge
                  !$omp end do
                  !$omp end parallel

               else ! j

                  !$omp parallel
                  !$omp do schedule(runtime) &
                  !$omp private(k, cell1, cell2, sshGrad)
                  do iEdge = 1, nEdgesOwned
                     cell1 = cellsOnEdge(1,iEdge)
                     cell2 = cellsOnEdge(2,iEdge)
                     ! could put this after with uTemp(maxleveledgetop+1:nvertlevels)=0
                     uTemp(:,iEdge) = 0.0_RKIND
                     sshGrad = splitFact * gravity * &
                               (1.0_RKIND + btrDensityRatio(iEdge)) * &
                               (sshNew(cell2) - sshNew(cell1)) &
                               /dcEdge(iEdge)
                     do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)

                        ! normalBaroclinicVelocityNew =
                        ! normalBaroclinicVelocityOld +
                        !                dt*(-f*normalBaroclinicVelocityPerp
                        !                    + T(u*,w*,p*) + g*grad(SSH*) )
                        ! Here uNew is a work variable containing
                        !  -fEdge(iEdge)*normalBaroclinicVelocityPerp(k,iEdge)
                        uTemp(k,iEdge) = normalBaroclinicVelocityCur(k,iEdge) &
                                 + 1.5_RKIND * dt * (normalVelocityTend(k,iEdge) &
                                 + sshGrad) &
                                 - 0.5_RKIND * dt * normalVelocityTendOld(k,iEdge) &
                                 +             dt * normalVelocityNew(k,iEdge)
                     enddo ! vertical

                     do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                        normalVelocityTendOld(k,iEdge)  = normalVelocityTend(k,iEdge) &
                                                        + sshGrad
                     enddo ! vertical

                  enddo ! iEdge
                  !$omp end do
                  !$omp end parallel

               end if ! j

            end if ! nowTimeStamp

            !$omp parallel
            !$omp do schedule(runtime) &
            !$omp private(k, normalThicknessFluxSum, thicknessSum)
            do iEdge = 1, nEdgesOwned
               ! thicknessSum is initialized outside the loop because
               ! on land boundaries maxLevelEdgeTop=0, but we want to
               ! initialize thicknessSum with a nonzero value to avoid
               ! a NaN.
               normalThicknessFluxSum = layerThickEdgeFlux(minLevelEdgeBot(iEdge),iEdge)* &
                                        uTemp(minLevelEdgeBot(iEdge),iEdge)
               thicknessSum = layerThickEdgeFlux(minLevelEdgeBot(iEdge),iEdge)

               do k = minLevelEdgeBot(iEdge)+1, maxLevelEdgeTop(iEdge)
                  normalThicknessFluxSum = normalThicknessFluxSum + &
                                 layerThickEdgeFlux(k,iEdge)*uTemp(k,iEdge)
                  thicknessSum = thicknessSum + &
                                 layerThickEdgeFlux(k,iEdge)
               enddo
               barotropicForcing(iEdge) = splitFact* &
                              normalThicknessFluxSum/thicknessSum/dt

               do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                  ! These two steps are together here:
                  !{\bf u}'_{k,n+1} =
                  !    {\bf u}'_{k,n} - \Delta t {\overline {\bf G}}
                  !{\bf u}'_{k,n+1/2} = \frac{1}{2}\left(
                  !        {\bf u}^{'}_{k,n} +{\bf u}'_{k,n+1}\right)
                  ! so that normalBaroclinicVelocityNew is at time n+1/2
                  normalBaroclinicVelocityNew(k,iEdge) = 0.5_RKIND*( &
                  normalBaroclinicVelocityCur(k,iEdge) + uTemp(k,iEdge) - &
                         dt * barotropicForcing(iEdge))
               enddo
            enddo ! iEdge
            !$omp end do
            !$omp end parallel

            bottomDepthEdge(:) = 0.0_RKIND
            !$omp parallel
            !$omp do schedule(runtime) &
            !$omp private(cell1, cell2, k, thicknessSum)
            do iEdge = 1, nEdgesHalo(config_num_halos+1)
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
               thicknessSum = layerThickEdgeFlux(minLevelEdgeBot(iEdge),iEdge)
               do k = minLevelEdgeBot(iEdge)+1, maxLevelEdgeTop(iEdge)
                  thicknessSum = thicknessSum + &
                                 layerThickEdgeFlux(k,iEdge)
               enddo
               if (thickEdgeFluxChoice == thickEdgeFluxCenter) then
                  bottomDepthEdge(iEdge) = thicknessSum &
                     - 0.5_RKIND*(sshNew(cell1) + sshNew(cell2))
               else
                  ! btr_solve_wctEdge adds the SSH change to this
                  bottomDepthEdge(iEdge) = thicknessSum
               end if
            enddo ! iEdge
            !$omp end do
            !$omp end parallel

            deallocate(uTemp)

            call mpas_timer_start("se halo normalBaroclinicVelocity")
            call mpas_dmpar_field_halo_exch(domain, &
                              'normalBaroclinicVelocity', timeLevel=2)
            call mpas_timer_stop("se halo normalBaroclinicVelocity")

            call mpas_timer_stop('bcl iters on linear Coriolis')

         end do  ! do j=1,config_n_bcl_iter

         if (config_sync_seaice_pressure_in_time) then
            call ocn_sea_ice_load_add_to_forcing(barotropicForcing)
         end if

         call mpas_timer_start('se halo barotropicForcing')
         call mpas_dmpar_field_halo_exch(domain, 'barotropicForcing')
         call mpas_timer_stop('se halo barotropicForcing')

         call mpas_timer_stop("se bcl vel")

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! END baroclinic iterations on linear Coriolis term
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Stage 2: Barotropic velocity prediction, explicitly subcycled
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         call mpas_timer_start("se btr vel")

         ! The dissipative forward-backward (DFB) stepper advances the
         ! barotropic velocity and then the SSH with nBtrSubcycles
         ! subcycles over one baroclinic time step, m = 0 ... M-1:
         !   u^{AB3} = (23 u^{m} - 16 u^{m-1} + 5 u^{m-2})/12
         !   u^{m+1} = u^{m} + dt/M*(-f*uPerp^{AB3} - g*grad(ssh^{m}) + G)
         !   F^{m+1} = H^{m}*(u^{m+1} + theta*(u^{m+1} - u^{m}))
         !   ssh^{m+1} = ssh^{m} - dt/M*div(F^{m+1})
         ! where g is multiplied by the effective density of the column
         ! over rho_sw, see ocn_time_integration_btr_density.
         ! theta damps fast barotropic gravity waves in place of a time
         ! filter, so normalBarotropicVelocityNew is u^{M} and
         ! barotropicThicknessFlux is the mean of F over the subcycles.
         ! With config_btr_dfb_variable_theta, theta increases under sea
         ! ice. The increase dtheta is applied in the pressure gradient,
         !   grad(ssh^{m} + dtheta*(ssh^{m} - ssh^{m-1})),
         ! see ocn_time_integration_btr_theta.

         btrDt = dt/nBtrSubcycles
         btrTheta = config_btr_dissipation_theta
         if (config_btr_dfb_variable_theta) &
            call ocn_btr_theta_update(seaIcePressure)

         ! Initialize variables for barotropic subcycling
         call mpas_timer_start('btr vel se init')

         call mpas_pool_get_array(statePool, 'sshSubcycle', &
                                              sshSubcycle, 1)
         call mpas_pool_get_array(statePool, 'sshSubcycle', &
                                              sshSubcycleEnd, 2)

         ! The velocities at subcycles m, m-1 and m-2 are held in three
         ! arrays that trade places as the subcycle advances
         call mpas_pool_get_array(statePool, &
                              'normalBarotropicVelocitySubcycle', &
                               btrVelCur, 1)
         btrVelOld   => normalBarotropicVelocitySubcycleOld
         btrVelOlder => normalBarotropicVelocitySubcycleOlder

         if (config_filter_btr_mode) then
            !$omp parallel
            !$omp do schedule(runtime)
            do iEdge = 1, nEdgesAll
               barotropicForcing(iEdge) = 0.0_RKIND
            end do
            !$omp end do
            !$omp end parallel
         endif

         !$omp parallel
         !$omp do schedule(runtime)
         do iCell = 1, nCellsAll
            sshSubcycle(iCell) = sshCur(iCell)
         end do
         !$omp end do

         !$omp do schedule(runtime)
         do iEdge = 1, nEdgesAll
            btrVelCur(iEdge) = normalBarotropicVelocityCur(iEdge)

            ! barotropicThicknessFlux = 0
            barotropicThicknessFlux(iEdge) = 0.0_RKIND
         end do
         !$omp end do
         !$omp end parallel

         call mpas_timer_stop('btr vel se init')

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! BEGIN Barotropic subcycle loop
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         ! Allocate subcycled scratch fields before starting
         ! subcycle loop
         allocate(btrvel_temp(nEdgesAll+1))
         btrvel_temp(:) = 0.0_RKIND
         allocate(btrThickFlux(nEdgesAll+1))
         btrThickFlux(:) = 0.0_RKIND
         allocate(wctEdge(nEdgesAll+1))
         wctEdge(:) = 0.0_RKIND
         allocate(sshPressureDamped(nCellsAll+1))
         sshPressureDamped(:) = 0.0_RKIND

         ! With nValidHalos = n, the SSH is valid on cells out to halo
         ! layer n and the velocities on all edges of those cells. Each
         ! subcycle uses up one layer. The state at the start of the
         ! subcycle is valid on all halo layers.
         nValidHalos = config_num_halos

         ! The pressure gradient reads the tidal potential on every halo
         ! layer. It is computed on halo cells too, but may differ there
         ! from the value of the owner in the last digit (vectorized
         ! cosine), so update it to be independent of the partition.
         if (config_use_tidal_potential_forcing) then
            call mpas_dmpar_field_halo_exch(domain, 'tidalPotentialEta')
         end if

         call mpas_timer_start('btr se subcycle loop')
         do j = 1, nBtrSubcycles

            ! Update halos if needed
            if (nValidHalos < 1) then

               call mpas_timer_start('se halo subcycle')
               call mpas_dmpar_exch_group_reuse_halo_exch(domain, &
                    subcycleGroupName, timeLevel=1)
               call mpas_timer_stop('se halo subcycle')

               nValidHalos = config_num_halos
            end if ! halo update

            ! Subtract the tidal potential from the current subcycle
            ! ssh, if needed, so that the tidal potential terms are
            ! included in the pressure gradient.
            sshPressure => sshSubcycle
            if (config_use_tidal_potential_forcing) then
               call mpas_pool_get_array(forcingPool, &
                                     'sshSubcycleCurWithTides', &
                                      sshSubcycleCurWithTides)
               call mpas_pool_get_array(forcingPool, &
                                       'tidalPotentialEta', &
                                        tidalPotentialEta)

               !$omp parallel
               !$omp do schedule(runtime)
               do iCell = 1, nCellsAll
                  sshSubcycleCurWithTides(iCell) = &
                           sshSubcycle(iCell) - &
                        tidalPotentialEta(iCell) - &
                     pgf_sal_on * pgf_sal(iCell) - &
                     (1.0_RKIND - pgf_sal_on) * self_attraction_and_loading_beta* &
                           sshSubcycle(iCell)
               end do
               !$omp end do
               !$omp end parallel

               sshPressure => sshSubcycleCurWithTides
            end if ! tidal potential forcing

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! Barotropic subcycle: BACKWARD START
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! The AB3 extrapolation in the first subcycle needs the
            ! velocities one and two subcycles before the start. They
            ! come from the tendency at the start, so no barotropic
            ! history is carried between baroclinic time steps.
            if (j == 1) then

               nEdges = nEdgesHalo(nValidHalos)

               !$omp parallel
               !$omp do schedule(runtime) &
               !$omp private(i, cell1, cell2, eoe, CoriolisTerm, &
               !$omp         btrVelTend, temp_mask)
               do iEdge = 1, nEdges

                  temp_mask = edgeMask(minLevelEdgeBot(iEdge),iEdge)

                  cell1 = cellsOnEdge(1,iEdge)
                  cell2 = cellsOnEdge(2,iEdge)

                  ! Compute the barotropic Coriolis term, -f*uPerp
                  CoriolisTerm = 0.0_RKIND
                  do i = 1, nEdgesOnEdge(iEdge)
                     eoe = edgesOnEdge(i,iEdge)
                     CoriolisTerm = CoriolisTerm &
                                  + weightsOnEdge(i,iEdge)* &
                                    btrVelCur(eoe)*fEdge(eoe)
                  end do
                  if (config_disable_vel_coriolis) CoriolisTerm = 0.0_RKIND

                  btrVelTend = CoriolisTerm - gravity* &
                               (sshPressure(cell2) - sshPressure(cell1) &
                                + btrDensityRatio(iEdge)* &
                                 (sshSubcycle(cell2) - sshSubcycle(cell1))) &
                               /dcEdge(iEdge) + barotropicForcing(iEdge)

                  btrVelOld(iEdge) = temp_mask* &
                          (btrVelCur(iEdge) - btrDt*btrVelTend)
                  btrVelOlder(iEdge) = temp_mask* &
                          (btrVelCur(iEdge) - 2.0_RKIND*btrDt*btrVelTend)

               end do ! edges
               !$omp end do
               !$omp end parallel

               ! The variable dissipation needs the SSH one subcycle
               ! before the start
               if (config_btr_dfb_variable_theta) then
                  call btr_solve_wctEdge(btrVelCur, sshSubcycle, sshNew, &
                                         bottomDepthEdge, wctEdge)
                  call ocn_btr_theta_ssh_start(nCellsHalo(nValidHalos-1), &
                                         btrDt, btrVelCur, wctEdge, &
                                         sshSubcycle, sshSubcycleOld)
               end if

               nValidHalos = nValidHalos - 1

            end if ! backward start

            ! Add the variable part of the dissipation to the SSH of
            ! the pressure gradient, and keep the SSH for the next subcycle
            if (config_btr_dfb_variable_theta) then
               call ocn_btr_theta_pressure(nCellsHalo(nValidHalos), &
                                           sshSubcycle, sshSubcycleOld, &
                                           sshPressure, sshPressureDamped)
               sshPressure => sshPressureDamped

               !$omp parallel
               !$omp do schedule(runtime)
               do iCell = 1, nCellsAll
                  sshSubcycleOld(iCell) = sshSubcycle(iCell)
               end do
               !$omp end do
               !$omp end parallel
            end if

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! Barotropic subcycle: VELOCITY, forward in SSH
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! Extrapolate the velocity for the Coriolis term to the
            ! middle of this subcycle (third-order Adams-Bashforth),
            ! which keeps the explicit Coriolis term stable
            nEdges = nEdgesHalo(nValidHalos+1)

            !$omp parallel
            !$omp do schedule(runtime)
            do iEdge = 1, nEdges
               btrvel_temp(iEdge) = (23.0_RKIND*btrVelCur(iEdge) &
                                   - 16.0_RKIND*btrVelOld(iEdge) &
                                   +  5.0_RKIND*btrVelOlder(iEdge)) &
                                   / 12.0_RKIND
            end do
            !$omp end do
            !$omp end parallel

            ! The oldest velocity is no longer needed, so its array
            ! receives the new velocity
            btrVelNew => btrVelOlder

            nEdges = nEdgesHalo(nValidHalos)

            !$omp parallel
            !$omp do schedule(runtime) &
            !$omp private(i, cell1, cell2, eoe, CoriolisTerm, &
            !$omp         temp_mask)
            do iEdge = 1, nEdges

               temp_mask = edgeMask(minLevelEdgeBot(iEdge),iEdge)

               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)

               ! Compute the barotropic Coriolis term, -f*uPerp
               CoriolisTerm = 0.0_RKIND
               do i = 1, nEdgesOnEdge(iEdge)
                  eoe = edgesOnEdge(i,iEdge)
                  CoriolisTerm = CoriolisTerm &
                               + weightsOnEdge(i,iEdge)* &
                                 btrvel_temp(eoe)*fEdge(eoe)
               end do
               if (config_disable_vel_coriolis) CoriolisTerm = 0.0_RKIND

               btrVelNew(iEdge) = temp_mask* &
                    (btrVelCur(iEdge) &
                     + btrDt*(CoriolisTerm - gravity* &
                         (sshPressure(cell2) - sshPressure(cell1) &
                          + btrDensityRatio(iEdge)* &
                           (sshSubcycle(cell2) - sshSubcycle(cell1))) &
                         /dcEdge(iEdge) + barotropicForcing(iEdge)))

            end do ! edges
            !$omp end do
            !$omp end parallel

            ! The sea-ice load changes with the SSH of this subcycle.
            ! There is no change yet in the backward start.
            if (config_sync_seaice_pressure_in_time) then
               call ocn_sea_ice_load_btr_vel(statePool, 1, 1, 0.0_RKIND, &
                                             btrDt, nEdges, btrVelNew)
            end if

            ! The continuity equation uses the new velocity extrapolated
            ! by theta times its increment, which damps gravity waves
            !$omp parallel
            !$omp do schedule(runtime)
            do iEdge = 1, nEdges
               btrvel_temp(iEdge) = btrVelNew(iEdge) + btrTheta* &
                                   (btrVelNew(iEdge) - btrVelCur(iEdge))
            end do
            !$omp end do
            !$omp end parallel

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! Barotropic subcycle: SSH, backward in velocity
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! Compute barotropic thickness at the edge. Note this
            ! matches the sum of baroclinic thicknesses at this edge.
            call btr_solve_wctEdge(btrvel_temp, sshSubcycle, sshNew, &
                                   bottomDepthEdge, wctEdge)

            if (nValidHalos <= 1) then
               nCells = nCellsOwned
            else
               nCells = nCellsHalo(nValidHalos-1)
            endif

            !$omp parallel
            !$omp do schedule(runtime)
            do iEdge = 1, nEdges
               btrThickFlux(iEdge) = btrvel_temp(iEdge)*wctEdge(iEdge)

               barotropicThicknessFlux(iEdge) = &
               barotropicThicknessFlux(iEdge) + btrThickFlux(iEdge)
            end do ! edges
            !$omp end do

            !$omp do schedule(runtime) &
            !$omp private(i, iEdge, sshTend)
            do iCell = 1, nCells
               sshTend = 0.0_RKIND
               do i = 1, nEdgesOnCell(iCell)
                  iEdge = edgesOnCell(i, iCell)
                  sshTend = sshTend + edgeSignOnCell(i, iCell)* &
                            btrThickFlux(iEdge)*dvEdge(iEdge)
               end do ! edges on cell

               ! SSHnew = SSHold + dt/J*(-div(Flux))
               sshSubcycle(iCell) = sshSubcycle(iCell) &
                                  + btrDt*sshTend/areaCell(iCell)
            end do ! cells
            !$omp end do
            !$omp end parallel

            nValidHalos = nValidHalos - 1

            ! advance the velocities by one subcycle
            btrVelOlder => btrVelOld
            btrVelOld   => btrVelCur
            btrVelCur   => btrVelNew

         end do ! j=1,nBtrSubcycles
         call mpas_timer_stop('btr se subcycle loop')

         deallocate(btrvel_temp)
         deallocate(btrThickFlux)
         deallocate(wctEdge)
         deallocate(sshPressureDamped)

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! END Barotropic subcycle loop
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         ! Take normalBarotropicVelocity from the last subcycle and
         ! normalize the sum of F
         call mpas_timer_start('btr se norm')

         !$omp parallel
         !$omp do schedule(runtime)
         do iEdge = 1, nEdgesOwned
            barotropicThicknessFlux(iEdge) = &
            barotropicThicknessFlux(iEdge)/nBtrSubcycles

            normalBarotropicVelocityNew(iEdge) = btrVelCur(iEdge)
         end do
         !$omp end do

         ! ocn_wetting_drying_verify reads the final subcycled SSH from
         ! time level 2
         !$omp do schedule(runtime)
         do iCell = 1, nCellsOwned
            sshSubcycleEnd(iCell) = sshSubcycle(iCell)
         end do
         !$omp end do
         !$omp end parallel

         call mpas_timer_stop('btr se norm')

         ! boundary update on F
         call mpas_timer_start("se halo F and btr vel")
         call mpas_dmpar_exch_group_create(domain, finalBtrGroupName)

         call mpas_dmpar_exch_group_add_field(domain, &
                                           finalBtrGroupName, &
                                          'barotropicThicknessFlux')
         call mpas_dmpar_exch_group_add_field(domain, &
                                           finalBtrGroupName, &
                                          'normalBarotropicVelocity', &
                                           timeLevel=2)

         call mpas_dmpar_exch_group_full_halo_exch(domain, &
                                                   finalBtrGroupName)

         call mpas_dmpar_exch_group_destroy(domain,finalBtrGroupName)
         call mpas_timer_stop("se halo F and btr vel")

         ! Iterations before the last one build the state at time n+1/2.
         ! The DFB stepper returns the velocity at time n+1, so average
         ! it with the velocity at time n.
         if (splitExplicitStep < numTSIterations) then
            !$omp parallel
            !$omp do schedule(runtime)
            do iEdge = 1, nEdgesAll
               normalBarotropicVelocityNew(iEdge) = 0.5_RKIND* &
                          (normalBarotropicVelocityCur(iEdge) + &
                           normalBarotropicVelocityNew(iEdge))
            end do
            !$omp end do
            !$omp end parallel
         end if

         ! Check that you can compute SSH using the total sum or the
         ! individual increments over the barotropic subcycles.
         ! efficiency: This next block of code is really a check for
         ! debugging, and can be removed later.
         call mpas_timer_start('btr se ssh verif')

         ! Correction velocity
         !   normalVelocityCorrection = (Flux - Sum(h u*))/H
         ! or, for the full latex version:
         !{\bf u}^{corr} = \left( {\overline {\bf F}}
         !  - \sum_{k=1}^{N^{edge}} h_{k,*}^{edge}
         ! {\bf u}_k^{avg} \right)
         ! \left/ \sum_{k=1}^{N^{edge}} h_{k,*}^{edge}   \right.

         nEdges = nEdgesHalo(config_num_halos-1 )
         allocate(uTemp(nVertLevels,nEdges))

         !Compute uTemp
         ! velocity for normalVelocityCorrection is
         ! normalBarotropicVelocity +
         ! normalBaroclinicVelocity + uBolus
         !$omp parallel
         !$omp do schedule(runtime)
         do iEdge = 1, nEdges
            uTemp(:,iEdge) = normalBarotropicVelocityNew(iEdge) &
                         + normalBaroclinicVelocityNew(:,iEdge)
         end do
         !$omp end do
         !$omp end parallel

         call ocn_GM_add_to_transport_vel(uTemp, nEdges, &
                                          nVertLevels)
         call ocn_MLE_add_to_transport_vel(uTemp, nEdges)

         !$omp parallel
         !$omp do schedule(runtime) &
         !$omp private(k)
         do iEdge = 1, nEdges
            do k = 1, nVertLevels
               normalTransportVelocity(k,iEdge) =  &
                          normalBarotropicVelocityNew(iEdge)   + &
                          normalBaroclinicVelocityNew(k,iEdge)
            end do
         end do
         !$omp end do
         !$omp end parallel
         call ocn_GM_add_to_transport_vel(normalTransportVelocity, nEdges, &
                                          nVertLevels)
         call ocn_MLE_add_to_transport_vel(normalTransportVelocity, nEdges)

         !$omp parallel
         !$omp do schedule(runtime) &
         !$omp private(cell1, cell2, k, normalThicknessFluxSum, &
         !$omp         thicknessSum, normalVelocityCorrection)
         do iEdge = 1, nEdges

            if (thickEdgeFluxChoice == thickEdgeFluxUpwind) then
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
               do k=1,nVertLevels
                  ! initialize layerThickEdgeFlux to avoid divide by
                  ! zero and NaN problems.
                  layerThickEdgeFlux(k,iEdge) = -1.0e34_RKIND
               end do
               do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                  if (uTemp(k,iEdge) > 0.0_RKIND) then
                     layerThickEdgeFlux(k,iEdge) = layerThicknessCur(k,cell1)
                  elseif (uTemp(k,iEdge) < 0.0_RKIND) then
                     layerThickEdgeFlux(k,iEdge) = layerThicknessCur(k,cell2)
                  else
                     layerThickEdgeFlux(k,iEdge) = &
                                         max(layerThicknessCur(k,cell1), &
                                             layerThicknessCur(k,cell2))
                  end if
               end do
            endif
            ! thicknessSum is initialized outside the loop because
            ! on land boundaries maxLevelEdgeTop=0, but I want to
            ! initialize thicknessSum with a nonzero value to avoid
            ! a NaN.
            normalThicknessFluxSum = layerThickEdgeFlux(minLevelEdgeBot(iEdge),iEdge)* &
                                     uTemp(minLevelEdgeBot(iEdge),iEdge)
            thicknessSum  = layerThickEdgeFlux(minLevelEdgeBot(iEdge),iEdge)

            do k = minLevelEdgeBot(iEdge)+1, maxLevelEdgeTop(iEdge)
               normalThicknessFluxSum = normalThicknessFluxSum + &
                                        layerThickEdgeFlux(k,iEdge)*&
                                        uTemp(k,iEdge)
               thicknessSum = thicknessSum + &
                              layerThickEdgeFlux(k,iEdge)
            enddo

            normalVelocityCorrection = useVelocityCorrection* &
                          ((barotropicThicknessFlux(iEdge) - &
                            normalThicknessFluxSum)/thicknessSum)

            do k = 1, nVertLevels

               ! normalTransportVelocity = normalBarotropicVelocity
               !                         + normalBaroclinicVelocity
               !                         + normalGMBolusVelocity
               !                         + normalMLEvelocity
               !                         + normalVelocityCorrection
               ! This is the velocity used in advective terms for layerThickness
               ! and tracers in tendency calls in stage 3.
               normalTransportVelocity(k,iEdge) = edgeMask(k,iEdge)*( &
                          normalTransportVelocity(k,iEdge) + &
                          normalVelocityCorrection)
            enddo

         end do ! iEdge
         !$omp end do
         !$omp end parallel

         deallocate(uTemp)

         call mpas_timer_stop('btr se ssh verif')

         call mpas_timer_stop("se btr vel")

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Stage 3: Tracer, density, pressure, vert velocity prediction
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         ! only compute tendencies for active tracers on last large iteration
         if (splitExplicitStep < numTSIterations) then
            activeTracersOnly = .true.
         else
            activeTracersOnly = .false.
         endif

         ! Thickness tendency computations and thickness halo updates
         ! are completed before tracer tendency computations to allow
         ! monotonic advection.

         call mpas_timer_start('se thick tend')

         ! compute vertAleTransportTop.  Use normalTransportVelocity
         ! for advection of layerThickness and tracers.
         ! Use time level 1 values of layerThickness and
         ! layerThickEdgeFlux because layerThickness has not yet
         ! been computed for time level 2.
         call mpas_timer_start('thick vert trans vel top')
#ifdef MPAS_OPENACC
         !$acc enter data copyin(layerThicknessCur, sshCur)
         !$acc update device(layerThickEdgeFlux, normalTransportVelocity)
#endif
         if (associated(highFreqThicknessNew)) then
#ifdef MPAS_OPENACC
            !$acc enter data copyin(highFreqThicknessNew)
#endif
            call ocn_vert_transport_velocity_top( &
                 verticalMeshPool, layerThicknessCur, &
                 layerThickEdgeFlux, normalTransportVelocity, sshCur, &
                 dt, vertAleTransportTop, err, highFreqThicknessNew)
#ifdef MPAS_OPENACC
            !$acc exit data delete(highFreqThicknessNew)
#endif
         else
            call ocn_vert_transport_velocity_top( &
                 verticalMeshPool, layerThicknessCur, &
                 layerThickEdgeFlux, normalTransportVelocity, sshCur, &
                 dt, vertAleTransportTop, err)
         endif
#ifdef MPAS_OPENACC
         !$acc exit data delete(layerThicknessCur, sshCur)
         !$acc update host(vertAleTransportTop, normalTransportVelocity)
#endif
         call mpas_timer_stop('thick vert trans vel top')

         call ocn_tend_thick(tendPool, forcingPool)

         call mpas_timer_stop('se thick tend')

         ! update halo for thickness tendencies
         call mpas_timer_start("se halo thickness")

         call mpas_dmpar_field_halo_exch(domain, 'tendLayerThickness')

         call mpas_timer_stop("se halo thickness")

         call mpas_timer_start('se tracer tend', .false.)
         call ocn_tend_tracer(tendPool, statePool, forcingPool, &
                              meshPool, swForcingPool, &
                              dt, activeTracersOnly, 2)

         call mpas_pool_get_array(tracersPool, 'activeTracers', &
                                                tracersGroupCur, 1)
         call mpas_pool_get_array(tracersPool, 'activeTracers', &
                                                tracersGroupNew, 2)
         call mpas_pool_get_array(statePool,   'normalVelocity', &
                                                normalVelocityCur, 1)
         call mpas_pool_get_array(tracersTendPool,'activeTracersTend', &
                                                   activeTracersTend)

#ifdef MPAS_OPENACC
         !$acc enter data copyin(layerThicknessNew, normalVelocityNew)
         !$acc enter data copyin(normalBarotropicVelocityNew, &
         !$acc                   normalBaroclinicVelocityNew)
         !$acc enter data copyin(activeTracersNew)
         !$acc update device(layerThickEdgeFlux)
         if (config_use_freq_filtered_thickness) then
            !$acc enter data copyin(lowFreqDivergenceNew)
            !$acc enter data copyin(lowFreqDivergenceCur)
            !$acc enter data copyin(lowFreqDivergenceTend)
         endif
         if (splitExplicitStep < numTSIterations) then
            !$acc update device (normalTransportVelocity)
            !$acc enter data copyin(atmosphericPressure, seaIcePressure)
            !$acc enter data copyin(sshNew)
            !$acc update device(tracersSurfaceValue)
            if ( associated(normalGMBolusVelocity) ) then
               !$acc update device (normalGMBolusVelocity)
            end if
            if ( associated(normalMLEVelocity) ) then
               !$acc update device (normalMLEvelocity)
            end if
            if ( associated(frazilSurfacePressure) ) then
               !$acc enter data copyin(frazilSurfacePressure)
            endif
            if (landIcePressureOn) then
               !$acc enter data copyin(landIcePressure)
               !$acc enter data copyin(landIceDraft)
            endif
            if (config_use_freq_filtered_thickness) then
               !$acc enter data copyin(highFreqThicknessNew)
               !$acc enter data copyin(highFreqThicknessCur)
            endif
         elseif (splitExplicitStep == numTSIterations) then
            !$acc enter data copyin(layerThicknessCur)
            !$acc enter data copyin(layerThicknessTend)
            !$acc enter data copyin(normalBaroclinicVelocityCur,sshCur)
            if (config_compute_active_tracer_budgets) then
               !$acc update device(activeTracerHorizontalAdvectionEdgeFlux)
               !$acc update device(activeTracerHorizontalAdvectionTendency)
               !$acc update device(activeTracerVerticalAdvectionTendency)
               !$acc update device(activeTracerHorMixTendency)
               !$acc update device(activeTracerSurfaceFluxTendency)
               !$acc update device(temperatureShortWaveTendency)
               !$acc update device(activeTracerNonLocalTendency)
            endif
         endif
#endif

         call mpas_timer_stop('se tracer tend')

         ! update halo for tracer tendencies
         call mpas_timer_start("se halo tracers")

         call mpas_pool_begin_iteration(tracersTendPool)
         do while (mpas_pool_get_next_member(tracersTendPool, &
                                             groupItr) )
            if (groupItr%memberType == MPAS_POOL_FIELD ) then
               ! Only compute tendencies for active tracers if
               ! activeTracersOnly flag is true.
               if (.not. activeTracersOnly .or. &
                   trim(groupItr%memberName)=='activeTracersTend') then
                  call mpas_dmpar_field_halo_exch(domain, &
                                                  groupItr%memberName)
               end if
            end if
         end do
         call mpas_timer_stop("se halo tracers")

         call mpas_timer_start('se loop fini')

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !  If iterating, reset variables for next iteration
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         if (splitExplicitStep < numTSIterations) then

            ! Get indices for dynamic tracers (Includes T&S).
            call mpas_pool_get_dimension_scalar(tracersPool,'activeGRP_start',&
                                                             startIndex)
            call mpas_pool_get_dimension_scalar(tracersPool,'activeGRP_end', &
                                                             endIndex)

            ! Only need T & S for earlier iterations,
            ! then all the tracers needed the last time through.

!! Keeping this calc on the CPU for now
#ifdef MPAS_OPENACC
            !$acc update host(layerThicknessNew)
            !$acc update host(activeTracersNew)
            !$acc update host(tracersSurfaceValue)
#else
            !$omp parallel
            !$omp do schedule(runtime) private(i, k, temp_h, temp)
#endif
            do iCell = 1, nCellsAll
            do k = minLevelCell(iCell), maxLevelCell(iCell)

               ! this is h_{n+1}
               temp_h = layerThicknessCur(k,iCell) + dt* &
               layerThicknessTend(k,iCell)

               ! this is h_{n+1/2}
               layerThicknessNew(k,iCell) = 0.5* &
               (layerThicknessCur(k,iCell) + temp_h)

               do i = startIndex, endIndex
                  ! This is Phi at n+1
                  temp = (tracersGroupCur(i,k,iCell)* &
                          layerThicknessCur(k,iCell) + dt* &
                          activeTracersTend(i,k,iCell))/temp_h

                  ! This is Phi at n+1/2
                  tracersGroupNew(i,k,iCell) = 0.5_RKIND* &
                            (tracersGroupCur(i,k,iCell) + temp)
               end do ! tracer index
            end do ! vertical
            end do ! iCell
#ifndef MPAS_OPENACC
            !$omp end do
            !$omp end parallel
#endif

#ifdef MPAS_OPENACC
            !$acc update device(layerThicknessNew)
            !$acc update device(activeTracersNew)
#endif

            if (config_use_freq_filtered_thickness) then

#ifdef MPAS_OPENACC
               !$acc parallel loop present(minLevelCell, maxLevelCell) &
               !$acc   present(highFreqThicknessNew) &
               !$acc   present(highFreqThicknessCur) &
               !$acc   present(lowFreqDivergenceNew) &
               !$acc   present(lowFreqDivergenceCur) &
               !$acc   present(lowFreqDivergenceTend)
#else
               !$omp parallel
               !$omp do schedule(runtime) private(k, temp)
#endif
               do iCell = 1, nCellsAll
               do k = minLevelCell(iCell), maxLevelCell(iCell)

                  ! h^{hf}_{n+1} was computed in Stage 1

                  ! this is h^{hf}_{n+1/2}
                  highFreqThicknessNew(k,iCell) = 0.5_RKIND* &
                             (highFreqThicknessCur(k,iCell) + &
                              highFreqThicknessNew(k,iCell))

                  ! this is D^{lf}_{n+1}
                  temp = lowFreqDivergenceCur(k,iCell) + dt* &
                         lowFreqDivergenceTend(k,iCell)

                  ! this is D^{lf}_{n+1/2}
                  lowFreqDivergenceNew(k,iCell) = 0.5_RKIND* &
                           (lowFreqDivergenceCur(k,iCell) + temp)
               end do
               end do
#ifndef MPAS_OPENACC
               !$omp end do
               !$omp end parallel
#endif
            end if

#ifdef MPAS_OPENACC
            !$acc parallel loop collapse(2) present(normalVelocityNew) &
            !$acc   present(normalBaroclinicVelocityNew, edgeMask) &
            !$acc   present(normalBarotropicVelocityNew)
#else
            !$omp parallel
            !$omp do schedule(runtime) private(k)
#endif
            do iEdge = 1, nEdgesAll
            do k = 1, nVertLevels

               ! u = normalBarotropicVelocity + normalBaroclinicVelocity
               ! here normalBaroclinicVelocity is at time n+1/2
               ! This is u used in next iteration or step
               normalVelocityNew(k,iEdge) = edgeMask(k,iEdge)* &
                         ( normalBarotropicVelocityNew(iEdge) + &
                           normalBaroclinicVelocityNew(k,iEdge) )

            enddo
            end do ! iEdge
#ifndef MPAS_OPENACC
            !$omp end do
            !$omp end parallel
#endif

            ! Efficiency note: We really only need this to compute
            ! layerThickEdgeFlux, density, pressure, and SSH
            ! in this diagnostics solve.
            call ocn_diagnostic_solve(dt, statePool, forcingPool, &
                                      meshPool, verticalMeshPool, scratchPool, &
                                      tracersPool, 2, full=.false.)

            if ( config_use_GM .and. config_GM_closure == 'geometric') then
               ! Compute the eddy energy tendency for the GEOMETRIC parameterization
               call ocn_GM_eddyEnergy_tendency(statePool, meshPool, tendPool, dt, 1)
               call mpas_dmpar_field_halo_exch(domain, 'tendTotalParamEddyEnergy')

               ! eddyEnergy at n+1
               do iCell = 1, nCellsAll
                  !totalParamEddyEnergyNew(iCell) = totalParamEddyEnergyCur(iCell)
                  totalParamEddyEnergyNew(iCell) = totalParamEddyEnergyCur(iCell) &
                                                 + dt * totalParamEddyEnergyTend(iCell)

                  ! Cap the total parameterized eddy energy using configured bounds
                  totalParamEddyEnergyNew(iCell) = max( config_GM_geometric_backgroundEddyEnergy, &
                     min(config_GM_geometric_maximumEddyEnergy, totalParamEddyEnergyNew(iCell)) )
               end do

               ! Save the old tendency of the eddy energy
               do iCell = 1, nCellsAll
                  totalParamEddyEnergyTendOld(iCell) = totalParamEddyEnergyTend(iCell)
               end do
            endif

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! If large iteration complete, compute all variables at
         ! time n+1
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         elseif (splitExplicitStep == numTSIterations) then

            ! The predictor-corrector scheme is applied to the layer thickenss
            ! equation.
            ! h_{*}   = h_{n} + hTend_{h_{n}}
            ! h_{n+1} = h_{n} + hTend_{0.5*(h_{n}+h_{*})}

#ifdef MPAS_OPENACC
            !$acc parallel loop gang present (layerThicknessNew,   &
            !$acc    minLevelCell, maxLevelCell,layerThicknessCur, &
            !$acc    layerThicknessTend)
#else
            !$omp parallel
            !$omp do schedule(runtime) private(k)
#endif
            do iCell = 1, nCellsAll
#ifdef MPAS_OPENACC
            !$acc loop vector
#endif
            do k = minLevelCell(iCell), maxLevelCell(iCell)
               ! this is h_{*}
               layerThicknessNew(k,iCell) = &
                                     layerThicknessCur(k,iCell) + &
                                  dt*layerThicknessTend(k,iCell)
            end do
            end do
#ifndef MPAS_OPENACC
            !$omp end do
            !$omp end parallel
#endif

            ! Compute layerThicknessTend again
            !   layerThickTend from 0.5 * (h_{n} + h_{*})
            if ( nowTimeStamp /= initialTimeStamp .or. config_do_restart ) then

               ! With upwind thickness, layerThickEdgeFlux is computed below
               ! because it needs the velocity. Constant thickness stays as is.
               if (thickEdgeFluxChoice == thickEdgeFluxCenter) then
#ifdef MPAS_OPENACC
               !$acc parallel loop present(layerThickEdgeFlux,layerThicknessNew, &
               !$acc    layerThicknessCur, minLevelEdgeBot, maxLevelEdgeTop, &
               !$acc    cellsOnEdge)
#else
               !$omp parallel
               !$omp do schedule(runtime) private(cell1, cell2, k)
#endif
               do iEdge = 1, nEdgesAll
                 ! initialize layerThicknessFlux to avoid divide by zero and NaN problems.
                 layerThickEdgeFlux(:, iEdge) = -1.0e34_RKIND
                 cell1 = cellsOnEdge(1,iEdge)
                 cell2 = cellsOnEdge(2,iEdge)
                 do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                   ! central differenced
                   layerThickEdgeFlux(k,iEdge) = &
                      0.25_RKIND * (layerThicknessNew(k,cell1) + layerThicknessNew(k,cell2)) &
                    + 0.25_RKIND * (layerThicknessCur(k,cell1) + layerThicknessCur(k,cell2))
                 end do
               end do
#ifndef MPAS_OPENACC
               !$omp end do
               !$omp end parallel
#endif
               end if ! centered thickness

               allocate(uTemp(nVertLevels,nEdgesAll))

               !Compute uTemp
               ! velocity for normalVelocityCorrectionection is
               ! normalBarotropicVelocity +
               ! normalBaroclinicVelocity + uBolus
               !$omp parallel
               !$omp do schedule(runtime)
               do iEdge = 1, nEdges
                  uTemp(:,iEdge) = normalBarotropicVelocityNew(iEdge) &
                               + normalBaroclinicVelocityNew(:,iEdge)
               end do
               !$omp end do
               !$omp end parallel

               call ocn_GM_add_to_transport_vel(uTemp, nEdges, &
                                                nVertLevels)
               call ocn_MLE_add_to_transport_vel(uTemp, nEdges)

               !$omp parallel
               !$omp do schedule(runtime) &
               !$omp private(k)
               do iEdge = 1, nEdges
                  do k = 1, nVertLevels
                     normalTransportVelocity(k,iEdge) =  &
                                normalBarotropicVelocityNew(iEdge)   + &
                                normalBaroclinicVelocityNew(k,iEdge)
                  end do
               end do
               !$omp end do
               !$omp end parallel

               call ocn_GM_add_to_transport_vel(normalTransportVelocity, nEdges, &
                                                nVertLevels)
               call ocn_MLE_add_to_transport_vel(normalTransportVelocity, nEdges)

#ifdef MPAS_OPENACC
               if (thickEdgeFluxChoice == thickEdgeFluxUpwind) then
                  !$acc update host(layerThicknessNew, layerThicknessCur)
               end if
#endif
               !$omp parallel
               !$omp do schedule(runtime) &
               !$omp private(cell1, cell2, k, normalThicknessFluxSum, &
               !$omp         thicknessSum, normalVelocityCorrection)
               do iEdge = 1, nEdges

                  if (thickEdgeFluxChoice == thickEdgeFluxUpwind) then
                     cell1 = cellsOnEdge(1,iEdge)
                     cell2 = cellsOnEdge(2,iEdge)
                     layerThickEdgeFlux(:,iEdge) = -1.0e34_RKIND
                     do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
                        if (uTemp(k,iEdge) > 0.0_RKIND) then
                           layerThickEdgeFlux(k,iEdge) = 0.5_RKIND* &
                              (layerThicknessNew(k,cell1) + &
                               layerThicknessCur(k,cell1))
                        elseif (uTemp(k,iEdge) < 0.0_RKIND) then
                           layerThickEdgeFlux(k,iEdge) = 0.5_RKIND* &
                              (layerThicknessNew(k,cell2) + &
                               layerThicknessCur(k,cell2))
                        else
                           layerThickEdgeFlux(k,iEdge) = 0.5_RKIND* &
                              max(layerThicknessNew(k,cell1) + &
                                  layerThicknessCur(k,cell1),  &
                                  layerThicknessNew(k,cell2) + &
                                  layerThicknessCur(k,cell2))
                        end if
                     end do
                  end if

                  ! thicknessSum is initialized outside the loop because
                  ! on land boundaries maxLevelEdgeTop=0, but I want to
                  ! initialize thicknessSum with a nonzero value to avoid
                  ! a NaN.
                  normalThicknessFluxSum = layerThickEdgeFlux(minLevelEdgeBot(iEdge),iEdge)* &
                                           uTemp(minLevelEdgeBot(iEdge),iEdge)
                  thicknessSum  = layerThickEdgeFlux(minLevelEdgeBot(iEdge),iEdge)

                  do k = minLevelEdgeBot(iEdge)+1, maxLevelEdgeTop(iEdge)
                     normalThicknessFluxSum = normalThicknessFluxSum + &
                                              layerThickEdgeFlux(k,iEdge)*&
                                              uTemp(k,iEdge)
                     thicknessSum = thicknessSum + &
                                    layerThickEdgeFlux(k,iEdge)
                  enddo

                     normalVelocityCorrection = useVelocityCorrection* &
                                   ((barotropicThicknessFlux(iEdge) - &
                                     normalThicknessFluxSum)/thicknessSum)

                  do k = 1, nVertLevels
                     normalTransportVelocity(k,iEdge) = edgeMask(k,iEdge)*( &
                                normalTransportVelocity(k,iEdge) + &
                                normalVelocityCorrection)
                  enddo

               end do ! iEdge
               !$omp end do
               !$omp end parallel
#ifdef MPAS_OPENACC
               if (thickEdgeFluxChoice == thickEdgeFluxUpwind) then
                  !$acc update device(layerThickEdgeFlux)
               end if
#endif

               deallocate(uTemp)

#ifdef MPAS_OPENACC
               !$acc parallel loop gang vector &
               !$acc          present(maxLevelCell, zMid, zTop, layerThicknessNew, &
               !$acc          layerThicknessCur, bottomDepth, minLevelCell) &
               !$acc          private(k)
#else
               !$omp parallel
               !$omp do schedule(runtime) private(k)
#endif
               do iCell = 1, nCellsAll

                  ! Compute zMid, the z-coordinate of the middle of the layer.
                  ! Compute zTop, the z-coordinate of the top of the layer.
                  ! Note the negative sign, since bottomDepth is positive
                  ! and z-coordinates are negative below the surface.
                  k = maxLevelCell(iCell)
                  zMid(k:nVertLevels,iCell) = -bottomDepth(iCell) + &
                     0.5_RKIND*(0.5*(layerThicknessNew(k,iCell)+layerThicknessCur(k,iCell)))
                  zTop(k:nVertLevels,iCell) = -bottomDepth(iCell) + &
                     (0.5*(layerThicknessNew(k,iCell)+layerThicknessCur(k,iCell)))

                  do k = maxLevelCell(iCell)-1, minLevelCell(iCell), -1
                     zMid(k,iCell) = zMid(k+1,iCell)  &
                       + 0.25_RKIND*(  layerThicknessNew(k+1,iCell) &
                                    +  layerThicknessNew(k  ,iCell)) &
                       + 0.25_RKIND*(  layerThicknessCur(k+1,iCell) &
                                    +  layerThicknessCur(k  ,iCell))

                     zTop(k,iCell) = zTop(k+1,iCell)  &
                       + (0.5*(layerThicknessNew(k  ,iCell)+layerThicknessCur(k  ,iCell)))
                  end do

               end do
#ifndef MPAS_OPENACC
               !$omp end do
               !$omp end parallel
#endif


#ifdef MPAS_OPENACC
               !$acc update device(normalTransportVelocity)
#endif

               call ocn_vert_transport_velocity_top( &
                    verticalMeshPool, layerThicknessCur, &
                    layerThickEdgeFlux, normalTransportVelocity,sshCur, dt, &
                    vertAleTransportTop, err)

               call ocn_tend_thick(tendPool, forcingPool)

               call mpas_timer_start("se halo thickness")
               call mpas_dmpar_field_halo_exch(domain, 'tendLayerThickness')
               call mpas_timer_stop("se halo thickness")

#ifdef MPAS_OPENACC
            !$acc parallel loop gang present (layerThicknessNew,   &
            !$acc    minLevelCell, maxLevelCell,layerThicknessCur, &
            !$acc    layerThicknessTend)
#else
            !$omp parallel
            !$omp do schedule(runtime) private(k)
#endif
               do iCell = 1, nCellsAll
#ifdef MPAS_OPENACC
            !$acc loop vector
#endif
               do k = minLevelCell(iCell), maxLevelCell(iCell)
                  ! this is h_{n+1} = h_{n} + dt * hTend_{n+0.5}
                  layerThicknessNew(k,iCell) = &
                                         layerThicknessCur(k,iCell) + &
                                     dt*layerThicknessTend(k,iCell)
               end do
               end do
#ifndef MPAS_OPENACC
               !$omp end do
               !$omp end parallel
#endif

            endif ! nowTimeStamp


#ifdef MPAS_OPENACC
            !$acc parallel present(minLevelCell, maxLevelCell) &
            !$acc   present(layerThicknessTend) &
            !$acc   present(layerThicknessCur) &
            !$acc   present(minLevelEdgeBot, maxLevelEdgeTop) &
            !$acc   present(layerThickEdgeFlux) &
            !$acc   present(activeTracerHorizontalAdvectionEdgeFlux) &
            !$acc   present(layerThicknessNew) &
            !$acc   present(activeTracerHorizontalAdvectionTendency) &
            !$acc   present(activeTracerVerticalAdvectionTendency) &
            !$acc   present(activeTracerHorMixTendency) &
            !$acc   present(activeTracerSurfaceFluxTendency) &
            !$acc   present(temperatureShortWaveTendency) &
            !$acc   present(activeTracerNonLocalTendency)
#endif

            if (config_compute_active_tracer_budgets) then

#ifdef MPAS_OPENACC
               !$acc loop gang
#else
               !$omp parallel
               !$omp do schedule(runtime) private(k)
#endif
               do iEdge = 1, nEdgesAll
#ifdef MPAS_OPENACC
               !$acc loop seq
#endif
               do k= minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
#ifdef MPAS_OPENACC
               !$acc loop vector
#endif
                  do iTracer = 1, size(activeTracerHorizontalAdvectionEdgeFlux,1)
                     activeTracerHorizontalAdvectionEdgeFlux(iTracer,k,iEdge) = &
                     activeTracerHorizontalAdvectionEdgeFlux(iTracer,k,iEdge) / &
                          layerThickEdgeFlux(k,iEdge)
                  enddo
               enddo
               enddo
#ifndef MPAS_OPENACC
               !$omp end do
#endif

#ifdef MPAS_OPENACC
               !$acc loop gang
#else
               !$omp do schedule(runtime) private(k)
#endif
               do iCell = 1, nCellsAll
               do k= minLevelCell(iCell), maxLevelCell(iCell)
#ifdef MPAS_OPENACC
               !$acc loop vector
                  do iTracer = 1, size(activeTracerHorizontalAdvectionTendency,1)
                     activeTracerHorizontalAdvectionTendency(iTracer,k,iCell) = &
                     activeTracerHorizontalAdvectionTendency(iTracer,k,iCell) / &
                               layerThicknessNew(k,iCell)

                     activeTracerVerticalAdvectionTendency(iTracer,k,iCell) = &
                     activeTracerVerticalAdvectionTendency(iTracer,k,iCell) / &
                               layerThicknessNew(k,iCell)

                     activeTracerHorMixTendency(iTracer,k,iCell) = &
                     activeTracerHorMixTendency(iTracer,k,iCell) / &
                                layerThicknessNew(k,iCell)

                     activeTracerSurfaceFluxTendency(iTracer,k,iCell) = &
                     activeTracerSurfaceFluxTendency(iTracer,k,iCell) / &
                                layerThicknessNew(k,iCell)

                     activeTracerNonLocalTendency(iTracer,k,iCell) = &
                     activeTracerNonLocalTendency(iTracer,k,iCell) / &
                                layerThicknessNew(k,iCell)
                  end do
#else
                  activeTracerHorizontalAdvectionTendency(:,k,iCell) = &
                  activeTracerHorizontalAdvectionTendency(:,k,iCell) / &
                            layerThicknessNew(k,iCell)

                  activeTracerVerticalAdvectionTendency(:,k,iCell) = &
                  activeTracerVerticalAdvectionTendency(:,k,iCell) / &
                            layerThicknessNew(k,iCell)

                  activeTracerHorMixTendency(:,k,iCell) = &
                  activeTracerHorMixTendency(:,k,iCell) / &
                             layerThicknessNew(k,iCell)

                  activeTracerSurfaceFluxTendency(:,k,iCell) = &
                  activeTracerSurfaceFluxTendency(:,k,iCell) / &
                             layerThicknessNew(k,iCell)

                  activeTracerNonLocalTendency(:,k,iCell) = &
                  activeTracerNonLocalTendency(:,k,iCell) / &
                             layerThicknessNew(k,iCell)
#endif

                  temperatureShortWaveTendency(k,iCell) = &
                  temperatureShortWaveTendency(k,iCell) / &
                             layerThicknessNew(k,iCell)
               end do
               end do
#ifndef MPAS_OPENACC
               !$omp end do
               !$omp end parallel
#endif
            endif

#ifdef MPAS_OPENACC
            !$acc end parallel
#endif

! This tracer block is still computed on the CPU
#ifdef MPAS_OPENACC
            !$acc update host(layerThicknessNew)
            !$acc update host(layerThicknessCur, layerThicknessTend)
            !$acc update host(activeTracersNew)
            !$acc update host(tracersSurfaceValue)
#endif

            call mpas_pool_begin_iteration(tracersPool)
            do while (mpas_pool_get_next_member(tracersPool, &
                                                groupItr) )
               if (groupItr%memberType == MPAS_POOL_FIELD) then
                  configName = 'config_use_'//trim(groupItr%memberName)
                  call mpas_pool_get_config(domain%configs, &
                                configName, config_use_tracerGroup)

                  if ( config_use_tracerGroup ) then
                     call mpas_pool_get_array(tracersPool, &
                                              groupItr%memberName, &
                                              tracersGroupCur, 1)
                     call mpas_pool_get_array(tracersPool, &
                                              groupItr%memberName, &
                                              tracersGroupNew, 2)

                     modifiedGroupName = &
                             trim(groupItr % memberName) // 'Tend'
                     call mpas_pool_get_array(tracersTendPool, &
                                              modifiedGroupName, &
                                              tracersGroupTend)

                     !$omp parallel
                     !$omp do schedule(runtime) private(k)
                     do iCell = 1, nCellsAll
                     do k = minLevelCell(iCell), maxLevelCell(iCell)
                        tracersGroupNew(:,k,iCell) = &
                       (tracersGroupCur(:,k,iCell) * &
                        layerThicknessCur(k,iCell) + dt* &
                       tracersGroupTend(:,k,iCell))/ &
                        layerThicknessNew(k,iCell)
                     end do
                     end do
                     !$omp end do
                     !$omp end parallel

                     ! limit salinity in separate loop
                     if (trim(groupItr%memberName) == &
                         'activeTracers' ) then
                        !$omp parallel
                        !$omp do schedule(runtime) private(k)
                        do iCell = 1, nCellsAll
                        do k = minLevelCell(iCell), maxLevelCell(iCell)
                           tracersGroupNew(indexSalinity,k,iCell) = &
                           max(0.001_RKIND,  &
                           tracersGroupNew(indexSalinity,k,iCell))
                        end do
                        end do
                        !$omp end do
                        !$omp end parallel
                     end if

                     ! Reset debugTracers to fixed value at the surface
                     if (trim(groupItr % memberName) == &
                         'debugTracers' .and. &
                         config_reset_debugTracers_near_surface) then

                        !$omp parallel
                        !$omp do schedule(runtime) private(k, lat)
                        do iCell = 1, nCellsAll

                           ! Reset tracer1 to 2 in top n layers
                           do k = minLevelCell(iCell), minLevelCell(iCell)+config_reset_debugTracers_top_nLayers-1
                                tracersGroupNew(1,k,iCell) = 2.0_RKIND
                           end do

                           ! Reset tracer2 to 2 in top n layers
                           ! in zonal bands, and 1 outside
                           lat = latCell(iCell)*180.0_RKIND/pi
                           if (     lat>-60.0.and.lat<-55.0 &
                                .or.lat>-40.0.and.lat<-35.0 &
                                .or.lat>- 2.5.and.lat<  2.5 &
                                .or.lat> 35.0.and.lat< 40.0 &
                                .or.lat> 55.0.and.lat< 60.0 ) then
                              do k = minLevelCell(iCell), minLevelCell(iCell)+config_reset_debugTracers_top_nLayers-1
                                 tracersGroupNew(2,k,iCell) = 2.0_RKIND
                              end do
                           else
                              do k = minLevelCell(iCell), minLevelCell(iCell)+config_reset_debugTracers_top_nLayers-1
                                 tracersGroupNew(2,k,iCell) = 1.0_RKIND
                              end do
                           end if

                           ! Reset tracer3 to 2 in top n layers
                           ! in zonal bands, and 1 outside
                           lat = latCell(iCell)*180.0_RKIND/pi
                           if (     lat>-55.0.and.lat<-50.0 &
                                .or.lat>-35.0.and.lat<-30.0 &
                                .or.lat>-15.0.and.lat<-10.0 &
                                .or.lat> 10.0.and.lat< 15.0 &
                                .or.lat> 30.0.and.lat< 35.0 &
                                .or.lat> 50.0.and.lat< 55.0 ) then
                              do k = minLevelCell(iCell), minLevelCell(iCell)+config_reset_debugTracers_top_nLayers-1
                                 tracersGroupNew(3,k,iCell) = 2.0_RKIND
                              end do
                           else
                              do k = minLevelCell(iCell), minLevelCell(iCell)+config_reset_debugTracers_top_nLayers-1
                                 tracersGroupNew(3,k,iCell) = 1.0_RKIND
                              end do
                           end if
                        end do ! cells
                        !$omp end do
                        !$omp end parallel
                     end if ! debug tracers
                  end if ! use tracer group
               end if ! tracer
            end do ! tracer group

#ifdef MPAS_OPENACC
            !$acc update device(layerThicknessNew)
            !$acc update device(activeTracersNew)
#endif

            if (config_use_freq_filtered_thickness) then
#ifdef MPAS_OPENACC
               !$acc parallel present(minLevelCell, maxLevelCell) &
               !$acc   present(lowFreqDivergenceNew) &
               !$acc   present(lowFreqDivergenceCur) &
               !$acc   present(lowFreqDivergenceTend)
#endif

#ifdef MPAS_OPENACC
               !$acc loop gang
#else
               !$omp parallel
               !$omp do schedule(runtime) private(k)
#endif
               do iCell = 1, nCellsAll
#ifdef MPAS_OPENACC
               !$acc loop vector
#endif
               do k = minLevelCell(iCell), maxLevelCell(iCell)

                  ! h^{hf}_{n+1} was computed in Stage 1

                  ! this is D^{lf}_{n+1}
                  lowFreqDivergenceNew(k,iCell) = &
                  lowFreqDivergenceCur(k,iCell) + dt* &
                  lowFreqDivergenceTend(k,iCell)
               end do
               end do
#ifndef MPAS_OPENACC
               !$omp end do
               !$omp end parallel
#endif

#ifdef MPAS_OPENACC
               !$acc end parallel
#endif

            end if

            ! Recompute final u to go on to next step.
            ! u_{n+1} = normalBarotropicVelocity_{n+1} +
            !           normalBaroclinicVelocity_{n+1}
            ! Right now normalBaroclinicVelocityNew is at time n+1/2,
            ! so back compute to get normalBaroclinicVelocity at
            ! time n+1 using normalBaroclinicVelocity_{n+1/2} =
            !            1/2*(normalBaroclinicVelocity_n + u_Bcl_{n+1})
            ! so the following lines are
            ! u_{n+1} = normalBarotropicVelocity_{n+1} +
            !         2*normalBaroclinicVelocity_{n+1/2} -
            !         normalBaroclinicVelocity_n
            ! note that normalBaroclinicVelocity is recomputed at the
            ! beginning of the next timestep due to Imp Vert mixing,
            ! so normalBaroclinicVelocity does not have to be
            ! recomputed here.

#ifdef MPAS_OPENACC
            !$acc parallel present(minLevelEdgeBot, maxLevelEdgeTop) &
            !$acc   present(normalVelocityNew) &
            !$acc   present(normalBarotropicVelocityNew) &
            !$acc   present(normalBaroclinicVelocityNew) &
            !$acc   present(normalBaroclinicVelocityCur)
#endif

#ifdef MPAS_OPENACC
            !$acc loop gang
#else
            !$omp parallel
            !$omp do schedule(runtime) private(k)
#endif
            do iEdge = 1, nEdgesAll
#ifdef MPAS_OPENACC
            !$acc loop vector
#endif
            do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
               normalVelocityNew(k,iEdge) = &
                               normalBarotropicVelocityNew(iEdge) + &
                             2*normalBaroclinicVelocityNew(k,iEdge) - &
                               normalBaroclinicVelocityCur(k,iEdge)
            end do
            end do ! iEdges
#ifndef MPAS_OPENACC
            !$omp end do
            !$omp end parallel
#endif

#ifdef MPAS_OPENACC
            !$acc end parallel
#endif

         endif ! splitExplicitStep

#ifdef MPAS_OPENACC
         !$acc exit data copyout(layerThicknessNew)
         !$acc exit data copyout(normalVelocityNew)
         !$acc exit data delete(normalBarotropicVelocityNew, &
         !$acc                  normalBaroclinicVelocityNew)
         !$acc exit data copyout(activeTracersNew)
         !$acc update host(layerThickEdgeFlux)
         if (config_use_freq_filtered_thickness) then
            !$acc exit data copyout(lowFreqDivergenceNew)
            !$acc exit data delete(lowFreqDivergenceCur)
            !$acc exit data delete(lowFreqDivergenceTend)
         endif
         if (splitExplicitStep < numTSIterations) then
            if (config_use_gm) then
               !$acc update host(vertGMBolusVelocityTop)
            end if
            if (config_submesoscale_enable) then
               !$acc update host(vertMLEBolusVelocityTop)
            end if
            !$acc exit data delete (atmosphericPressure, seaIcePressure)
            !$acc exit data copyout(sshNew)
            !$acc update host(layerThickEdgeMean)
            !$acc update host(relativeVorticity, circulation)
            !$acc update host(vertTransportVelocityTop, &
            !$acc             relativeVorticityCell, &
            !$acc             divergence, &
            !$acc             kineticEnergyCell, &
            !$acc             tangentialVelocity, &
            !$acc             vertVelocityTop)
            !$acc update host(normRelVortEdge, normPlanetVortEdge, &
            !$acc             normalizedRelativeVorticityCell)
            !$acc update host (surfacePressure)
            !$acc update host(zMid, zTop)
            !$acc update host(tracersSurfaceValue)
            !$acc update host(normalVelocitySurfaceLayer)
            !$acc update host(density, potentialDensity, displacedDensity)
            !$acc update host(thermExpCoeff,  &
            !$acc&            salineContractCoeff)
            !$acc update host(montgomeryPotential, pressure)
            if (landIcePressureOn) then
               !$acc exit data delete(landIcePressure)
               !$acc exit data delete(landIceDraft)
            endif
            if (config_use_freq_filtered_thickness) then
               !$acc exit data copyout(highFreqThicknessNew)
               !$acc exit data delete(highFreqThicknessCur)
            endif
            if ( associated(frazilSurfacePressure) ) then
               !$acc exit data delete(frazilSurfacePressure)
            endif
         elseif (splitExplicitStep == numTSIterations) then
            !$acc exit data delete(layerThicknessCur, layerThicknessTend)
            !$acc exit data delete(normalBaroclinicVelocityCur,sshCur)
            if (config_compute_active_tracer_budgets) then
               !$acc update host(activeTracerHorizontalAdvectionEdgeFlux)
               !$acc update host(activeTracerHorizontalAdvectionTendency)
               !$acc update host(activeTracerVerticalAdvectionTendency)
               !$acc update host(activeTracerHorMixTendency)
               !$acc update host(activeTracerSurfaceFluxTendency)
               !$acc update host(temperatureShortWaveTendency)
               !$acc update host(activeTracerNonLocalTendency)
            endif
         endif
#endif

         call mpas_timer_stop('se loop fini')
         call mpas_timer_stop('se loop')

      end do  ! outer timestep loop (splitExplicitStep)

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! END large iteration loop
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      call mpas_timer_start("se implicit vert mix")

      ! Call ocean diagnostic solve in preparation for vertical mixing.
      ! Note it is called again after vertical mixing, because u and
      ! tracers change. For Richardson vertical mixing, only density,
      ! layerThickEdgeFlux, and kineticEnergyCell need to be computed.
      ! For kpp, more variables may be needed.  Either way, this could
      ! be made more efficient by only computing what is needed for the
      ! implicit vmix routine that follows.
#ifdef MPAS_OPENACC
      !$acc enter data copyin(layerThicknessNew, normalVelocityNew)
      !$acc update device (normalTransportVelocity)
      if (config_use_gm) then
         !$acc update device (normalGMBolusVelocity)
      end if
      if (config_submesoscale_enable) then
         !$acc update device (normalMLEVelocity)
      end if
      !$acc enter data copyin(atmosphericPressure, seaIcePressure)
      !$acc enter data copyin(sshNew)
      !$acc enter data copyin(activeTracersNew)
      !$acc update device(tracersSurfaceValue)
      if ( associated(frazilSurfacePressure) ) then
         !$acc enter data copyin(frazilSurfacePressure)
      endif
      if (landIcePressureOn) then
         !$acc enter data copyin(landIcePressure)
         !$acc enter data copyin(landIceDraft)
      endif
#endif
      call ocn_diagnostic_solve(dt, statePool, forcingPool, meshPool, verticalMeshPool, &
                                scratchPool, tracersPool, 2)

      call mpas_dmpar_field_halo_exch(domain, 'surfaceFrictionVelocity')
      call mpas_dmpar_field_halo_exch(domain, 'tangentialVelocity')
#ifdef MPAS_OPENACC
      !$acc update host(layerThickEdgeFlux, layerThickEdgeMean)
      !$acc update host(relativeVorticity, circulation)
      if (config_use_gm) then
         !$acc update host (vertGMBolusVelocityTop)
      end if
      if (config_submesoscale_enable) then
         !$acc update host (vertMLEBolusVelocityTop)
      end if
      !$acc update host(vertTransportVelocityTop, &
      !$acc             relativeVorticityCell, &
      !$acc             divergence, &
      !$acc             kineticEnergyCell, &
      !$acc             tangentialVelocity, &
      !$acc             vertVelocityTop)
      !$acc update host(normRelVortEdge, normPlanetVortEdge, &
      !$acc             normalizedRelativeVorticityCell)
      !$acc update host (surfacePressure)
      !$acc update host(zMid, zTop)
      !$acc exit data copyout(sshNew)
      !$acc exit data delete(activeTracersNew)
      !$acc update host(tracersSurfaceValue)
      !$acc update host(normalVelocitySurfaceLayer)
      !$acc exit data delete (atmosphericPressure, seaIcePressure)
      !$acc update host(density, potentialDensity, displacedDensity)
      !$acc update host(thermExpCoeff,  &
      !$acc&            salineContractCoeff)
      !$acc update host(montgomeryPotential, pressure)
      !$acc update host(RiTopOfCell, &
      !$acc             BruntVaisalaFreqTop)
      !$acc update host(tracersSurfaceLayerValue, &
      !$acc             indexSurfaceLayerDepth, &
      !$acc             normalVelocitySurfaceLayer, &
      !$acc             sfcFlxAttCoeff, &
      !$acc             surfaceFluxAttenuationCoefficientRunoff)
      if ( associated(frazilSurfacePressure) ) then
         !$acc exit data delete(frazilSurfacePressure)
      endif
      if (landIcePressureOn) then
         !$acc exit data delete(landIcePressure)
         !$acc exit data delete(landIceDraft)
      endif
      !$acc exit data delete(layerThicknessNew, normalVelocityNew)
#endif

      call ocn_vmix_implicit(dt, meshPool, statePool, forcingPool, &
                             scratchPool, err, 2)

      ! Compute the eddy energy tendency for the GEOMETRIC parameterization
      ! and time integration of the eddy energy
      if (config_use_gm .and. config_GM_closure == 'geometric') then
         useAB2 = (.not. ((.not. config_do_restart) .and. &
                          (nowTimeStamp == initialTimeStamp)))

         if (useAB2) then
            ! Restart or later timestep: AB2
            gmTendTimeLevel = 1
         else
            ! Initial time + not restart: precitor-corrector
            gmTendTimeLevel = 2
         endif

         ! Compute eddy energy tendency for the GEOMETRIC parameterization
         call ocn_GM_eddyEnergy_tendency(statePool, meshPool, tendPool, dt, gmTendTimeLevel)
         call mpas_dmpar_field_halo_exch(domain, 'tendTotalParamEddyEnergy')

         if (useAB2) then

            do iCell = 1, nCellsAll
               totalParamEddyEnergyNew(iCell) = totalParamEddyEnergyCur(iCell) &
                  + 1.5_RKIND * dt * totalParamEddyEnergyTend(iCell) &
                  - 0.5_RKIND * dt * totalParamEddyEnergyTendOld(iCell)

               ! Save the old tendency of the eddy energy
               totalParamEddyEnergyTendOld(iCell) = totalParamEddyEnergyTend(iCell)
            end do

         else

            do iCell = 1, nCellsAll
               totalParamEddyEnergyNew(iCell) = totalParamEddyEnergyCur(iCell) &
                  + dt * 0.5_RKIND * ( totalParamEddyEnergyTendOld(iCell) + &
                                       totalParamEddyEnergyTend(iCell) )
            end do

         endif

         ! Cap the total parameterized eddy energy using configured bounds
         do iCell = 1, nCellsAll
            totalParamEddyEnergyNew(iCell) = &
               max( config_GM_geometric_backgroundEddyEnergy,   &
                     min(config_GM_geometric_maximumEddyEnergy, &
                         totalParamEddyEnergyNew(iCell)) )
         end do

      endif ! config_use_gm

      ! Update halo on u and tracers, which were just updated for
      ! implicit vertical mixing.  If not done, this leads to lack of
      ! volume conservation.  It is required because halo updates in
      ! stage 3 are only conducted on tendencies, not on the velocity
      ! and tracer fields.  So this update is required to communicate
      ! the change due to implicit vertical mixing across the boundary.

      call mpas_timer_start('se vmix halos')

      call mpas_timer_start('se vmix halos normalVelFld')
      call mpas_dmpar_field_halo_exch(domain, 'normalVelocity', &
                                      timeLevel=2)
      call mpas_timer_stop('se vmix halos normalVelFld')

      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr) )
         if (groupItr%memberType == MPAS_POOL_FIELD) then

            ! Reset iAge to zero where mask == 0
            if (config_use_idealAgeTracers.and.trim(groupItr%memberName) == 'idealAgeTracers') then
                call mpas_pool_get_array(tracersPool, &
                                         groupItr%memberName, &
                                         tracersGroupNew, 2)
                call mpas_pool_get_subpool(forcingPool, &
                                           'tracersIdealAgeFields', &
                                            tracersIdealAgeFieldsPool)
                call mpas_pool_get_array(tracersIdealAgeFieldsPool, &
                                         'idealAgeTracersIdealAgeMask', &
                                          tracerGroupIdealAgeMask)

                !$omp parallel
                !$omp do schedule(runtime)
                do iCell = 1, nCellsOwned
                   tracersGroupNew(1,1,iCell) = tracerGroupIdealAgeMask(1,iCell)*tracersGroupNew(1,1,iCell)
                end do ! cells
                !$omp end do
                !$omp end parallel
             endif

            ! Halo update on all tracer groups
            call mpas_dmpar_field_halo_exch(domain, groupItr%memberName, timeLevel=2)

         end if
      end do

      call mpas_timer_stop('se vmix halos')

      call mpas_timer_stop("se implicit vert mix")

      if ( configVertAdvMethod == vertAdvRemap ) then

         call mpas_timer_start("vertical remap")

         call mpas_pool_get_array(statePool, 'layerThicknessLag', layerThicknessLagNew, 2)

         ! Store the current, Lagrangian location for computation of the
         ! Eulerian vertical velocity induced by remapping
         layerThicknessLagNew = layerThicknessNew

         ! Perform the remapping
         call ocn_remap_vert_state(block, err)

         call mpas_timer_stop("vertical remap")

      end if

      call mpas_timer_start('se fini')

#ifdef MPAS_OPENACC
      !$acc enter data copyin(layerThicknessNew, normalVelocityNew)
      if (config_prescribe_velocity) then
         !$acc enter data copyin(normalVelocityCur)
      endif
      if (config_prescribe_thickness) then
         !$acc enter data copyin(layerThicknessCur)
      endif
      !$acc update device (normalTransportVelocity)
      if (config_use_gm) then
         !$acc update device (normalGMBolusVelocity)
      end if
      if (config_submesoscale_enable) then
         !$acc update device (normalMLEvelocity)
      end if
      !$acc enter data copyin(atmosphericPressure, seaIcePressure)
      !$acc enter data copyin(sshNew)
      !$acc enter data copyin(activeTracersNew)
      !$acc update device(tracersSurfaceValue)
      if ( associated(frazilSurfacePressure) ) then
         !$acc enter data copyin(frazilSurfacePressure)
      endif
      if (landIcePressureOn) then
         !$acc enter data copyin(landIcePressure)
         !$acc enter data copyin(landIceDraft)
      endif
#endif
      if (config_prescribe_velocity) then
#ifdef MPAS_OPENACC
         !$acc parallel loop collapse(2) present(normalVelocityNew, normalVelocityCur)
#else
         !$omp parallel
         !$omp do schedule(runtime) private(k)
#endif
         do iEdge = 1, nEdgesAll
         do k=1,nVertLevels
            normalVelocityNew(k,iEdge) = normalVelocityCur(k,iEdge)
         end do
         end do
#ifndef MPAS_OPENACC
         !$omp end do
         !$omp end parallel
#endif
      end if

      if (config_prescribe_thickness) then
#ifdef MPAS_OPENACC
         !$acc parallel loop collapse(2) present(layerThicknessNew, layerThicknessCur)
#else
         !$omp parallel
         !$omp do schedule(runtime) private(k)
#endif
         do iCell = 1, nCellsAll
         do k=1,nVertLevels
            layerThicknessNew(k,iCell) = layerThicknessCur(k,iCell)
         end do
         end do
#ifndef MPAS_OPENACC
         !$omp end do
         !$omp end parallel
#endif
      end if

      call ocn_diagnostic_solve(dt, statePool, forcingPool, meshPool, verticalMeshPool, &
                                scratchPool, tracersPool, 2)

      call mpas_timer_start('se final mpas reconstruct', .false.)

#ifdef MPAS_OPENACC
      !$acc enter data create(velocityX, velocityY, velocityZ)
      !$acc enter data create(velocityZonal, velocityMeridional)
      !$acc enter data create(gradSSHX, gradSSHY, gradSSHZ)
      !$acc enter data create(gradSSHZonal, gradSSHMeridional)
      !$acc enter data create(surfaceVelocity, SSHGradient)
#endif

      call mpas_reconstruct_gpu(meshPool, normalVelocityNew,       &
                                velocityX, velocityY, velocityZ,   &
                                velocityZonal, velocityMeridional, &
                                includeHalos = .true.)

      call mpas_reconstruct_gpu(meshPool, gradSSH,               &
                                gradSSHX, gradSSHY, gradSSHZ,    &
                                gradSSHZonal, gradSSHMeridional, &
                                includeHalos = .true.)

      call mpas_timer_stop('se final mpas reconstruct')

#ifdef MPAS_OPENACC
      !$acc parallel loop present(surfaceVelocity, velocityZonal, velocityMeridional, &
      !$acc   SSHGradient, gradSSHZonal, gradSSHMeridional)
#else
      !$omp parallel
      !$omp do schedule(runtime)
#endif
      do iCell = 1, nCellsAll
         surfaceVelocity(indexSurfaceVelocityZonal,iCell) = &
                                   velocityZonal(minLevelCell(iCell),iCell)
         surfaceVelocity(indexSurfaceVelocityMeridional,iCell) = &
                                   velocityMeridional(minLevelCell(iCell),iCell)

         SSHGradient(indexSSHGradientZonal,iCell) = gradSSHZonal(iCell)
         SSHGradient(indexSSHGradientMeridional,iCell) = &
                                               gradSSHMeridional(iCell)
      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif

#ifdef MPAS_OPENACC
      !$acc update host(layerThickEdgeFlux, layerThickEdgeMean)
      !$acc update host(relativeVorticity, circulation)
      if (config_use_gm) then
         !$acc update host(vertGMBolusVelocityTop)
      end if
      if (config_submesoscale_enable) then
         !$acc update host(vertMLEBolusVelocityTop)
      end if
      !$acc update host(vertTransportVelocityTop, &
      !$acc             relativeVorticityCell, &
      !$acc             divergence, &
      !$acc             kineticEnergyCell, &
      !$acc             tangentialVelocity, &
      !$acc             vertVelocityTop)
      !$acc update host(normRelVortEdge, normPlanetVortEdge, &
      !$acc             normalizedRelativeVorticityCell)
      !$acc update host (surfacePressure)
      !$acc update host(zMid, zTop)
      !$acc exit data copyout(sshNew)
      !$acc exit data delete(activeTracersNew)
      !$acc update host(tracersSurfaceValue)
      !$acc update host(normalVelocitySurfaceLayer)
      !$acc exit data delete (atmosphericPressure, seaIcePressure)
      if ( associated(frazilSurfacePressure) ) then
         !$acc exit data delete(frazilSurfacePressure)
      endif
      if (landIcePressureOn) then
         !$acc exit data delete(landIcePressure)
         !$acc exit data delete(landIceDraft)
      endif
      !$acc exit data copyout(layerThicknessNew, normalVelocityNew)
      !$acc update host(density, potentialDensity, displacedDensity)
      !$acc update host(thermExpCoeff,  &
      !$acc&            salineContractCoeff)
      !$acc update host(montgomeryPotential, pressure)
      !$acc update host(RiTopOfCell, &
      !$acc             BruntVaisalaFreqTop)
      !$acc update host(tracersSurfaceLayerValue, &
      !$acc             indexSurfaceLayerDepth, &
      !$acc             normalVelocitySurfaceLayer, &
      !$acc             sfcFlxAttCoeff, &
      !$acc             surfaceFluxAttenuationCoefficientRunoff)
      if (config_prescribe_velocity) then
         !$acc exit data delete(normalVelocityCur)
      endif
      if (config_prescribe_thickness) then
         !$acc exit data delete(layerThicknessCur)
      endif
      !$acc exit data copyout(velocityX, velocityY, velocityZ)
      !$acc exit data copyout(gradSSHX, gradSSHY, gradSSHZ)
      !$acc exit data copyout(velocityZonal, velocityMeridional)
      !$acc exit data copyout(gradSSHZonal, gradSSHMeridional)
      !$acc exit data copyout(surfaceVelocity, SSHGradient)
#endif

      call ocn_time_average_coupled_accumulate(statePool,forcingPool,2)

      if (config_use_GM .or. config_submesoscale_enable) then
         call ocn_reconstruct_eddy_vectors(meshPool)
      end if

      deallocate(bottomDepthEdge)

      ! get current time & setup num TS iteration
      nowTime = mpas_get_clock_time(domain%clock, MPAS_NOW, err)
      call mpas_get_time(nowTime, dateTimeString=nowTimeStamp)

      call mpas_timer_stop('se fini')
      call mpas_timer_stop("se timestep")

   end subroutine ocn_time_integrator_split_ab2_dfb!}}}

!***********************************************************************
!
!  routine ocn_time_integration_split_ab2_dfb_init
!
!> \brief   Initialize split-explicit AB2 time stepping with the
!>          dissipative forward-backward barotropic stepper
!> \author  Mark Petersen, Hyun Kang
!> \date    December 2026
!> \details
!>  This routine initializes variables required for the split-explicit
!>  AB2 method with the dissipative forward-backward barotropic stepper.
!
!-----------------------------------------------------------------------

   subroutine ocn_time_integration_split_ab2_dfb_init(domain)!{{{

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: &
         domain      !< [inout] data structure containing most variables

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: &
         statePool,      &! structure containing model state
         meshPool,       &! structure containing mesh fields
         tracersPool      ! structure containing tracer fields

      integer ::         &
         iCell, iEdge, k,&! loop indices for cell, edge and vertical
         kmax,           &! index of deepest active edge
         ierr,           &! local error flag
         cell1, cell2     ! neighbor cell indices across edge

      integer, dimension(:), pointer :: maxLevelEdgeTop
      integer, dimension(:,:), pointer :: cellsOnEdge

      real (kind=RKIND) ::       &
         normalThicknessFluxSum, &! vertical sum of thick flux
         layerThicknessSum,      &! vertical sum of layer thickness
         layerThicknessEdge1      ! layer thickness on edge

      real (kind=RKIND), dimension(:), pointer :: &
         refBottomDepth,         &! reference bottom depth
         normalBarotropicVelocity ! normal barotropic velocity

      real (kind=RKIND), dimension(:,:), pointer :: &
         layerThickness,          &! layer thickness cell center
         normalBaroclinicVelocity,&! normal baroclinic velocity
         normalVelocity            ! normal velocity (total)

      type (mpas_timeInterval_type) :: &! various time step calculations
         fullTimeStep,       &! full model time step
         barotropicTimeStep, &! barotropic time step
         remainder,          &! remaining time after interval division
         zeroInterval         ! zero timestep for comparing remainder

      integer, pointer :: nVertLevels, nCells, nEdges

      integer (kind=I8KIND) :: nBtrSubcyclesI8

      real (kind=RKIND) :: dt ! baroclinic time step (s)

      ! End preamble
      !-----------------------------------------------------------------
      ! Begin code

      !*** Determine the number of barotropic subcycles based on the
      !*** ratio of time steps

      nowTime = mpas_get_clock_time(domain%clock, MPAS_NOW, ierr)

      call mpas_set_timeInterval( zeroInterval, S=0 )
      call mpas_set_timeInterval( fullTimeStep , timeString=config_dt )
      call mpas_set_timeInterval( barotropicTimeStep, &
                                             timeString=config_btr_dt )

      !*** transfer to I8 for division step
      nBtrSubcyclesI8 = nBtrSubcycles
      call mpas_interval_division( nowTime, fullTimeStep, &
                       barotropicTimeStep, nBtrSubcyclesI8, remainder )
      nBtrSubcycles = nBtrSubcyclesI8

      if ( remainder > zeroInterval ) then
         nBtrSubcycles = nBtrSubcycles + 1
      end if

      !*** Set initial time stamp
      call mpas_get_time(nowTime, dateTimeString=initialTimeStamp)
      call mpas_get_time(nowTime, dateTimeString=nowTimeStamp)

      !*** Set mask for using velocity correction
      if (config_vel_correction) then
         useVelocityCorrection = 1.0_RKIND
      else
         useVelocityCorrection = 0.0_RKIND
      endif

      !*** The backward start and the first subcycle each use up one
      !*** halo layer before the first halo update
      if (config_num_halos < 2) then
         call mpas_log_write( &
            'config_btr_stepper = ''dissipative-forward-backward'' ' // &
            'requires config_num_halos >= 2', MPAS_LOG_CRIT)
      end if

      if (config_btr_dissipation_theta < 0.0_RKIND) then
         call mpas_log_write( &
            'config_btr_dissipation_theta must not be negative: $r', &
            MPAS_LOG_CRIT, realArgs=(/ config_btr_dissipation_theta /))
      end if

      call mpas_get_timeInterval(fullTimeStep, dt=dt)
      call ocn_btr_theta_init(domain, dt/nBtrSubcycles)

      !*** Determine the time integration type and set associated masks

      select case (trim(config_time_integrator))

      case ('split_explicit_ab2')
         splitFact = 1.0_RKIND
         call mpas_log_write( '*******************************************************************************')
         call mpas_log_write( 'The split explicit AB2 time integration is configured to use: $i barotropic subcycles', &
            intArgs=(/ nBtrSubcycles /) )
         call mpas_log_write( 'of the dissipative forward-backward barotropic stepper with theta = $r', &
            realArgs=(/ config_btr_dissipation_theta /) )
         call mpas_log_write( '*******************************************************************************')

      case default
         call mpas_log_write('Incorrect choice config_time_integrator',&
                             MPAS_LOG_CRIT)

      end select

      if (trim(config_thickness_flux_type) == 'upwind') then
         thickEdgeFluxChoice = thickEdgeFluxUpwind
      elseif (trim(config_thickness_flux_type) == 'constant') then
         thickEdgeFluxChoice = thickEdgeFluxConstant
      else
         thickEdgeFluxChoice = thickEdgeFluxCenter
      end if
      !*** set number of baroclinic iterations on each outer
      !*** time step iteration (number can be different on the
      !*** first and last time step iteration)

      numTSIterations     = config_n_ts_iter
      allocate(numClinicIterations(numTSIterations))

      numClinicIterations    = config_n_bcl_iter_mid ! most iterations
      numClinicIterations(1) = config_n_bcl_iter_beg ! first iteration
      numClinicIterations(numTSIterations)=config_n_bcl_iter_end !last

      !*** Initialize some variables if not a restart

      if (.not. config_do_restart) then

         !*** Initialize z-level mesh variables from h, read in from
         !*** input file.

         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block%structs, 'mesh', meshPool)

         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels', nVertLevels)
         call mpas_pool_get_dimension(block % dimensions, 'nCells', nCells)
         call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdges)

         call mpas_pool_get_array(statePool, 'layerThickness', &
                                              layerThickness, 1)
         call mpas_pool_get_array(statePool, 'normalVelocity', &
                                              normalVelocity, 1)
         call mpas_pool_get_array(statePool, 'normalBarotropicVelocity', &
                                              normalBarotropicVelocity, 1)
         call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity', &
                                              normalBaroclinicVelocity, 1)

         call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDepth)
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
         call mpas_pool_get_array(meshPool, 'minLevelEdgeBot', minLevelEdgeBot)
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdgeTop)

         !*** Compute barotropic velocity at first timestep
         !*** This is only done upon start-up.
         if (config_filter_btr_mode) then
            do iCell = 1, nCells
               layerThickness(minLevelCell(iCell),iCell) = refBottomDepth(minLevelCell(iCell))
            enddo
         endif

         do iEdge = 1, nEdges
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            kmax  = maxLevelEdgeTop(iEdge)

            ! normalBarotropicVelocity = sum(h*u)/sum(h) on each edge
            ! ocn_diagnostic_solve has not yet been called, so
            ! compute hEdge just for this edge.

            ! thicknessSum is initialized outside the loop because on
            ! land boundaries maxLevelEdgeTop=0, but we want to
            ! initialize thicknessSum with a nonzero value to avoid
            ! a NaN.
            layerThicknessEdge1 = 0.5_RKIND* &
                                  (layerThickness(minLevelCell(cell1),cell1) + &
                                   layerThickness(minLevelCell(cell2),cell2) )
            normalThicknessFluxSum = layerThicknessEdge1* &
                                     normalVelocity(minLevelEdgeBot(iEdge),iEdge)
            layerThicknessSum = layerThicknessEdge1

            do k=minLevelEdgeBot(iEdge)+1, kmax
               layerThicknessEdge1 = 0.5_RKIND* &
                                    (layerThickness(k,cell1) + &
                                     layerThickness(k,cell2))

               normalThicknessFluxSum = normalThicknessFluxSum + &
                                        layerThicknessEdge1* &
                                        normalVelocity(k,iEdge)
               layerThicknessSum = layerThicknessSum + &
                                   layerThicknessEdge1

            enddo
            normalBarotropicVelocity(iEdge) = &
                  normalThicknessFluxSum/layerThicknessSum

            ! normalBaroclinicVelocity = normalVelocity -
            !     normalBarotropicVelocity
            do k = minLevelEdgeBot(iEdge), kmax
               normalBaroclinicVelocity(k,iEdge) = &
                         normalVelocity(k,iEdge) - &
                 normalBarotropicVelocity(iEdge)
            enddo

            ! normalBaroclinicVelocity=0,
            ! normalVelocity=0 on land cells
            do k = kmax+1, nVertLevels
               normalBaroclinicVelocity(k,iEdge) = 0.0_RKIND
               normalVelocity(k,iEdge) = 0.0_RKIND
            enddo
         enddo ! edge loop

         if (config_filter_btr_mode) then
            ! filter normalBarotropicVelocity out of initial condition

            normalVelocity(:,:) = normalBaroclinicVelocity(:,:)
            normalBarotropicVelocity(:) = 0.0_RKIND

         endif

         ! Edges on the outer rim of the halo have only one neighboring
         ! cell here. Update them, because subcycling starts without a
         ! halo exchange.
         call mpas_dmpar_field_halo_exch(domain, &
                                 'normalBarotropicVelocity', timeLevel=1)

      end if ! not restart

      ! Create reusable halo exchange for subcycling
      call mpas_dmpar_exch_group_create(domain, subcycleGroupName)
      ! The three velocity arrays trade places during subcycling, so all
      ! of them are exchanged together
      call mpas_dmpar_exch_group_add_field(domain, subcycleGroupName, &
                                  'sshSubcycle', timeLevel=1)
      call mpas_dmpar_exch_group_add_field(domain, subcycleGroupName, &
                                  'normalBarotropicVelocitySubcycle', &
                                   timeLevel=1)
      call mpas_dmpar_exch_group_add_field(domain, subcycleGroupName, &
                                  'normalBarotropicVelocitySubcycleOld', &
                                   timeLevel=1)
      call mpas_dmpar_exch_group_add_field(domain, subcycleGroupName, &
                                  'normalBarotropicVelocitySubcycleOlder', &
                                   timeLevel=1)
      if (config_btr_dfb_variable_theta) then
         call mpas_dmpar_exch_group_add_field(domain, subcycleGroupName, &
                                  'sshSubcycleOld', timeLevel=1)
      end if
      call mpas_dmpar_exch_group_build_reusable_buffers(domain, &
                                                     subcycleGroupName)

      !-----------------------------------------------------------------
      if (config_use_self_attraction_loading) then
         ! set pgf_sal_on to 1
         pgf_sal_on = 1.0_RKIND
      else
         pgf_sal_on = 0.0_RKIND
      endif

      self_attraction_and_loading_beta = config_self_attraction_and_loading_beta

      !-----------------------------------------------------------------
      if ( config_do_restart ) then
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block%structs, 'mesh', meshPool)

         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels', nVertLevels)
         call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdges)

         call mpas_pool_get_array(statePool, 'normalVelocity', &
                                              normalVelocity, 1)

         call mpas_pool_get_array(meshPool, 'minLevelEdgeBot', minLevelEdgeBot)
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdgeTop)

         ! normalVelocity=0 on inactive cells
         do iEdge = 1, nEdges
            ! at top
            do k = 1, minLevelEdgeBot(iEdge)-1
               normalVelocity(k,iEdge) = 0.0_RKIND
            enddo

            ! at bottom
            do k = maxLevelEdgeTop(iEdge)+1, nVertLevels
               normalVelocity(k,iEdge) = 0.0_RKIND
            enddo
         enddo ! edge loop

      end if
   end subroutine ocn_time_integration_split_ab2_dfb_init!}}}

!***********************************************************************
!
!  routine btr_solve_wctEdge
!
!> \brief   Compute water column thickness at edges for a subcycle
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes the water column thickness at edges that goes
!>  with the SSH of a barotropic subcycle, for the choice made with
!>  config_thickness_flux_type. For 'centered', bottomDepthEdge is the
!>  bottom depth at the edge, to which the mean SSH is added. For
!>  'upwind' and 'constant', it is the water column thickness of the last
!>  baroclinic state, so only the SSH change since that state is passed on.
!
!-----------------------------------------------------------------------

   subroutine btr_solve_wctEdge(btrVelocity, sshBtr, sshBcl, &
                                bottomDepthEdge, wctEdge)!{{{

      real (kind=RKIND), dimension(:), intent(in) :: &
         btrVelocity,    &!< [in] velocity, for the upwind direction
         sshBtr,         &!< [in] ssh of the barotropic subcycle
         sshBcl,         &!< [in] ssh of the last baroclinic state
         bottomDepthEdge  !< [in] see details

      real (kind=RKIND), dimension(:), intent(inout) :: &
         wctEdge          !< [inout] water column thickness at edges

      integer :: iCell

      real (kind=RKIND), dimension(:), allocatable :: &
         deltaSSH         ! ssh change since the last baroclinic state

      if (thickEdgeFluxChoice == thickEdgeFluxCenter) then
         call ocn_diagnostic_solve_wctEdge(btrVelocity, sshBtr, &
                                           bottomDepthEdge, wctEdge)
      else
         allocate(deltaSSH(nCellsAll+1))
         deltaSSH(nCellsAll+1) = 0.0_RKIND
         !$omp parallel
         !$omp do schedule(runtime)
         do iCell = 1, nCellsAll
            deltaSSH(iCell) = sshBtr(iCell) - sshBcl(iCell)
         end do
         !$omp end do
         !$omp end parallel

         call ocn_diagnostic_solve_wctEdge(btrVelocity, deltaSSH, &
                                           bottomDepthEdge, wctEdge)
         deallocate(deltaSSH)
      end if

   end subroutine btr_solve_wctEdge!}}}

!***********************************************************************

end module ocn_time_integration_split_ab2_dfb

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
