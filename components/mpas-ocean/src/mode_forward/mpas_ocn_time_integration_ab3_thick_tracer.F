! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integration_ab3_thick_tracer
!
!> \brief AB3 for layer thickness and active tracers
!> \author Hyun Kang (Oak Ridge National Laboratory)
!> \date   December 2026
!> \details
!>  This module contains the routines that advance layer thickness and
!>  active tracers with the third-order Adams Bashforth (AB3) method in
!>  the split explicit AB3 time integrators:
!>    h_{n+1}      = h_n      + dt*AB3(Th),  Th: thickness tendency
!>    (h phi)_{n+1} = (h phi)_n + dt*AB3(Tt), Tt: tracer tendency
!>    AB3(T) = 23/12*T_n - 16/12*T_{n-1} + 5/12*T_{n-2}
!>  AB3 needs the tendencies at time n. Three terms need special care:
!>  - The barotropic stepper returns a thickness flux that is already a
!>    mean over the time step. The column flux at time n is chosen such
!>    that its AB3 sum equals this mean, so that the layer thicknesses
!>    add up to the sea surface height of the barotropic system.
!>  - The vertical ALE transport restores the layer thickness to the ALE
!>    thickness within one time step. Extrapolating a restoring term with
!>    this time scale is unstable. The transport is therefore computed
!>    such that the AB3 sum, not the forward Euler step, ends at the ALE
!>    thickness.
!>  - Forcing at the ocean surface is given for each time step. It is kept
!>    out of AB3 and added once, with forward Euler, so that the ocean
!>    takes up what the other components give in each time step. This also
!>    holds for frazil ice formation, which restores the temperature to
!>    the freezing point within one time step.
!>  Thickness and tracer tendencies use the same thickness fluxes in each
!>  time step, so a constant active tracer stays constant.
!>  The other tracer groups use forward Euler. Their thickness fluxes are
!>  the AB3 sums of the fluxes that advance the layer thickness, so a
!>  constant tracer stays constant in these groups as well.
!
!-----------------------------------------------------------------------

module ocn_time_integration_ab3_thick_tracer

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_dmpar
   use mpas_timer
   use mpas_threading
   use mpas_log

   use ocn_config
   use ocn_mesh
   use ocn_tendency
   use ocn_diagnostics_variables
   use ocn_diagnostics
   use ocn_gm
   use ocn_submesoscale_eddies
   use ocn_thick_surface_flux
   use ocn_tracer_surface_flux_to_tend
   use ocn_tracer_short_wave_absorption
   use ocn_tracer_nonlocalflux
   use ocn_frazil_forcing
   use ocn_tidal_forcing

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   real (kind=RKIND), parameter, public :: &! AB3 weights of tendencies at
      ab3Weight1 = 23.0_RKIND/12.0_RKIND, &! time n
      ab3Weight2 =  4.0_RKIND/ 3.0_RKIND, &! time n-1 (subtracted)
      ab3Weight3 =  5.0_RKIND/12.0_RKIND   ! time n-2

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_ab3_thick_tracer_init, &
             ocn_ab3_start_tend, &
             ocn_ab3_transport_velocity, &
             ocn_ab3_other_tracer_tend, &
             ocn_ab3_save_flux, &
             ocn_ab3_forcing_tend, &
             ocn_ab3_previous_tend, &
             ocn_ab3_advance_thickness, &
             ocn_ab3_advance_active_tracers, &
             ocn_ab3_save_tend

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: &
      useOtherTracers   ! true if tracer groups other than the active
                        ! tracers are used

!***********************************************************************

   contains

!***********************************************************************
!
!  routine ocn_ab3_thick_tracer_init
!
!> \brief   Check the saved tendencies and the tracer groups for AB3
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine finds out if the tendencies of previous time steps can be
!>  used after a restart, and if there are tracer groups other than the
!>  active tracers, which do not use AB3.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_thick_tracer_init(domain)!{{{

      type (domain_type), intent(inout) :: &
         domain      !< [inout] data structure containing most variables

      type (mpas_pool_type), pointer :: statePool, tracersPool
      type (mpas_pool_iterator_type) :: groupItr
      logical, pointer :: config_use_tracerGroup
      integer :: enabledTend

      !*** A cold start has no tendencies of previous time steps. For a
      !*** restart, their number is read from the restart file. It stays
      !*** zero if the file does not have all tendencies AB3 needs.
      if (.not. config_do_restart) numAB3TendOld = 0

      !*** The saved tendencies are only valid if the same tendencies are
      !*** enabled as in the run that saved them, and if the pressure
      !*** gradient was split in the same way: the DFB stepper moves all of
      !*** the acceleration by the SSH to the barotropic system.
      enabledTend = 0
      if (.not. config_disable_vel_all_tend) enabledTend = enabledTend + 1
      if (.not. config_disable_vel_coriolis) enabledTend = enabledTend + 2
      if (.not. config_disable_thick_all_tend) enabledTend = enabledTend + 4
      if (useActiveTracersTend()) enabledTend = enabledTend + 8
      if (trim(config_btr_stepper) == 'dissipative-forward-backward') &
         enabledTend = enabledTend + 16
      if (numAB3TendOld > 0 .and. enabledAB3TendOld /= enabledTend) then
         call mpas_log_write( 'Split explicit AB3: the restart file ' // &
            'was written with other tendencies enabled or with ' // &
            'another split of the pressure gradient. The saved ' // &
            'tendencies are not used.', MPAS_LOG_WARN)
         numAB3TendOld = 0
      end if
      enabledAB3TendOld = enabledTend

      call mpas_log_write( 'Split explicit AB3: tendencies of $i ' // &
         'previous time steps are available', intArgs=(/ numAB3TendOld /) )

      !*** Find out if there are other tracer groups
      call mpas_pool_get_subpool(domain%blocklist%structs, 'state', &
                                                            statePool)
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      useOtherTracers = .false.
      call mpas_pool_begin_iteration(tracersPool)
      do while (mpas_pool_get_next_member(tracersPool, groupItr))
         if (groupItr%memberType == MPAS_POOL_FIELD .and. &
             trim(groupItr%memberName) /= 'activeTracers') then
            call mpas_pool_get_config(domain%configs, &
                                      'config_use_'//trim(groupItr%memberName), &
                                      config_use_tracerGroup)
            useOtherTracers = useOtherTracers .or. config_use_tracerGroup
         end if
      end do

   end subroutine ocn_ab3_thick_tracer_init!}}}

!***********************************************************************
!
!  function useActiveTracersTend
!
!> \brief   True if the active tracers have tendencies
!> \author  Hyun Kang
!> \date    December 2026
!
!-----------------------------------------------------------------------

   logical function useActiveTracersTend()!{{{

      useActiveTracersTend = config_use_activeTracers .and. &
                             .not. config_disable_tr_all_tend

   end function useActiveTracersTend!}}}

!***********************************************************************
!
!  routine ocn_ab3_start_tend
!
!> \brief   Save the tendencies of a time step that does not use AB3
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  The first two time steps after a cold start use the two-iteration
!>  path, whose fluxes are at time n+1/2. This routine computes and saves
!>  the thickness and active tracer tendencies at time n, which the later
!>  AB3 steps need. It is called in the first iteration, where time level
!>  2 still holds the state at time n. The transport velocity and the
!>  tendencies are computed again by the calling routine afterwards.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_start_tend(domain, dt, upwindThickness)!{{{

      type (domain_type), intent(inout) :: &
         domain      !< [inout] data structure containing most variables

      real (kind=RKIND), intent(in) :: &
         dt          !< [in] time step

      logical, intent(in) :: &
         upwindThickness !< [in] use upwind thickness at the edges

      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: &
         statePool, meshPool, tendPool, forcingPool, swForcingPool

      real (kind=RKIND), dimension(:), pointer :: &
         normalBarotropicVelocityCur

      real (kind=RKIND), dimension(:,:), pointer :: &
         layerThicknessCur, normalBaroclinicVelocityCur

      call mpas_timer_start('se AB3 start tend')

      block => domain%blocklist
      call mpas_pool_get_subpool(block%structs, 'state', statePool)
      call mpas_pool_get_subpool(block%structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block%structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block%structs, 'forcing', forcingPool)
      call mpas_pool_get_subpool(block%structs, 'shortwave', swForcingPool)

      call mpas_pool_get_array(statePool, 'layerThickness', &
                                           layerThicknessCur, 1)
      call mpas_pool_get_array(statePool, 'normalBarotropicVelocity', &
                                           normalBarotropicVelocityCur, 1)
      call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity', &
                                           normalBaroclinicVelocityCur, 1)

      call ocn_ab3_transport_velocity(.false., upwindThickness, &
              layerThicknessCur, normalBarotropicVelocityCur, &
              normalBaroclinicVelocityCur)
      call ocn_ab3_save_flux()
      call euler_ale_transport(domain, dt)

      call ocn_tend_thick(tendPool, forcingPool)
      call mpas_dmpar_field_halo_exch(domain, 'tendLayerThickness')

      call ocn_tend_tracer(tendPool, statePool, forcingPool, meshPool, &
                           swForcingPool, dt, .true., 2)
      if (config_use_activeTracers) then
         call mpas_dmpar_field_halo_exch(domain, 'activeTracersTend')
      end if

      call ocn_ab3_forcing_tend(domain)
      call ocn_ab3_save_tend(tendPool)

      call mpas_timer_stop('se AB3 start tend')

   end subroutine ocn_ab3_start_tend!}}}

!***********************************************************************
!
!  routine ocn_ab3_other_tracer_tend
!
!> \brief   Tendencies of the tracer groups that do not use AB3
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes the tendencies of the tracer groups other than
!>  the active tracers in an AB3 step. They use forward Euler with the
!>  AB3 sum of the thickness fluxes in each layer, and with the vertical
!>  ALE transport that belongs to it. On input, normalTransportVelocity
!>  must contain the transport velocity at time n, and the saved fluxes
!>  must be those of the two previous time steps. The tendencies of the
!>  active tracers are computed again by the calling routine afterwards.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_other_tracer_tend(domain, dt)!{{{

      type (domain_type), intent(inout) :: &
         domain      !< [inout] data structure containing most variables

      real (kind=RKIND), intent(in) :: &
         dt          !< [in] time step

      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: &
         statePool, meshPool, tendPool, forcingPool, swForcingPool

      integer :: iEdge, k, nEdges

      real (kind=RKIND), dimension(:,:), allocatable :: &
         transportVelocityCur   ! transport velocity at time n

      if (.not. useOtherTracers) return

      block => domain%blocklist
      call mpas_pool_get_subpool(block%structs, 'state', statePool)
      call mpas_pool_get_subpool(block%structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block%structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block%structs, 'forcing', forcingPool)
      call mpas_pool_get_subpool(block%structs, 'shortwave', swForcingPool)

      nEdges = nEdgesHalo(config_num_halos-1)
      allocate(transportVelocityCur(nVertLevels,nEdges))

      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdges
         transportVelocityCur(:,iEdge) = normalTransportVelocity(:,iEdge)
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            normalTransportVelocity(k,iEdge) = &
                    ab3Weight1*normalTransportVelocity(k,iEdge) &
                  - ( ab3Weight2*normalThicknessFluxOld (k,iEdge) &
                    - ab3Weight3*normalThicknessFluxOld2(k,iEdge) ) &
                  / layerThickEdgeFlux(k,iEdge)
         end do
      end do
      !$omp end do
      !$omp end parallel

      call euler_ale_transport(domain, dt)
      call ocn_tend_tracer(tendPool, statePool, forcingPool, meshPool, &
                           swForcingPool, dt, .false., 2)

      !$omp parallel
      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         normalTransportVelocity(:,iEdge) = transportVelocityCur(:,iEdge)
      end do
      !$omp end do
      !$omp end parallel

      deallocate(transportVelocityCur)

   end subroutine ocn_ab3_other_tracer_tend!}}}

!***********************************************************************
!
!  routine euler_ale_transport
!
!> \brief   Vertical ALE transport of a forward Euler step
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes vertAleTransportTop for a forward Euler step
!>  from time n, using normalTransportVelocity.
!
!-----------------------------------------------------------------------

   subroutine euler_ale_transport(domain, dt)!{{{

      type (domain_type), intent(inout) :: &
         domain      !< [inout] data structure containing most variables

      real (kind=RKIND), intent(in) :: &
         dt          !< [in] time step

      type (mpas_pool_type), pointer :: statePool, verticalMeshPool

      integer :: err

      real (kind=RKIND), dimension(:), pointer :: sshCur

      real (kind=RKIND), dimension(:,:), pointer :: &
         layerThicknessCur, highFreqThicknessNew

      call mpas_pool_get_subpool(domain%blocklist%structs, 'state', &
                                                            statePool)
      call mpas_pool_get_subpool(domain%blocklist%structs, &
                                 'verticalMesh', verticalMeshPool)
      call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
      call mpas_pool_get_array(statePool, 'layerThickness', &
                                           layerThicknessCur, 1)
      call mpas_pool_get_array(statePool, 'highFreqThickness', &
                                           highFreqThicknessNew, 2)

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
      !$acc update host(vertAleTransportTop)
#endif

   end subroutine euler_ale_transport!}}}

!***********************************************************************
!
!  routine ocn_ab3_transport_velocity
!
!> \brief   Compute the transport velocity at time n
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes the transport velocity for the thickness and
!>  tracer tendencies at time n from the velocities at time n.
!>  In an AB3 step, normalTransportVelocity must contain the transport
!>  velocity of the split explicit scheme on input. Its column flux F is
!>  the mean over the time step from the barotropic stepper. The column
!>  flux at time n, F_n, follows from
!>    23/12*F_n - 16/12*F_{n-1} + 5/12*F_{n-2} = F.
!>  In the time steps before AB3, the velocity at time n is not
!>  corrected.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_transport_velocity(useAB3, upwindThickness, &
                 layerThicknessCur, normalBarotropicVelocityCur, &
                 normalBaroclinicVelocityCur)!{{{

      logical, intent(in) :: &
         useAB3,          &!< [in] true if this time step uses AB3
         upwindThickness   !< [in] use upwind thickness at the edges

      real (kind=RKIND), dimension(:), intent(in) :: &
         normalBarotropicVelocityCur    !< [in] barotropic vel at time n

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessCur,            &!< [in] layer thickness at time n
         normalBaroclinicVelocityCur    !< [in] baroclinic vel at time n

      integer :: iEdge, k, kmin, kmax, cell1, cell2, nEdges

      real (kind=RKIND) :: &
         columnFlux,             &! column thickness flux
         normalThicknessFluxSum, &! same, before the correction
         thicknessSum,           &! water column thickness at edge
         normalVelocityCorrection ! velocity correction

      real (kind=RKIND), dimension(:,:), allocatable :: uTemp

      nEdges = nEdgesHalo(config_num_halos-1)
      allocate(uTemp(nVertLevels,nEdges))

      !$omp parallel
      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         uTemp(:,iEdge) = normalBarotropicVelocityCur(iEdge) &
                        + normalBaroclinicVelocityCur(:,iEdge)
      end do
      !$omp end do
      !$omp end parallel

      call ocn_GM_add_to_transport_vel(uTemp, nEdges, nVertLevels)
      call ocn_MLE_add_to_transport_vel(uTemp, nEdges)

      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp private(k, kmin, kmax, cell1, cell2, columnFlux, &
      !$omp         normalThicknessFluxSum, thicknessSum, &
      !$omp         normalVelocityCorrection)
      do iEdge = 1, nEdges
         kmin = minLevelEdgeBot(iEdge)
         kmax = maxLevelEdgeTop(iEdge)

         ! no flux through edges without active layers
         if (kmax < kmin) then
            normalTransportVelocity(:,iEdge) = 0.0_RKIND
            cycle
         end if

         ! column flux of the split explicit scheme
         columnFlux = 0.0_RKIND
         do k = kmin, kmax
            columnFlux = columnFlux + layerThickEdgeFlux(k,iEdge)* &
                                      normalTransportVelocity(k,iEdge)
         end do

         if (upwindThickness) then
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            do k = kmin, kmax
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
            if (config_use_spatially_variable_upwind) then
               do k = kmin, kmax
                  layerThickEdgeFlux(k,iEdge) = &
                          upwindFactor(iEdge)*layerThickEdgeFlux(k,iEdge) &
                        + (1.0_RKIND - upwindFactor(iEdge))*0.5_RKIND* &
                          (layerThicknessCur(k,cell1) + &
                           layerThicknessCur(k,cell2))
               end do
            end if
         end if

         normalThicknessFluxSum = 0.0_RKIND
         thicknessSum = 0.0_RKIND
         do k = kmin, kmax
            normalThicknessFluxSum = normalThicknessFluxSum + &
                    layerThickEdgeFlux(k,iEdge)*uTemp(k,iEdge)
            thicknessSum = thicknessSum + layerThickEdgeFlux(k,iEdge)
         end do

         if (useAB3) then
            do k = kmin, kmax
               columnFlux = columnFlux &
                          + ab3Weight2*normalThicknessFluxOld (k,iEdge) &
                          - ab3Weight3*normalThicknessFluxOld2(k,iEdge)
            end do
            columnFlux = columnFlux/ab3Weight1
         else
            columnFlux = normalThicknessFluxSum
         end if

         normalVelocityCorrection = &
                    (columnFlux - normalThicknessFluxSum)/thicknessSum
         do k = 1, nVertLevels
            normalTransportVelocity(k,iEdge) = edgeMask(k,iEdge)* &
                    (uTemp(k,iEdge) + normalVelocityCorrection)
         end do
      end do
      !$omp end do
      !$omp end parallel

      deallocate(uTemp)

   end subroutine ocn_ab3_transport_velocity!}}}

!***********************************************************************
!
!  routine ocn_ab3_save_flux
!
!> \brief   Save the thickness fluxes at time n
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine saves the thickness fluxes of the transport velocity at
!>  time n for the next two time steps.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_save_flux()!{{{

      integer :: iEdge, k

      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdgesHalo(config_num_halos-1)
      do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
         normalThicknessFluxOld2(k,iEdge) = normalThicknessFluxOld(k,iEdge)
         normalThicknessFluxOld (k,iEdge) = layerThickEdgeFlux(k,iEdge)* &
                                       normalTransportVelocity(k,iEdge)
      end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_ab3_save_flux!}}}

!***********************************************************************
!
!  routine ocn_ab3_forcing_tend
!
!> \brief   Thickness and active tracer tendencies that do not use AB3
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes the part of the thickness and active tracer
!>  tendencies that is added with forward Euler: surface fluxes including
!>  runoff, land ice fluxes and surface restoring, short wave absorption,
!>  the KPP non-local transport of the surface fluxes, frazil ice
!>  formation and the tidal thickness source. It uses the surface fluxes
!>  that ocn_tend_thick and ocn_tend_tracer have computed before.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_forcing_tend(domain)!{{{

      type (domain_type), intent(inout) :: &
         domain      !< [inout] data structure containing most variables

      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: &
         statePool, tracersPool, meshPool, forcingPool, swForcingPool, &
         tracersSurfaceFluxPool, ecosysFrazilForcingPool

      integer :: iCell, err
      integer, pointer :: indexTemperature

      real (kind=RKIND), dimension(:), pointer :: &
         surfaceThicknessFlux, surfaceThicknessFluxRunoff, &
         surfaceThicknessFluxSubglacialRunoff, &
         penetrativeTemperatureFlux

      real (kind=RKIND), dimension(:,:), pointer :: &
         layerThickness, fractionAbsorbed, fractionAbsorbedRunoff, &
         fractionAbsorbedSubglacialRunoff, &
         surfaceFlux, surfaceFluxRunoff, surfaceFluxSubglacialRunoff, &
         nonLocalSurfaceTracerFlux

      block => domain%blocklist
      call mpas_pool_get_subpool(block%structs, 'state', statePool)
      call mpas_pool_get_subpool(block%structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block%structs, 'forcing', forcingPool)
      call mpas_pool_get_subpool(block%structs, 'shortwave', swForcingPool)

      call mpas_pool_get_array(forcingPool, 'fractionAbsorbed', &
                                             fractionAbsorbed)
      call mpas_pool_get_array(forcingPool, 'fractionAbsorbedRunoff', &
                                             fractionAbsorbedRunoff)
      call mpas_pool_get_array(forcingPool, &
              'fractionAbsorbedSubglacialRunoff', &
               fractionAbsorbedSubglacialRunoff)

      !$omp parallel
      !$omp do schedule(runtime)
      do iCell = 1, nCellsAll
         layerThicknessForcingTend(:,iCell) = 0.0_RKIND
         activeTracersForcingTend(:,:,iCell) = 0.0_RKIND
      end do
      !$omp end do
      !$omp end parallel

      if (.not. config_disable_thick_all_tend) then
         call mpas_pool_get_array(forcingPool, 'surfaceThicknessFlux', &
                                                surfaceThicknessFlux)
         call mpas_pool_get_array(forcingPool, &
                 'surfaceThicknessFluxRunoff', surfaceThicknessFluxRunoff)

#ifdef MPAS_OPENACC
         !$acc enter data copyin(layerThicknessForcingTend, &
         !$acc    surfaceThicknessFlux, surfaceThicknessFluxRunoff)
#endif
         call ocn_thick_surface_flux_tend(fractionAbsorbed, &
                 fractionAbsorbedRunoff, surfaceThicknessFlux, &
                 surfaceThicknessFluxRunoff, layerThicknessForcingTend, err)

         if (trim(config_subglacial_runoff_mode) == 'data') then
            call mpas_pool_get_array(forcingPool, &
                    'surfaceThicknessFluxSubglacialRunoff', &
                     surfaceThicknessFluxSubglacialRunoff)
#ifdef MPAS_OPENACC
            !$acc enter data copyin(surfaceThicknessFluxSubglacialRunoff)
#endif
            call ocn_thick_surface_flux_tend_subglacial_runoff( &
                    fractionAbsorbedSubglacialRunoff, &
                    surfaceThicknessFluxSubglacialRunoff, &
                    layerThicknessForcingTend, err)
#ifdef MPAS_OPENACC
            !$acc exit data delete(surfaceThicknessFluxSubglacialRunoff)
#endif
         end if

         call ocn_frazil_forcing_layer_thickness(forcingPool, &
                                            layerThicknessForcingTend, err)
         call ocn_tidal_forcing_layer_thickness(forcingPool, &
                                            layerThicknessForcingTend, err)
#ifdef MPAS_OPENACC
         !$acc exit data copyout(layerThicknessForcingTend) &
         !$acc    delete(surfaceThicknessFlux, surfaceThicknessFluxRunoff)
#endif
         call mpas_dmpar_field_halo_exch(domain, &
                                         'layerThicknessForcingTend')
      end if

      if (useActiveTracersTend()) then
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_dimension(tracersPool, 'index_temperature', &
                                                    indexTemperature)
         call mpas_pool_get_array(statePool, 'layerThickness', &
                                              layerThickness, 2)
         call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux', &
                                                  tracersSurfaceFluxPool)
         call mpas_pool_get_subpool(forcingPool, 'ecosysFrazilForcing', &
                                                  ecosysFrazilForcingPool)
         call mpas_pool_get_array(tracersSurfaceFluxPool, &
                 'activeTracersSurfaceFlux', surfaceFlux)
         call mpas_pool_get_array(tracersSurfaceFluxPool, &
                 'activeTracersSurfaceFluxRunoff', surfaceFluxRunoff)
         call mpas_pool_get_array(tracersSurfaceFluxPool, &
                 'nonLocalSurfaceTracerFlux', nonLocalSurfaceTracerFlux)
         call mpas_pool_get_array(forcingPool, &
                 'penetrativeTemperatureFlux', penetrativeTemperatureFlux)

         call ocn_tracer_surface_flux_tend(meshPool, fractionAbsorbed, &
                 fractionAbsorbedRunoff, layerThickness, surfaceFlux, &
                 surfaceFluxRunoff, activeTracersForcingTend, err)

         if (trim(config_subglacial_runoff_mode) == 'data') then
            call mpas_pool_get_array(tracersSurfaceFluxPool, &
                    'activeTracersSurfaceFluxSubglacialRunoff', &
                     surfaceFluxSubglacialRunoff)
            call ocn_tracer_surface_flux_tend_subglacial_runoff(meshPool, &
                    fractionAbsorbedSubglacialRunoff, layerThickness, &
                    surfaceFluxSubglacialRunoff, &
                    activeTracersForcingTend, err)
         end if

         call ocn_tracer_short_wave_absorption_tend(meshPool, &
                 swForcingPool, forcingPool, indexTemperature, &
                 layerThickness, penetrativeTemperatureFlux, &
                 penetrativeTemperatureFluxOBL, activeTracersForcingTend, &
                 bottomLayerShortwaveTemperatureFlux, err)

         if (config_use_cvmix_kpp .and. &
             .not. config_cvmix_kpp_nonlocal_with_implicit_mix) then
            call ocn_tracer_nonlocalflux_tend(meshPool, vertNonLocalFlux, &
                    nonLocalSurfaceTracerFlux, activeTracersForcingTend, err)
         end if

         call ocn_frazil_forcing_tracers(meshPool, tracersPool, &
                 'activeTracers', forcingPool, activeTracersForcingTend, &
                 ecosysFrazilForcingPool, err)

         call mpas_dmpar_field_halo_exch(domain, 'activeTracersForcingTend')
      end if

   end subroutine ocn_ab3_forcing_tend!}}}

!***********************************************************************
!
!  routine ocn_ab3_previous_tend
!
!> \brief   Add the AB3 terms of the two previous time steps
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine adds the tendencies of the two previous time steps to
!>  the layer thickness and sea surface height at time n. An AB3 step is
!>  a forward Euler step of length 23/12*dt from the resulting state. It
!>  is used to find the vertical ALE transport.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_previous_tend(dt, layerThicknessCur, sshCur, &
                                    layerThicknessAB3, sshAB3)!{{{

      real (kind=RKIND), intent(in) :: &
         dt                    !< [in] time step

      real (kind=RKIND), dimension(:), intent(in) :: &
         sshCur                !< [in] sea surface height at time n

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessCur     !< [in] layer thickness at time n

      real (kind=RKIND), dimension(:), intent(out) :: &
         sshAB3                !< [out] ssh with previous tendencies

      real (kind=RKIND), dimension(:,:), intent(out) :: &
         layerThicknessAB3     !< [out] thickness with previous tendencies

      integer :: iCell, k
      real (kind=RKIND) :: thicknessChange

      !$omp parallel
      !$omp do schedule(runtime) private(k, thicknessChange)
      do iCell = 1, nCellsAll
         layerThicknessAB3(:,iCell) = layerThicknessCur(:,iCell)
         sshAB3(iCell) = sshCur(iCell)
         do k = minLevelCell(iCell), maxLevelCell(iCell)
            thicknessChange = dt* &
                    ( ab3Weight3*layerThicknessTendOld2(k,iCell) &
                    - ab3Weight2*layerThicknessTendOld (k,iCell) )
            layerThicknessAB3(k,iCell) = layerThicknessAB3(k,iCell) &
                                       + thicknessChange
            sshAB3(iCell) = sshAB3(iCell) + thicknessChange
         end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_ab3_previous_tend!}}}

!***********************************************************************
!
!  routine ocn_ab3_advance_thickness
!
!> \brief   Advance the layer thickness with AB3
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine advances the layer thickness from time n to n+1 with
!>  AB3, except for the forcing tendency, which uses forward Euler.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_advance_thickness(dt, layerThicknessCur, &
                 layerThicknessTend, layerThicknessNew)!{{{

      real (kind=RKIND), intent(in) :: &
         dt                    !< [in] time step

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessCur,   &!< [in] layer thickness at time n
         layerThicknessTend    !< [in] thickness tendency at time n

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         layerThicknessNew     !< [inout] layer thickness at time n+1

      integer :: iCell, k

      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCellsAll
      do k = minLevelCell(iCell), maxLevelCell(iCell)
         layerThicknessNew(k,iCell) = layerThicknessCur(k,iCell) + dt* &
                 ( ab3Weight1*layerThicknessTend    (k,iCell) &
                 - ab3Weight2*layerThicknessTendOld (k,iCell) &
                 + ab3Weight3*layerThicknessTendOld2(k,iCell) &
                 + (1.0_RKIND - ab3Weight1)* &
                              layerThicknessForcingTend(k,iCell) )
      end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_ab3_advance_thickness!}}}

!***********************************************************************
!
!  routine ocn_ab3_advance_active_tracers
!
!> \brief   Advance the active tracers with AB3
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine advances the thickness-weighted active tracers from time
!>  n to n+1 with AB3, except for the forcing tendencies, which use
!>  forward Euler, and divides them by the layer thickness at time n+1.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_advance_active_tracers(dt, &
                 layerThicknessCur, layerThicknessNew, &
                 activeTracersCur, activeTracersTend, &
                 activeTracersNew)!{{{

      real (kind=RKIND), intent(in) :: &
         dt                    !< [in] time step

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessCur,   &!< [in] layer thickness at time n
         layerThicknessNew     !< [in] layer thickness at time n+1

      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
         activeTracersCur,    &!< [in] active tracers at time n
         activeTracersTend     !< [in] active tracer tendencies at time n

      real (kind=RKIND), dimension(:,:,:), intent(inout) :: &
         activeTracersNew      !< [inout] active tracers at time n+1

      integer :: iCell, k

      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCellsAll
      do k = minLevelCell(iCell), maxLevelCell(iCell)
         activeTracersNew(:,k,iCell) = &
                 ( activeTracersCur(:,k,iCell)*layerThicknessCur(k,iCell) &
                 + dt*( ab3Weight1*activeTracersTend    (:,k,iCell) &
                      - ab3Weight2*activeTracersTendOld (:,k,iCell) &
                      + ab3Weight3*activeTracersTendOld2(:,k,iCell) &
                      + (1.0_RKIND - ab3Weight1)* &
                                   activeTracersForcingTend(:,k,iCell) ) ) &
                 / layerThicknessNew(k,iCell)
      end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_ab3_advance_active_tracers!}}}

!***********************************************************************
!
!  routine ocn_ab3_save_tend
!
!> \brief   Save the thickness and active tracer tendencies
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine saves the thickness and active tracer tendencies at time
!>  n, without the forcing tendencies, for the next two time steps.
!
!-----------------------------------------------------------------------

   subroutine ocn_ab3_save_tend(tendPool)!{{{

      type (mpas_pool_type), intent(in) :: &
         tendPool              !< [in] tendencies

      type (mpas_pool_type), pointer :: tracersTendPool

      integer :: iCell, k

      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessTend

      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracersTend

      call mpas_pool_get_array(tendPool, 'layerThickness', &
                                          layerThicknessTend)
      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCellsAll
      do k = minLevelCell(iCell), maxLevelCell(iCell)
         layerThicknessTendOld2(k,iCell) = layerThicknessTendOld(k,iCell)
         layerThicknessTendOld (k,iCell) = layerThicknessTend(k,iCell) &
                                         - layerThicknessForcingTend(k,iCell)
      end do
      end do
      !$omp end do
      !$omp end parallel

      if (useActiveTracersTend()) then
         call mpas_pool_get_subpool(tendPool, 'tracersTend', &
                                               tracersTendPool)
         call mpas_pool_get_array(tracersTendPool, 'activeTracersTend', &
                                                    activeTracersTend)
         !$omp parallel
         !$omp do schedule(runtime) private(k)
         do iCell = 1, nCellsAll
         do k = minLevelCell(iCell), maxLevelCell(iCell)
            activeTracersTendOld2(:,k,iCell) = activeTracersTendOld(:,k,iCell)
            activeTracersTendOld (:,k,iCell) = activeTracersTend(:,k,iCell) &
                                             - activeTracersForcingTend(:,k,iCell)
         end do
         end do
         !$omp end do
         !$omp end parallel
      else
         activeTracersTendOld2(:,:,:) = 0.0_RKIND
         activeTracersTendOld (:,:,:) = 0.0_RKIND
      end if

   end subroutine ocn_ab3_save_tend!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

end module ocn_time_integration_ab3_thick_tracer

! vim: foldmethod=marker
