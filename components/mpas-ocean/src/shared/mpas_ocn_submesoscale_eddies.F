! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!

module ocn_submesoscale_eddies

   use mpas_pool_routines
   use mpas_derived_types
   use mpas_constants
   use mpas_threading
   use mpas_timer

   use ocn_constants
   use ocn_config
   use ocn_diagnostics_variables
   use ocn_mesh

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

   public :: ocn_submesoscale_compute_velocity, &
             ocn_submesoscale_init,             &
             ocn_submesoscale_finalize,         &
             ocn_MLE_add_to_transport_vel

   real(kind=RKIND) :: tau, LfMin, Ce, dsMax
   real(kind=RKIND),dimension(:),allocatable :: time_scale

   ! Ice-aware MLE
   logical :: iceAwareActive, landIceMaskExist
   real(kind=RKIND) :: iceMLE_crit   ! critical sea-ice concentration

   ! Ice-aware MLE coefficients (Section 8 in Shrestha and Manucharyan, 2022)
   real(kind=RKIND), parameter :: &
      iceMLE_s        = 2.25_RKIND,  &! slope of the linear relation between the
                                      ! nondimensional streamfunction and EKE dissipation
      iceMLE_k        = 430.0_RKIND, &! coefficient of the nondimensional EKE dissipation
                                      ! for concentrations at or below iceMLE_crit
      iceMLE_u        = 0.33_RKIND,  &! nondimensional EKE dissipation for
                                      ! concentrations above iceMLE_crit
      iceMLE_c        = 20.0_RKIND,  &! sea-ice strength (compactness) parameter
      iceMLE_erfAmp   = 0.8_RKIND,   &! amplitude of the error function transition
      iceMLE_erfWidth = 0.05_RKIND    ! width of the error function transition

  !***********************************************************************

  contains

  !***********************************************************************
  !
  !  routine ocn_submesoscale_compute_velocity
  !
  !> \brief   Computes velocity from submesoscale eddies
  !> \details
  !>  This routine implements the Fox-Kemper et al 2011 submesoscale
  !>  parameterization (https://doi.org/10.1016/j.ocemod.2010.09.002).
  !>  The transport velocity from the submesoscales is given by a
  !>  stream function which is given as
  !>
  !>  Psi = C_e*Delta_S/L_f*H^2 int(bGrad_H)/sqrt(f^2+tau^-2)*mu(z)
  !>
  !>  here C_e is a specified efficiency, Delta_s is taken as
  !>  min(dcEdge,dsMax), H is the mixed layer depth, L_f is the subgrid
  !>  frontal width that is scaled to the coarse grid, f is the
  !>  coriolis parameter, and tau is a time scale specified to prevent
  !>  the singularity near the equator.  the horizontal buoyancy gradient
  !>  is integrated over the mixed layer depth and mu(z) is a non-dimensional
  !>  shape function that is zero below the mixed layer depth
  !>
  !***********************************************************************

  subroutine ocn_submesoscale_compute_velocity(forcingPool)

     !-----------------------------------------------------------------
     !
     ! input variables
     !
     !-----------------------------------------------------------------

     type (mpas_pool_type), pointer, intent(in) :: &
        forcingPool   !< Input: forcing information

     !-----------------------------------------------------------------
     !
     ! local variables
     !
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:), pointer :: iceFraction

     integer, dimension(:), pointer :: landIceMask

     integer :: k, nEdges, nCells, iCell, iEdge, cell1, cell2, indMLDedge
     integer :: landIceMaskEdge

     real(kind=RKIND),dimension(:),allocatable :: &
        streamFunction, &
        zEdge

     real(kind=RKIND) :: mu, zMLD, bvfML, hML, gradBuoyML, ds, Lf, bvfAv, &
        hAv, bldEdge, ustarEdge

     real(kind=RKIND) :: iceFracEdge, iceMLE_eps, iceMLE_eff, erfv, expc

     nEdges = nEdgesHalo(2)

     allocate(streamFunction(nVertLevels+1))
     allocate(zEdge(nVertLevels+1))

     if ( iceAwareActive ) then
        call mpas_pool_get_array(forcingPool, 'iceFraction', iceFraction)
        call mpas_pool_get_array(forcingPool, 'landIceMask',landIceMask)
     end if

     !compute the mixed layer average buoyancy gradient and bvf
     !This is thickness weighted to allow for non uniform grid spacing,
     !and centered on layer interfaces. The mixed layer goes from the
     !ocean top layer to mid-depth of layer(indMLDedge)
     !NOTE, gradDensityEddy and BFV are defined at the top cell interface
     !and not valid for minLevelCell, so properties for the top layer
     !rely on the values at (minLevelCell+1).
     !$omp parallel
     !$omp do schedule(runtime) &
     !$omp private(cell1,cell2,bvfML,zEdge,streamFunction,gradBuoyML,hML,bvfAv, &
     !$omp         zMLD,Lf,ds,mu,k,indMLDedge,hAv,iceFracEdge,expc,erfv, &
     !$omp         iceMLE_eps,iceMLE_eff,landIceMaskEdge)
     do iEdge=1,nEdges
        cell1 = cellsOnEdge(1,iEdge)
        cell2 = cellsOnEdge(2,iEdge)

        zEdge(:) = 0.0_RKIND
        streamFunction(:) = 0.0_RKIND
        bvfML = 0.0_RKIND
        gradBuoyML = 0.0_RKIND
        !the BFV is defined at cell interfaces in the vertical so there is an offset in index
        !this is the top half layer, assuming homogeneity of top layer
        bvfAv = sqrt(0.5_RKIND*(max(BruntVaisalaFreqTop(minLevelCell(cell1)+1,cell1),1.0E-20_RKIND) + &
                       max(BruntVaisalaFreqTop(minLevelCell(cell2)+1,cell2),1.0E-20_RKIND)))
        hML = 0.5_RKIND*layerThickEdgeMean(minLevelEdgeBot(iEdge),iEdge)
        bvfML = bvfML + hML*bvfAv
        if (minLevelEdgeTop(iEdge) .ge. 1) then
           gradBuoyML = hML*gradDensityEddy(minLevelEdgeTop(iEdge)+1,iEdge)
           bvfML = hML*bvfAv
        else
           cycle
        end if

        indMLDedge = min(indMLD(cell1),indMLD(cell2))
        do k = minLevelEdgeBot(iEdge)+1,indMLDedge
           hAv = 0.5_RKIND*(layerThickEdgeMean(k,iEdge) + layerThickEdgeMean(k-1,iEdge))
           bvfAv = sqrt(0.5_RKIND*(max(BruntVaisalaFreqTop(k,cell1),1.0E-20_RKIND) + &
                              max(BruntVaisalaFreqTop(k,cell2),1.0E-20_RKIND)))
           bvfML = bvfML + hAv*bvfAv
           hML = hML + hAv
           gradBuoyML = gradBuoyML + hAv*gradDensityEddy(k,iEdge)
        end do
        bvfML = bvfML / (1.0E-20_RKIND + hML)
        gradBuoyML = gradBuoyML / (1.0E-20_RKIND + hML)
        gradBuoyML = gravity*gradBuoyML/rho_sw !convert from density unit to buoyancy

        !compute depths and shape function

        do k = minLevelEdgeTop(iEdge)+1,maxLevelEdgeTop(iEdge)+1
           zEdge(k) = zEdge(k-1) - layerThickEdgeMean(k-1,iEdge)
         end do

        zMLD = 0.5_RKIND*(dThreshMLD(cell1)+dThreshMLD(cell2))
        ! The mean mixed layer can be deeper than the water column at the edge, which is as deep as
        ! the shallower cell. Limit it so that the stream function goes to zero at the bottom.
        ! Otherwise the bottom layer alone would carry the whole return flow.
        zMLD = min(zMLD, -zEdge(maxLevelEdgeTop(iEdge)+1))
        Lf = max(Lfmin, abs(gradBuoyML)*zMLD / time_scale(iEdge)**2.0, &
                 bvfML*zMLD / time_scale(iEdge))

        ds = min(dcEdge(iEdge),dsMax)

        ! Ice-aware MLE efficiency computation:
        !  - Section 8 in Shrestha and Manucharyan, 2022
        !    (https://journals.ametsoc.org/view/journals/phoc/52/3/JPO-D-21-0024.1.xml)
        if ( iceAwareActive ) then
           iceFracEdge = 0.5_RKIND * (iceFraction(cell1) + iceFraction(cell2))

           if ( iceFracEdge <= iceMLE_crit ) then
              expc = iceFracEdge**2.0_RKIND * exp(-iceMLE_c * (1.0_RKIND - iceFracEdge))
              erfv = iceMLE_erfAmp * erf((iceFracEdge - iceMLE_crit)/iceMLE_erfWidth)
              iceMLE_eps = iceMLE_k * (1.0_RKIND - erfv) * expc
           else
              iceMLE_eps = iceMLE_u
           end if

           iceMLE_eff = 1.0_RKIND - iceMLE_s * iceMLE_eps

           if ( landIceMaskExist ) then
              landIceMaskEdge = max(landIceMask(cell1), landIceMask(cell2))

              ! We add an addtional condition here to prevent grid-scale noise in MLE at
              ! land-ice mask = 1.
              if ( landIceMaskEdge == 1 ) then
                 iceMLE_eff = 0.0_RKIND
              end if
           end if

        else

           iceMLE_eff = 1.0_RKIND

        end if ! iceAwareActive

        do k = minLevelEdgeTop(iEdge)+1,maxLevelEdgeTop(iEdge)
           mu = max(0.0_RKIND,(1.0_RKIND - (2.0_RKIND*zEdge(k) / zMLD + 1.0_RKIND)**2.0)* &
                    (1.0_RKIND + 5.0_RKIND/21.0_RKIND*(2.0_RKIND*zEdge(k)/zMLD + 1.0_RKIND)**2.0))
           streamFunction(k) = Ce*ds/Lf*zMLD**2.0*gradBuoyML/time_scale(iEdge)*mu * iceMLE_eff
        end do

        ! integrate in vertical to get the velocity
        do k = minLevelEdgeTop(iEdge),maxLevelEdgeTop(iEdge)
           normalMLEvelocity(k,iEdge) = -(streamFunction(k) - streamFunction(k+1)) / layerThickEdgeMean(k,iEdge)
        end do

    end do!iEdge loop
    !$omp end do
    !$omp end parallel

    deallocate(streamFunction)
    deallocate(zEdge)

  end subroutine ocn_submesoscale_compute_velocity

  !***********************************************************************
  !
  !  routine ocn_add_MLE_to_transport_vel
  !
  !> \brief   Submesoscale parameterization add to transport Vel
  !> \details
  !>  adds the MLE induced velocity to the transport velocity
  !>
  !***********************************************************************

  subroutine ocn_MLE_add_to_transport_vel(normalTransportVelocity, nEdges)

     real(kind=RKIND), dimension(:,:), intent(inout) :: &
         normalTransportVelocity

     integer, intent(in) :: nEdges

     integer :: iEdge, k

     if (.not. config_submesoscale_enable) return

     !$omp parallel
     !$omp do schedule(runtime) &
     !$omp private(k)
     do iEdge = 1, nEdges
        do k = 1, nVertLevels
           normalTransportVelocity(k,iEdge) = normalTransportVelocity(k,iEdge) + &
               normalMLEvelocity(k,iEdge)
        end do
     end do
     !$omp end do
     !$omp end parallel

  end subroutine ocn_MLE_add_to_transport_vel

  !***********************************************************************
  !
  !  routine ocn_submesoscale_init
  !
  !> \brief   Submesoscale parameterization init
  !> \details
  !>  Initializes parameters related to the submesoscale eddy parameterization
  !>
  !***********************************************************************

  subroutine ocn_submesoscale_init(forcingPool,err)

     type (mpas_pool_type), pointer, intent(in) :: &
        forcingPool   !< Input: forcing information

     real (kind=RKIND), dimension(:), pointer :: iceFraction

     integer, dimension(:), pointer :: landIceMask

     integer, intent(out) :: err !< Output: error flag

     integer :: iEdge

     err = 0
     Ce = config_submesoscale_ce
     Lfmin = config_submesoscale_lfmin
     dsMax = config_submesoscale_ds_max
     tau = config_submesoscale_tau

     allocate(time_scale(nEdgesAll))

     !$omp parallel
     !$omp do schedule(runtime)
     do iEdge=1,nEdgesAll
        time_scale(iEdge) = sqrt(fEdge(iEdge)**2 + tau**(-2.0))
     end do
     !$omp end do
     !$omp end parallel

     ! Ice-aware MLE
     call mpas_pool_get_array(forcingPool, 'iceFraction', iceFraction)

     if ( .not. config_submesoscale_ice_aware ) then
        iceAwareActive = .false.
     else
        if ( associated(iceFraction) ) then
           iceAwareActive = .true.
        else
           iceAwareActive = .false.
        end if
     end if

     ! Land-ice mask check
     call mpas_pool_get_array(forcingPool, 'landIceMask',landIceMask)
     if ( associated(landIceMask) ) then
        landIceMaskExist = .true.
     else
        landIceMaskExist = .false.
     end if

     iceMLE_crit    = config_submesoscale_ice_aware_crit_conc

   end subroutine ocn_submesoscale_init

   subroutine ocn_submesoscale_finalize()

     deallocate(time_scale)

   end subroutine ocn_submesoscale_finalize

end module ocn_submesoscale_eddies
