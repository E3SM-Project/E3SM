! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integration_btr_density
!
!> \brief Density in the barotropic pressure gradient of the DFB stepper
!> \author Hyun Kang (Oak Ridge National Laboratory)
!> \date   December 2026
!> \details
!>  A change of the SSH accelerates the water column by
!>    -gravity*(1 + ratio)*grad(ssh),  ratio = rhoEff/rho_sw - 1,
!>  because the pressure gradient uses the density of the water and not
!>  rho_sw. The ratio is a few tenths of a percent, and largest under
!>  thick ice shelves. If the barotropic system uses gravity alone, the
!>  rest stays in the slow tendencies, which Adams-Bashforth
!>  extrapolates. This amplifies barotropic waves that change sign in
!>  each baroclinic time step, and the dissipative forward-backward
!>  (DFB) stepper has no time filter that would remove them. This module
!>  computes the ratio, so that the whole acceleration can be moved to
!>  the barotropic system.
!>
!>  The layers move with the SSH in proportion to their height above the
!>  bottom, as they do with the default ALE coordinate. In layer k, the
!>  density that acts on grad(ssh) is
!>    rho(1) + sum_{j=2..k} drho(j)*(height of interface j)/(thickness),
!>  where drho(j) is the density change across interface j as used by
!>  the pressure gradient. rhoEff is its mean over the column. Other
!>  coordinates only change the split, not the total acceleration.
!
!-----------------------------------------------------------------------

module ocn_time_integration_btr_density

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_threading
   use mpas_log

   use ocn_constants
   use ocn_config
   use ocn_mesh
   use ocn_diagnostics_variables
   use ocn_vel_pressure_grad

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public member functions and variables
   !
   !--------------------------------------------------------------------

   public :: ocn_btr_density_update, &
             ocn_btr_density_convert_tend

   real (kind=RKIND), dimension(:), allocatable, public :: &
      btrDensityRatio   ! rhoEff/rho_sw - 1 at the edges

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_btr_density_update
!
!> \brief   Compute the density ratio at the start of a time step
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  This routine computes btrDensityRatio from the state at the start of
!>  a baroclinic time step. The ratio is zero for pressure gradients that
!>  do not use the density of the water.
!
!-----------------------------------------------------------------------

   subroutine ocn_btr_density_update(statePool)!{{{

      type (mpas_pool_type), intent(in) :: &
         statePool       !< [in] ocean state

      type (mpas_pool_type), pointer :: tracersPool

      integer, pointer :: indexTemperature, indexSalinity
      integer :: indexT, indexS

      real (kind=RKIND), dimension(:,:), pointer :: layerThickness

      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      integer :: iCell, iEdge, k, kmin, kmax, cell1, cell2

      real (kind=RKIND) :: &
         height,         &! height of an interface above the bottom
         rhoLayer,       &! density that acts on grad(ssh) in a layer
         drho,           &! density change across an interface
         thickness,      &! layer thickness at the edge
         thicknessSum,   &! column thickness at the edge
         rhoSum           ! vertical integral of rhoLayer

      real (kind=RKIND), dimension(:,:), allocatable :: &
         fraction         ! height of the top of a layer above the bottom
                          ! as a fraction of the column thickness

      if (.not. allocated(btrDensityRatio)) then
         allocate(btrDensityRatio(nEdgesAll+1))
         btrDensityRatio(:) = 0.0_RKIND
      end if

      ! AB2 sets this in ocn_btr_density_convert_tend
      if (trim(config_time_integrator) /= 'split_explicit_ab2') &
         btrDensityInTendOld = 1

      if (pGradType /= pGradTypeJacobTS .and. &
          pGradType /= pGradTypeJacobDens .and. &
          pGradType /= pGradTypePZmid) return

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
      call mpas_pool_get_array(statePool, 'layerThickness', &
                                           layerThickness, 1)
      call mpas_pool_get_array(tracersPool, 'activeTracers', &
                                             activeTracers, 1)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', &
                                                 indexTemperature)
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', &
                                                 indexSalinity)
      indexT = indexTemperature
      indexS = indexSalinity

      allocate(fraction(nVertLevels,nCellsAll))

#ifdef MPAS_OPENACC
      !$acc update host(density, thermExpCoeff, salineContractCoeff)
#endif

      !$omp parallel
      !$omp do schedule(runtime) private(k, height)
      do iCell = 1, nCellsAll
         fraction(:,iCell) = 0.0_RKIND
         height = 0.0_RKIND
         do k = maxLevelCell(iCell), minLevelCell(iCell), -1
            height = height + layerThickness(k,iCell)
            fraction(k,iCell) = height
         end do
         do k = minLevelCell(iCell), maxLevelCell(iCell)
            fraction(k,iCell) = fraction(k,iCell)/height
         end do
      end do
      !$omp end do

      !$omp do schedule(runtime) &
      !$omp private(k, kmin, kmax, cell1, cell2, rhoLayer, drho, &
      !$omp         thickness, thicknessSum, rhoSum)
      do iEdge = 1, nEdgesAll
         btrDensityRatio(iEdge) = 0.0_RKIND
         kmin = minLevelEdgeBot(iEdge)
         kmax = maxLevelEdgeTop(iEdge)
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         if (kmax < kmin .or. min(cell1,cell2) < 1 .or. &
                              max(cell1,cell2) > nCellsAll) cycle

         rhoLayer = 0.5_RKIND*(density(kmin,cell1) + density(kmin,cell2))
         thicknessSum = 0.5_RKIND*(layerThickness(kmin,cell1) &
                                 + layerThickness(kmin,cell2))
         rhoSum = rhoLayer*thicknessSum

         do k = kmin+1, kmax
            if (pGradType == pGradTypeJacobTS) then
               drho = 0.5_RKIND*(densityJump(k,cell1) &
                               + densityJump(k,cell2))
            else
               drho = 0.5_RKIND*(density(k,cell1) - density(k-1,cell1) &
                               + density(k,cell2) - density(k-1,cell2))
            end if
            rhoLayer = rhoLayer + drho*0.5_RKIND* &
                       (fraction(k,cell1) + fraction(k,cell2))
            thickness = 0.5_RKIND*(layerThickness(k,cell1) &
                                 + layerThickness(k,cell2))
            thicknessSum = thicknessSum + thickness
            rhoSum = rhoSum + rhoLayer*thickness
         end do

         btrDensityRatio(iEdge) = rhoSum/(thicknessSum*rho_sw) - 1.0_RKIND
      end do
      !$omp end do
      !$omp end parallel

      deallocate(fraction)

   contains

      ! density change from layer k-1 to k at constant pressure, with the
      ! expansion coefficients that the pressure gradient uses
      real (kind=RKIND) function densityJump(k, iCell)

         integer, intent(in) :: k, iCell

         densityJump = 0.5_RKIND* &
              ( ( density(k  ,iCell)*salineContractCoeff(k  ,iCell) &
                + density(k-1,iCell)*salineContractCoeff(k-1,iCell) )* &
                ( activeTracers(indexS,k  ,iCell) &
                - activeTracers(indexS,k-1,iCell) ) &
              - ( density(k  ,iCell)*thermExpCoeff(k  ,iCell) &
                + density(k-1,iCell)*thermExpCoeff(k-1,iCell) )* &
                ( activeTracers(indexT,k  ,iCell) &
                - activeTracers(indexT,k-1,iCell) ) )

      end function densityJump

   end subroutine ocn_btr_density_update!}}}

!***********************************************************************
!
!  routine ocn_btr_density_convert_tend
!
!> \brief   Convert the velocity tendency of an older restart file
!> \author  Hyun Kang
!> \date    December 2026
!> \details
!>  AB2 reads the tendency of the previous time step from the restart
!>  file. If it was saved without btrDensityRatio, it still contains the
!>  part of the pressure gradient that is now in the barotropic system.
!>  The two parts are large under ice shelves, where the SSH follows the
!>  ice draft, and must cancel in the first time step after a restart.
!>  This routine removes the part from the saved tendency once.
!
!-----------------------------------------------------------------------

   subroutine ocn_btr_density_convert_tend(statePool)!{{{

      type (mpas_pool_type), intent(in) :: &
         statePool       !< [in] ocean state

      integer :: iEdge, k, cell1, cell2

      real (kind=RKIND) :: sshGrad

      real (kind=RKIND), dimension(:), pointer :: ssh

      if (btrDensityInTendOld == 0 .and. config_do_restart) then
         call mpas_pool_get_array(statePool, 'ssh', ssh, 1)

         !$omp parallel
         !$omp do schedule(runtime) private(k, cell1, cell2, sshGrad)
         do iEdge = 1, nEdgesOwned
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            sshGrad = gravity*btrDensityRatio(iEdge)* &
                      (ssh(cell2) - ssh(cell1))/dcEdge(iEdge)
            do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
               normalVelocityTendOld(k,iEdge) = &
               normalVelocityTendOld(k,iEdge) + edgeMask(k,iEdge)*sshGrad
            end do
         end do
         !$omp end do
         !$omp end parallel

         call mpas_log_write('The velocity tendency of the restart ' // &
            'file was converted to the barotropic pressure gradient ' // &
            'with the density of the water')
      end if

      btrDensityInTendOld = 1

   end subroutine ocn_btr_density_convert_tend!}}}

!***********************************************************************

end module ocn_time_integration_btr_density

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
