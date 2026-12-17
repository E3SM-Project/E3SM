! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_velocity_external
!
!> \MPAS land-ice velocity driver for external dycores
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id:$
!> \details
!>  This module contains the routines for interfacing with
!>  external velocity solvers.  These currently are LifeV (L1L2, First order),
!>  Albany (First order), and PHG (Stokes).
!>
!
!-----------------------------------------------------------------------

module li_velocity_external

   use, intrinsic :: iso_c_binding

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timer
   use mpas_log

   use li_setup
   use li_constants
   use li_mask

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

   public :: li_velocity_external_init, &
             li_velocity_external_block_init, &
             li_velocity_external_solve, &
             li_velocity_external_finalize, &
             li_velocity_external_write_albany_mesh, &
             li_velocity_external_prune_unanchored

   ! Copy of vertexMask without the FE triangles of unanchored floating ice (config_fem_prune_unanchored_ice), set by
   ! li_velocity_external_prune_unanchored.  When that option is on, the FE grid is built from this mask, and
   ! li_velocity_solve compares it, rather than vertexMask, with the mask the current grid was built from.
   integer, dimension(:), pointer, public :: femVertexMask => null()

   ! Set by li_velocity_external_prune_unanchored: 1 if the pinned land walls (config_fem_land_wall_velocity = 'zero')
   ! it counted as anchors differ, on this processor, from those of the current FE grid (the bed can change them while
   ! the masks do not), so that li_velocity_solve rebuilds the grid with them; 0 otherwise.
   integer, public :: femWallsChanged = 0

   interface
      ! Note: Could add all interface routines to this interface...
      ! For now, just trying it with this new routine.
      subroutine velocity_solver_set_parameters(gravity, config_ice_density, config_ocean_density, config_sea_level, &
         config_default_flowParamA, &
         config_flowLawExponent, config_dynamic_thickness, iceMeltingPointPressureDependence, &
         config_thermal_thickness, &
         li_mask_ValueDynamicIce, li_mask_ValueIce, config_use_glp, fem_extension_method_code, &
         config_fem_flat_cliff_slope_limit, land_wall_velocity_code, config_fem_land_wall_slope, &
         flat_cliff_mixed_ramp, config_fem_flat_cliff_freeboard_ramp_start, config_fem_flat_cliff_freeboard_ramp_end, &
         config_fem_land_downhill_slope_max, &
         melting_temperature, seconds_per_year, gas_constant) &
         bind(C, name="velocity_solver_set_parameters")

         use iso_c_binding, only: C_INT, C_DOUBLE

         ! config_use_glp is passed as 0 or 1, not as LOGICAL(C_BOOL): some
         ! compilers (e.g. Intel's ifx) give .true. the value -1, which is not
         ! a valid C++ bool.  fem_extension_method_code is an integer code for
         ! femExtensionMethod (0 = 'ismip6-era', 1 = 'ismip7-era', 2 = 'flat-cliff',
         ! 3 = 'ismip6-era-landcap'); the values
         ! must match the FEM_EXT_* constants in Interface_velocity_solver.cpp.
         ! land_wall_velocity_code is 0 = 'free', 1 = 'zero' for config_fem_land_wall_velocity,
         ! matching the LAND_WALL_* constants there.
         ! flat_cliff_mixed_ramp is config_fem_flat_cliff_mixed_ramp passed as 0 or 1.
         INTEGER(C_INT) :: li_mask_ValueDynamicIce, li_mask_ValueIce, &
                           config_use_glp, fem_extension_method_code, land_wall_velocity_code, &
                           flat_cliff_mixed_ramp
         REAL(C_DOUBLE) :: config_ice_density, config_ocean_density, config_sea_level, config_default_flowParamA, &
                           config_flowLawExponent, config_dynamic_thickness, gravity, &
                           iceMeltingPointPressureDependence, &
                           config_thermal_thickness, config_fem_flat_cliff_slope_limit, &
                           config_fem_land_wall_slope, config_fem_flat_cliff_freeboard_ramp_start, &
                           config_fem_flat_cliff_freeboard_ramp_end, &
                           config_fem_land_downhill_slope_max, &
                           melting_temperature, seconds_per_year, gas_constant
      end subroutine velocity_solver_set_parameters

      subroutine velocity_solver_prune_unanchored(vertexMask, cellMask, dirichletVelocityMask, thickness, &
         bedTopography, config_dynamic_thickness, config_sea_level, prunedVertexMask, &
         numPruned, xPruned, yPruned, wallsChanged) &
         bind(C, name="velocity_solver_prune_unanchored")

         use iso_c_binding, only: C_INT, C_DOUBLE

         INTEGER(C_INT), dimension(*), intent(in) :: vertexMask, cellMask, dirichletVelocityMask
         REAL(C_DOUBLE), dimension(*), intent(in) :: thickness, bedTopography
         REAL(C_DOUBLE), intent(in) :: config_dynamic_thickness, config_sea_level
         INTEGER(C_INT), dimension(*), intent(out) :: prunedVertexMask
         INTEGER(C_INT), intent(out) :: numPruned
         REAL(C_DOUBLE), intent(out) :: xPruned, yPruned
         INTEGER(C_INT), intent(out) :: wallsChanged
      end subroutine velocity_solver_prune_unanchored

   end interface

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


!***********************************************************************



contains



!***********************************************************************
!
!  routine li_velocity_external_init
!
!> \brief   Initializes velocity solver
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine initializes the ice velocity solver in
!>  external velocity solvers.
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_init(domain, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer, pointer :: config_num_halos, config_number_of_blocks
      character (len=StrKIND), pointer :: config_velocity_solver
      integer :: err_tmp

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_num_halos', config_num_halos)
      call mpas_pool_get_config(liConfigs, 'config_number_of_blocks', config_number_of_blocks)
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', config_velocity_solver)

      ! Check for configuration options that are incompatible with external velocity solver conventions
      if (config_num_halos < 3) then
         call mpas_log_write("External velocity solvers require that config_num_halos >= 3", MPAS_LOG_ERR)
         err_tmp = 1
      endif
      err = ior(err,err_tmp)

      if (config_number_of_blocks /= 0) then
         call mpas_log_write("External velocity solvers require that config_number_of_blocks=0", MPAS_LOG_ERR)
         err_tmp = 1
      endif
      err = ior(err,err_tmp)

      ! Check if we are on a sphere - not supported by external dycores
      if (domain % on_a_sphere) then
         call mpas_log_write("External velocity solvers cannot be run with a spherical mesh.", MPAS_LOG_ERR)
         err_tmp = 1
      endif
      err = ior(err,err_tmp)

      ! These calls are needed for setting up the external velocity solvers
#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      !call external first order solver to set the grid of the velocity solver
      call mpas_log_write("Initializing external velocity solver.", flushNow=.true.)

      call velocity_solver_init_mpi(domain % dminfo % comm)

      call interface_init_log()!domain % logInfo % outputLog % isActive, trim(domain % logInfo % outputLog % fileName) // CHAR(0))

#else
      err = 1
      call mpas_log_write("To run with an external velocity solver you must compile MPAS with one.", MPAS_LOG_ERR)
#endif


      if (config_velocity_solver == 'Stokes') then
#ifdef USE_EXTERNAL_STOKES
          call interface_phg_init(domain, err)
#else
          call mpas_log_write("External Stokes library needed to run Stokes dycore.", MPAS_LOG_ERR)
          err = 1
          return
#endif
      endif
      err = ior(err,err_tmp)


      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_external_init.", MPAS_LOG_ERR)
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_init



!***********************************************************************
!
!  routine li_velocity_external_block_init
!
!> \brief   Initializes blocks for external velocity solver use
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine initializes each block of the ice velocity solver in the
!>  external velocity solver.
!>   Note: LifeV/Albany/PHG only support one block per processor, but this has (hopefully)
!>   been written to work if that were to change.  (That's why all these external dycore init
!>   calls are in li_velocity_external_block_init instead of li_velocity_external_init.)
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_block_init(block, err)

      use iso_c_binding, only: C_INT
      use li_mask

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (block_type), intent(in) :: &
         block          !< Input: mesh information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer :: meshPool
      integer, pointer :: nCells, nEdges, nVertices, nCellsSolve, nEdgesSolve, nVerticesSolve, nVertInterfaces, maxNEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnVertex, verticesOnCell, verticesOnEdge, edgesOnCell
      integer, dimension(:), pointer :: indexToCellID, indexToEdgeID, indexToVertexID, nEdgesOnCell
      real (kind=RKIND), dimension(:), pointer :: xCell, yCell, zCell, xVertex, yVertex, zVertex, areaTriangle
      real (kind=RKIND), pointer :: radius
      type (field1DInteger), pointer :: indexToCellIDField, indexToEdgeIDField, indexToVertexIDField
      real (kind=RKIND), pointer :: config_ice_density, config_ocean_density,  config_sea_level, config_default_flowParamA, &
                                    config_thermal_thickness, config_flowLawExponent, config_dynamic_thickness, &
                                    config_fem_flat_cliff_slope_limit, config_fem_land_wall_slope, &
                                    config_fem_flat_cliff_freeboard_ramp_start, config_fem_flat_cliff_freeboard_ramp_end, &
                                    config_fem_land_downhill_slope_max
      logical, pointer :: config_use_glp, config_fem_flat_cliff_mixed_ramp
      character (len=StrKIND), pointer :: femExtensionMethod
      integer(C_INT) :: fem_extension_method_code
      character (len=StrKIND), pointer :: config_fem_land_wall_velocity
      integer(C_INT) :: land_wall_velocity_code

      ! halo exchange arrays
      integer, dimension(:), pointer :: sendCellsArray, &
                                        recvCellsArray, &
                                        sendVerticesArray, &
                                        recvVerticesArray, &
                                        sendEdgesArray, &
                                        recvEdgesArray

      err = 0

      !extract data from domain
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_dimension(meshPool, 'nVerticesSolve', nVerticesSolve)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)
      call mpas_pool_get_dimension(meshPool, 'nVertInterfaces', nVertInterfaces)
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxNEdgesOnCell)
      call mpas_pool_get_config(meshPool, 'sphere_radius', radius)

      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVertex)
      call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCell)
      call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdge)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
      call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeID)
      call mpas_pool_get_array(meshPool, 'indexToVertexID', indexToVertexID)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'xCell', xCell)
      call mpas_pool_get_array(meshPool, 'yCell', yCell)
      call mpas_pool_get_array(meshPool, 'zCell', zCell)
      call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
      call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
      call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
      call mpas_pool_get_array(meshPool, 'areaTriangle', areaTriangle)

      call mpas_pool_get_field(meshPool, 'indexToCellID', indexToCellIDField)
      call mpas_pool_get_field(meshPool, 'indexToEdgeID', indexToEdgeIDField)
      call mpas_pool_get_field(meshPool, 'indexToVertexID', indexToVertexIDField)

      ! build send and receive arrays using exchange_list
      call array_from_exchange_list(indexToCellIDField, sendCellsArray, recvCellsArray)
      call array_from_exchange_list(indexToEdgeIDField, sendEdgesArray, recvEdgesArray)
      call array_from_exchange_list(indexToVertexIDField, sendVerticesArray, recvVerticesArray)


#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      ! These calls are needed for using any of the external velocity solvers

      !zCell is supposed to be zero when working on planar geometries (radius = 0)
      !nVertLevels should be equal to nVertLevelsSolve (no splitting of the domain in the vertical direction)
      call mpas_timer_start("velocity_solver_set_grid_data")
      call mpas_log_write("Initializing external velocity solver grid data.", flushNow=.true.)

      call interface_redirect_stdout(-1) ! time level of -1 prevents message of what time level this is

      call velocity_solver_set_grid_data(nCells, nEdges, nVertices, nVertInterfaces, &
              nCellsSolve, nEdgesSolve, nVerticesSolve, maxNEdgesOnCell, radius, &
              cellsOnEdge, cellsOnVertex, verticesOnCell, verticesOnEdge, edgesOnCell, &
              nEdgesOnCell, indexToCellID, indexToEdgeID, indexToVertexID, &
              xCell, yCell, zCell, xVertex, yVertex, zVertex, areaTriangle, &
              sendCellsArray, recvCellsArray, &
              sendEdgesArray, recvEdgesArray, &
              sendVerticesArray, recvVerticesArray)
      call mpas_timer_stop("velocity_solver_set_grid_data")
#else
      call mpas_log_write("To run with an external velocity solver you must compile MPAS with one.", MPAS_LOG_ERR)
      err = 1
#endif

      !these can be deallocated because they have been copied on the c++ side
      deallocate(sendCellsArray, &
                 recvCellsArray, &
                 sendVerticesArray, &
                 recvVerticesArray, &
                 sendEdgesArray, &
                 recvEdgesArray)

      ! Set physical parameters needed on the other side
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_ice_density)
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', config_ocean_density)
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_sea_level)
      call mpas_pool_get_config(liConfigs, 'config_default_flowParamA', config_default_flowParamA)
      call mpas_pool_get_config(liConfigs, 'config_flowLawExponent', config_flowLawExponent)
      call mpas_pool_get_config(liConfigs, 'config_thermal_thickness', config_thermal_thickness)
      call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness', config_dynamic_thickness)
      call mpas_pool_get_config(liConfigs, 'config_use_glp', config_use_glp)
      call mpas_pool_get_config(liConfigs, 'config_fem_flat_cliff_slope_limit', config_fem_flat_cliff_slope_limit)
      call mpas_pool_get_config(liConfigs, 'config_fem_land_wall_velocity', config_fem_land_wall_velocity)
      call mpas_pool_get_config(liConfigs, 'config_fem_land_wall_slope', config_fem_land_wall_slope)
      call mpas_pool_get_config(liConfigs, 'config_fem_flat_cliff_mixed_ramp', config_fem_flat_cliff_mixed_ramp)
      call mpas_pool_get_config(liConfigs, 'config_fem_flat_cliff_freeboard_ramp_start', &
         config_fem_flat_cliff_freeboard_ramp_start)
      call mpas_pool_get_config(liConfigs, 'config_fem_flat_cliff_freeboard_ramp_end', &
         config_fem_flat_cliff_freeboard_ramp_end)
      call mpas_pool_get_config(liConfigs, 'config_fem_land_downhill_slope_max', config_fem_land_downhill_slope_max)
      if (config_fem_land_downhill_slope_max < 0.0_RKIND) then
         call mpas_log_write('config_fem_land_downhill_slope_max must be non-negative.', MPAS_LOG_ERR)
         err = 1
      end if
      ! femExtensionMethod is resolved (never 'auto') by li_core_init before this routine
      ! runs, and stored per-block in meshPool rather than read from configs directly.
      call mpas_pool_get_array(meshPool, 'femExtensionMethod', femExtensionMethod)
      select case (trim(femExtensionMethod))
      case ('ismip6-era')
         fem_extension_method_code = 0_C_INT
      case ('ismip7-era')
         fem_extension_method_code = 1_C_INT
      case ('flat-cliff')
         fem_extension_method_code = 2_C_INT
         if (config_fem_flat_cliff_slope_limit < 0.0_RKIND) then
            call mpas_log_write('config_fem_flat_cliff_slope_limit must be non-negative.', MPAS_LOG_ERR)
            err = 1
         end if
         if ((config_fem_flat_cliff_freeboard_ramp_end > 0.0_RKIND) .and. &
             ((config_fem_flat_cliff_freeboard_ramp_start < 0.0_RKIND) .or. &
              (config_fem_flat_cliff_freeboard_ramp_start >= config_fem_flat_cliff_freeboard_ramp_end))) then
            call mpas_log_write('config_fem_flat_cliff_freeboard_ramp_start must be >= 0 and less than ' // &
               'config_fem_flat_cliff_freeboard_ramp_end.', MPAS_LOG_ERR)
            err = 1
         end if
      case ('ismip6-era-landcap')
         fem_extension_method_code = 3_C_INT
      case default
         call mpas_log_write(trim(femExtensionMethod) // ' is not a valid land ice fem extension method option.', &
            MPAS_LOG_ERR)
         err = 1
         fem_extension_method_code = 0_C_INT
      end select
      ! The config_fem_flat_cliff_* options are used only by 'flat-cliff'; say so if one is set
      ! away from its default under another method, rather than ignoring it silently.
      if ((trim(femExtensionMethod) /= 'flat-cliff') .and. &
          ((config_fem_flat_cliff_slope_limit /= 0.05_RKIND) .or. config_fem_flat_cliff_mixed_ramp .or. &
           (config_fem_flat_cliff_freeboard_ramp_start /= 0.0_RKIND) .or. &
           (config_fem_flat_cliff_freeboard_ramp_end /= 0.0_RKIND))) then
         call mpas_log_write('config_fem_flat_cliff_* options are set but have no effect with ' // &
            "config_fem_extension_method = '" // trim(femExtensionMethod) // "'.", MPAS_LOG_WARN)
      end if
      select case (trim(config_fem_land_wall_velocity))
      case ('free')
         land_wall_velocity_code = 0_C_INT
      case ('zero')
         land_wall_velocity_code = 1_C_INT
         if (config_fem_land_wall_slope < 0.0_RKIND) then
            call mpas_log_write('config_fem_land_wall_slope must be non-negative.', MPAS_LOG_ERR)
            err = 1
         end if
      case default
         call mpas_log_write(trim(config_fem_land_wall_velocity) // &
            ' is not a valid option for config_fem_land_wall_velocity.', MPAS_LOG_ERR)
         err = 1
         land_wall_velocity_code = 0_C_INT
      end select
#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      call velocity_solver_set_parameters(gravity, config_ice_density, config_ocean_density, config_sea_level, &
         config_default_flowParamA, &
         config_flowLawExponent, config_dynamic_thickness, &
         iceMeltingPointPressureDependence, &
         config_thermal_thickness, &
         li_mask_ValueAlbanyActive, li_mask_ValueIce, &
         merge(1_C_INT, 0_C_INT, config_use_glp), &
         fem_extension_method_code, &
         config_fem_flat_cliff_slope_limit, &
         land_wall_velocity_code, config_fem_land_wall_slope, &
         merge(1_C_INT, 0_C_INT, config_fem_flat_cliff_mixed_ramp), &
         config_fem_flat_cliff_freeboard_ramp_start, config_fem_flat_cliff_freeboard_ramp_end, &
         config_fem_land_downhill_slope_max, &
         kelvin_to_celsius, scyr, idealGasConstant )

      call interface_reset_stdout()
#endif


      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_external_block_init.", MPAS_LOG_ERR)
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_block_init



!***********************************************************************
!
!  routine li_velocity_external_solve
!
!> \brief   Interface to call external velocity solvers
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine calls external first-order velocity solvers and/or Stokes velocity solvers.
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_solve(domain, meshPool, geometryPool, thermalPool, hydroPool, scratchPool, &
         velocityPool, err)

       use li_mask

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(in) :: domain

      type (mpas_pool_type), intent(in) :: &
          meshPool !< Input: mesh information

      type (mpas_pool_type), intent(in) :: &
          geometryPool !< Input: geometry information

      type (mpas_pool_type), intent(in) :: &
          thermalPool !< Input: thermal information

      type (mpas_pool_type), intent(in) :: &
          hydroPool !< Input: hydro information

      type (mpas_pool_type), intent(in) :: &
          scratchPool !< Input: scratch information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: &
         velocityPool          !< Input/Output: velocity information

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:), pointer :: &
         thickness, bedTopography, lowerSurface, upperSurface, layerThicknessFractions, betaSolve, sfcMassBal
      real (kind=RKIND), dimension(:), pointer :: drivingStressVert
      real (kind=RKIND), dimension(:), pointer :: drivingStress
      real (kind=RKIND), dimension(:,:), pointer :: &
         normalVelocity, uReconstructX, uReconstructY, uReconstructZ
      real (kind=RKIND), dimension(:,:), pointer :: temperature
      real (kind=RKIND), dimension(:), pointer :: stiffnessFactor
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), pointer :: effectivePressureLimited
      real (kind=RKIND), dimension(:), pointer :: muFriction
      integer, pointer :: lastVelocitySolveFailed
      real (kind=RKIND), dimension(:), pointer :: bedRoughnessRC
      real (kind=RKIND), dimension(:), pointer :: bulkFriction
      real (kind=RKIND), dimension(:), pointer :: basalDebrisFactor
      real (kind=RKIND), pointer :: deltat
      integer, dimension(:), pointer :: vertexMask, cellMask, edgeMask
      integer, dimension(:,:), pointer :: dirichletVelocityMask
      character (len=StrKIND), pointer :: config_velocity_solver
      logical, pointer :: config_always_compute_fem_grid
      logical, pointer :: config_fem_prune_unanchored_ice
      logical, pointer :: config_output_external_velocity_solver_data
      logical, pointer :: config_nonconvergence_error
      real (kind=RKIND), pointer :: config_ice_density
      real (kind=RKIND), pointer :: config_effective_pressure_max
      integer, pointer :: anyDynamicVertexMaskChanged
      integer, pointer :: dirichletMaskChanged
      integer, pointer :: nEdges
      integer, pointer :: nCells
      integer, pointer :: nVertLevels
      integer, pointer :: timestepNumber
      type (field2dReal), pointer :: dissipationVertexField
      real (kind=RKIND), dimension(:,:), pointer :: heatDissipation  ! on cells
      integer :: iEdge
      integer :: iCell
      integer :: albanyVelocityErrorTmp
      integer :: globalAlbanyVelocityErrorTmp
      real(kind=RKIND), parameter :: secondsInYear = scyr
         !< The value of seconds in a year assumed by external dycores
      integer, pointer :: albanyVelocityError

      err = 0

      ! configs
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', config_velocity_solver)
      call mpas_pool_get_config(liConfigs, 'config_always_compute_fem_grid', config_always_compute_fem_grid)
      call mpas_pool_get_config(liConfigs, 'config_fem_prune_unanchored_ice', config_fem_prune_unanchored_ice)
      call mpas_pool_get_config(liConfigs, 'config_output_external_velocity_solver_data', &
         config_output_external_velocity_solver_data)
      call mpas_pool_get_config(liConfigs, 'config_nonconvergence_error', config_nonconvergence_error)
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_ice_density)
      call mpas_pool_get_config(liConfigs, 'config_effective_pressure_max', config_effective_pressure_max)

      ! Mesh variables
      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', layerThicknessFractions)
      call mpas_pool_get_array(meshPool, 'deltat', deltat)
      call mpas_pool_get_array(meshPool, 'timestepNumber', timestepNumber)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

      ! Geometry variables
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopography)
      call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSurface)
      call mpas_pool_get_array(geometryPool, 'upperSurface', upperSurface)
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, timeLevel = 1)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'sfcMassBal', sfcMassBal)

      ! Thermal variables
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'heatDissipation', heatDissipation)

      ! Velocity variables
      call mpas_pool_get_array(velocityPool, 'normalVelocity', normalVelocity)
      call mpas_pool_get_array(velocityPool, 'uReconstructX', uReconstructX)
      call mpas_pool_get_array(velocityPool, 'uReconstructY', uReconstructY)
      call mpas_pool_get_array(velocityPool, 'uReconstructZ', uReconstructZ)
      call mpas_pool_get_array(velocityPool, 'betaSolve', betaSolve)
      call mpas_pool_get_array(velocityPool, 'drivingStressVert', drivingStressVert)
      call mpas_pool_get_array(velocityPool, 'drivingStress', drivingStress)
      call mpas_pool_get_array(velocityPool, 'muFriction', muFriction)
      call mpas_pool_get_array(velocityPool, 'lastVelocitySolveFailed', lastVelocitySolveFailed)
      call mpas_pool_get_array(velocityPool, 'bedRoughnessRC', bedRoughnessRC)
      call mpas_pool_get_array(velocityPool, 'bulkFriction', bulkFriction)
      call mpas_pool_get_array(velocityPool, 'basalDebrisFactor', basalDebrisFactor)
      call mpas_pool_get_array(velocityPool, 'anyDynamicVertexMaskChanged', anyDynamicVertexMaskChanged)
      call mpas_pool_get_array(velocityPool, 'dirichletMaskChanged', dirichletMaskChanged)
      call mpas_pool_get_array(velocityPool, 'dirichletVelocityMask', dirichletVelocityMask, timeLevel = 1)
      call mpas_pool_get_array(velocityPool, 'stiffnessFactor', stiffnessFactor)
      call mpas_pool_get_array(velocityPool, 'albanyVelocityError', albanyVelocityError)

      ! Hydro variables
      call mpas_pool_get_array(hydroPool, 'effectivePressure', effectivePressure)
      call mpas_pool_get_array(velocityPool, 'effectivePressureLimited', effectivePressureLimited)

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      ! Capture Albany output
      call interface_redirect_stdout(timestepNumber)
#endif

      ! Create version of effectivePressure field with limits applied
      do iCell = 1, nCells
         effectivePressureLimited(iCell) = max(0.0_RKIND, effectivePressure(iCell)) ! Never pass a negative N
         effectivePressureLimited(iCell) = min(config_effective_pressure_max, effectivePressureLimited(iCell))
      enddo

      ! ==================================================================
      ! External dycore calls to be made only when vertex mask changes
      ! ==================================================================

      ! Note these functions will always be called on the first solve because we
      ! initialize vertexMask to garbage which sets anyDynamicVertexMaskChanged to 1.
      if ((anyDynamicVertexMaskChanged == 1) .or. (config_always_compute_fem_grid) .or. &
          (dirichletMaskChanged == 1) ) then
         call mpas_log_write("Generating new external velocity solver FEM grid.", flushNow=.true.)
         if (config_fem_prune_unanchored_ice) then
            ! femVertexMask is normally set by li_velocity_external_prune_unanchored, called from li_velocity_solve
            if (.not. associated(femVertexMask)) &
               call li_velocity_external_prune_unanchored(domain, meshPool, geometryPool, velocityPool, err)
            call generate_fem_grid(config_velocity_solver, femVertexMask, cellMask, dirichletVelocityMask, &
                 layerThicknessFractions, lowerSurface, thickness, bedTopography, err)
         else
            call generate_fem_grid(config_velocity_solver, vertexMask, cellMask, dirichletVelocityMask, &
                 layerThicknessFractions, lowerSurface, thickness, bedTopography, err)
         endif
      endif


      ! ==================================================================
      ! External dycore calls to be made every time step (solve velocity!)
      ! ==================================================================

      ! convert from m/s (used by MPAS) to m/yr (used by external dycores)
      normalVelocity = normalVelocity * secondsInYear  ! this is intent(out) by dycores, but setting anyway for consistency
      uReconstructX =  uReconstructX  * secondsInYear
      uReconstructY =  uReconstructY  * secondsInYear

      call mpas_log_write("Beginning velocity solve using external velocity solver.", flushNow=.true.)

      select case (config_velocity_solver)
      case ('L1L2') ! ===============================================
#ifdef USE_EXTERNAL_L1L2
          call mpas_timer_start("velocity_solver_solve_L1L2")
          call velocity_solver_solve_L1L2(lowerSurface, thickness, betaSolve, temperature, &
                uReconstructX, uReconstructY,  &  ! Dirichlet boundary values to apply where dirichletVelocityMask=1
                normalVelocity, uReconstructX, uReconstructY)  ! return values
          call mpas_timer_stop("velocity_solver_solve_L1L2")

          if (config_output_external_velocity_solver_data) then
             ! Optional calls to have LifeV output data files
             call mpas_timer_start("velocity_solver export")
             call velocity_solver_export_2d_data(lowerSurface, thickness, betaSolve)
             call velocity_solver_export_L1L2_velocity();
             call mpas_timer_stop("velocity_solver export")
          endif
#else
              call mpas_log_write("External LifeV library needed to run L1L2 dycore.", MPAS_LOG_ERR)
              err = 1
              return
#endif

      case ('FO') ! ===============================================
#ifdef USE_EXTERNAL_FIRSTORDER

          ! Allocate scratch var for dissipation on vertices
          ! (Since it is a 3d field, making it scratch)
          call mpas_pool_get_field(scratchPool, 'workLevelVertex', dissipationVertexField)
          call mpas_allocate_scratch_field(dissipationVertexField, .true.)


          call mpas_timer_start("velocity_solver_solve_FO")
          albanyVelocityErrorTmp = 0
          call velocity_solver_solve_FO(bedTopography, lowerSurface, thickness, &
                betaSolve, sfcMassBal, temperature, stiffnessFactor, &
                effectivePressureLimited, muFriction, &
                bedRoughnessRC, bulkFriction, basalDebrisFactor, &
                uReconstructX, uReconstructY,  &  ! Dirichlet boundary values to apply where dirichletVelocityMask=1
                normalVelocity, drivingStressVert, dissipationVertexField % array, uReconstructX, uReconstructY, &  ! return values
                deltat, albanyVelocityErrorTmp)  ! return values
          call mpas_timer_stop("velocity_solver_solve_FO")

          ! this error code is accumulated here because the velocity solver will be called multiple times per time step
          ! when using the RK time-stepper.
          albanyVelocityError = albanyVelocityError + albanyVelocityErrorTmp

          if (albanyVelocityErrorTmp >= 1) then
             if (config_nonconvergence_error) then
                call mpas_log_write("Albany velocity solve failed to converge!  " // &
                   "Check log.albany.0000.out for more information.", MPAS_LOG_ERR)
                err = ior(err, albanyVelocityErrorTmp)
             else
                call mpas_log_write("Albany velocity solve failed to converge!  " // &
                   "Check log.albany.0000.out for more information.", MPAS_LOG_WARN)
             endif
          endif


          ! Flag whether the most recent solve failed (used to guard basal friction heating)
          call mpas_dmpar_max_int(domain % dminfo, albanyVelocityErrorTmp, globalAlbanyVelocityErrorTmp)
          lastVelocitySolveFailed = min(globalAlbanyVelocityErrorTmp, 1)

          ! Now interpolate from vertices to cell centers
          if (albanyVelocityErrorTmp == 0) then
             ! the dissipationVertexField can have garbage if the solver didn't converge,
             ! so keep previous timestep's field if nonconvergence
             call li_interpolate_vertex_to_cell_2d(meshPool, dissipationVertexField % array, heatDissipation)
             heatDissipation = heatDissipation / (config_ice_density * cp_ice)
          endif
          call mpas_deallocate_scratch_field(dissipationVertexField, .true.)

          call li_interpolate_vertex_to_cell_1d(meshPool, drivingStressVert, drivingStress)

          if (config_output_external_velocity_solver_data) then
             call mpas_timer_start("velocity_solver export")
             call velocity_solver_export_FO_velocity()
             call mpas_timer_stop("velocity_solver export")
          endif
#else
              call mpas_log_write("External library needed to run FO dycore.", MPAS_LOG_ERR)
              err = 1
              return
#endif

      case ('Stokes') ! ===============================================
#ifdef USE_EXTERNAL_STOKES
          call mpas_timer_start("velocity_solver_solve_stokes")
          call velocity_solver_solve_stokes(lowerSurface, thickness, betaSolve, temperature, &
                uReconstructX, uReconstructY,  &  ! Dirichlet boundary values to apply where dirichletVelocityMask=1
                normalVelocity, uReconstructX, uReconstructY, uReconstructZ)  ! return values
          uReconstructZ = uReconstructZ / secondsInYear  ! convert from m/yr to m/s
          call mpas_timer_stop("velocity_solver_solve_stokes")
#else
          call mpas_log_write("External Stokes library needed to run stokes dycore.", MPAS_LOG_ERR)
          err = 1
          return
#endif
      end select
      call mpas_log_write("Completed velocity solve using external velocity solver.")

      ! convert from m/yr (used by external dycores) to m/s (used by MPAS)
      normalVelocity = normalVelocity / secondsInYear
      uReconstructX =  uReconstructX  / secondsInYear
      uReconstructY =  uReconstructY  / secondsInYear

      ! The external solver will calculate normalVelocity for all edges,
      ! but some of those edges are not dynamically active according to MPASLI's
      ! Voronoi grid conventions.  This zeros velocity on those edges.
      ! (Note: the choice of edges to get reconstructed used to be controlled
      !  inside the interface, but as logic got more complicated with Dirichlet
      !  b.c., that became unwieldly.  Look in the mask routine to see the logic
      !  for which edges are dynamic.)
      do iEdge = 1, nEdges
         if (.not. li_mask_is_dynamic_ice(edgeMask(iEdge)) ) normalVelocity(:,iEdge) = 0.0e0_RKIND
      end do

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      call interface_reset_stdout()
#endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_external_solve.", MPAS_LOG_ERR)
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_solve



!***********************************************************************
!
!  routine li_velocity_external_prune_unanchored
!
!> \brief   Removes unanchored floating ice from the mask the FE grid is built from
!> \details
!>  For config_fem_prune_unanchored_ice: sets femVertexMask to a copy of vertexMask in which the
!>  FE triangles of floating ice not anchored to grounded ice, a Dirichlet node or a pinned land
!>  wall have the dynamic bit cleared (see velocity_solver_prune_unanchored in
!>  Interface_velocity_solver.cpp), and sets femWallsChanged.
!>  It uses the current thickness and bed, so it must be called before every solve, after the
!>  masks and their halos are up to date.  It does halo exchanges and reductions, so all
!>  processors must call it.  When anything is pruned, it also reports, as a warning, the
!>  Albany-active cells left with no FE triangle, which get zero velocity in that solve: their
!>  number, area and ice volume.  This is so that a sizeable region held still this way (e.g. a
!>  floating patch held by a single grounded cell, which iceberg removal treats as connected)
!>  shows up in the log.
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_prune_unanchored(domain, meshPool, geometryPool, velocityPool, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      type (domain_type), intent(in) :: domain !< Input: domain (for global sums)

      type (mpas_pool_type), intent(in) :: &
          meshPool !< Input: mesh information

      type (mpas_pool_type), intent(in) :: &
          geometryPool !< Input: geometry information

      type (mpas_pool_type), intent(in) :: &
          velocityPool !< Input: velocity information

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      integer, dimension(:), pointer :: vertexMask, cellMask
      integer, dimension(:,:), pointer :: dirichletVelocityMask
      real (kind=RKIND), dimension(:), pointer :: thickness, bedTopography
      real (kind=RKIND), pointer :: config_dynamic_thickness, config_sea_level
      integer :: numPruned, wallsChanged
      real (kind=RKIND) :: xPruned, yPruned
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: verticesOnCell
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, pointer :: nCellsSolve
      integer :: iCell, iV, numFrozenLocal, numFrozen
      logical :: inFEGrid
      real (kind=RKIND) :: localSums(2), globalSums(2)  ! area, volume of the cells left out

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness', config_dynamic_thickness)
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_sea_level)

      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, timeLevel = 1)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopography)
      call mpas_pool_get_array(velocityPool, 'dirichletVelocityMask', dirichletVelocityMask, timeLevel = 1)

      if (associated(femVertexMask)) then
         if (size(femVertexMask) /= size(vertexMask)) deallocate(femVertexMask)
      endif
      if (.not. associated(femVertexMask)) allocate(femVertexMask(size(vertexMask)))

      ! Start from vertexMask: this also sets the extra (garbage) entry beyond nVertices,
      ! which the interface does not touch.
      femVertexMask(:) = vertexMask(:)
      femWallsChanged = 0

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      call mpas_timer_start("velocity_solver_prune_unanchored")
      call velocity_solver_prune_unanchored(vertexMask, cellMask, dirichletVelocityMask, thickness, &
           bedTopography, config_dynamic_thickness, config_sea_level, femVertexMask, &
           numPruned, xPruned, yPruned, wallsChanged)
      call mpas_timer_stop("velocity_solver_prune_unanchored")
      femWallsChanged = wallsChanged

      if (numPruned > 0) then
         call mpas_log_write("Left $i FE triangles of unanchored floating ice out of the FE grid " // &
              "(config_fem_prune_unanchored_ice); the one with the lowest ID is at x=$r, y=$r.", &
              intArgs=(/numPruned/), realArgs=(/xPruned, yPruned/))

         ! Albany-active cells with no FE triangle left: they get zero velocity in this solve
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
         call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCell)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         numFrozenLocal = 0
         localSums(:) = 0.0_RKIND
         do iCell = 1, nCellsSolve
            if (.not. li_mask_is_albany_active(cellMask(iCell))) cycle
            inFEGrid = .false.
            do iV = 1, nEdgesOnCell(iCell)
               if (li_mask_is_albany_active(femVertexMask(verticesOnCell(iV, iCell)))) then
                  inFEGrid = .true.
                  exit
               endif
            enddo
            if (.not. inFEGrid) then
               numFrozenLocal = numFrozenLocal + 1
               localSums(1) = localSums(1) + areaCell(iCell)
               localSums(2) = localSums(2) + areaCell(iCell) * thickness(iCell)
            endif
         enddo
         call mpas_dmpar_sum_int(domain % dminfo, numFrozenLocal, numFrozen)
         call mpas_dmpar_sum_real_array(domain % dminfo, 2, localSums, globalSums)
         if (numFrozen > 0) then
            call mpas_log_write("$i Albany-active cells (area $r km^2, ice volume $r km^3) have no FE triangle " // &
                 "left after pruning unanchored ice and get zero velocity in this solve.", MPAS_LOG_WARN, &
                 intArgs=(/numFrozen/), realArgs=(/globalSums(1) / 1.0e6_RKIND, globalSums(2) / 1.0e9_RKIND/))
         endif
      endif
#endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_prune_unanchored



!***********************************************************************
!
!  routine li_velocity_external_finalize
!
!> \brief   Finalizes external velocity solvers
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine finalizes the ice velocity solver in the external libraries.
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_finalize(err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

      if (associated(femVertexMask)) deallocate(femVertexMask)

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      ! This call is needed for using any of the external velocity solvers
      call velocity_solver_finalize()
#else
      call mpas_log_write("To run with an external velocity solver you must compile MPAS with one.", MPAS_LOG_ERR)
      err = 1
      return
#endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_finalize


!***********************************************************************
!
!  routine li_velocity_external_write_albany_mesh
!
!> \brief   Calls C++ code to write albany mesh in ascii format
!> \author Matt Hoffman
!> \date   4 May 2017
!> \version SVN:$Id$
!> \details
!>
!
!-----------------------------------------------------------------------

subroutine li_velocity_external_write_albany_mesh(domain)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      logical, pointer :: config_write_albany_ascii_mesh
      logical, pointer :: config_fem_prune_unanchored_ice
      character (len=StrKIND), pointer :: config_velocity_solver
      real (kind=RKIND), dimension(:), pointer :: &
         bedTopography, lowerSurface, upperSurface, layerThicknessFractions, beta
      real (kind=RKIND), dimension(:), pointer :: thickness, thicknessUncertainty
      real (kind=RKIND), dimension(:), pointer :: sfcMassBal, sfcMassBalUncertainty
      real (kind=RKIND), dimension(:), pointer :: floatingBasalMassBal, floatingBasalMassBalUncertainty
      real (kind=RKIND), dimension(:), pointer :: &
         observedSurfaceVelocityX, observedSurfaceVelocityY, observedSurfaceVelocityUncertainty
      real (kind=RKIND), dimension(:), pointer :: observedThicknessTendency, observedThicknessTendencyUncertainty
      real (kind=RKIND), dimension(:,:), pointer :: temperature
      real (kind=RKIND), dimension(:), pointer :: surfaceAirTemperature, basalHeatFlux
      integer, dimension(:), pointer :: vertexMask, cellMask, edgeMask, indexToCellID
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness
      real (kind=RKIND), dimension(:), pointer :: stiffnessFactor
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), pointer :: muFriction
      real (kind=RKIND), dimension(:), pointer :: bedRoughnessRC
      real (kind=RKIND), dimension(:), pointer :: bulkFriction
      real (kind=RKIND), dimension(:), pointer :: basalDebrisFactor
      integer, dimension(:,:), pointer :: dirichletVelocityMask
      type (mpas_pool_type), pointer :: meshPool, geometryPool, thermalPool, observationsPool, velocityPool, scratchPool, hydroPool
      real (kind=RKIND), pointer :: config_sea_level, config_ice_density, config_ocean_density
      integer :: iCell
      integer :: err

      call mpas_pool_get_config(liConfigs, 'config_write_albany_ascii_mesh', config_write_albany_ascii_mesh)
      if (.not. config_write_albany_ascii_mesh) then
         return ! do nothing
      endif

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
      ! Capture Albany output
      call interface_redirect_stdout(-1) ! time level of -1 prevents message of what time level this is

      ! ---
      ! Call C++ routine to calculate FEM mesh and write it out
      ! ---

      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', config_velocity_solver)
      call mpas_pool_get_config(liConfigs, 'config_fem_prune_unanchored_ice', config_fem_prune_unanchored_ice)
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_sea_level)
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_ice_density)
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', config_ocean_density)

      if (trim(config_velocity_solver) /= 'FO') then
         call mpas_log_write("config_velocity solver needs to be set to 'FO' for config_write_albany_ascii_mesh to work.", &
            MPAS_LOG_CRIT)
      endif
      ! check nBlocks
      if (domain % dminfo % total_blocks /= 1) then
         call mpas_log_write("config_write_albany_ascii_mesh currently only works on 1 block per processor.", MPAS_LOG_CRIT)
      endif

      ! get the needed fields out of pools
      ! NOTE: Assuming one block per processor!
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry', geometryPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'thermal', thermalPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'velocity', velocityPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'observations', observationsPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch', scratchPool)

      ! Mesh variables
      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', layerThicknessFractions)
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)

      ! Geometry variables
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopography)
      call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSurface)
      call mpas_pool_get_array(geometryPool, 'sfcMassBal', sfcMassBal)
      call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal', floatingBasalMassBal)
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, timeLevel = 1)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThickness)

      ! Velocity variables
      call mpas_pool_get_array(velocityPool, 'beta', beta)
      call mpas_pool_get_array(velocityPool, 'muFriction', muFriction)
      call mpas_pool_get_array(velocityPool, 'bedRoughnessRC', bedRoughnessRC)
      call mpas_pool_get_array(velocityPool, 'bulkFriction', bulkFriction)
      call mpas_pool_get_array(velocityPool, 'basalDebrisFactor', basalDebrisFactor)
      call mpas_pool_get_array(velocityPool, 'dirichletVelocityMask', dirichletVelocityMask, timeLevel = 1)
      call mpas_pool_get_array(velocityPool, 'stiffnessFactor', stiffnessFactor)

      ! Thermal variables
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'surfaceAirTemperature', surfaceAirTemperature)
      call mpas_pool_get_array(thermalPool, 'basalHeatFlux', basalHeatFlux)

      ! hydro variables
      call mpas_pool_get_array(hydroPool, 'effectivePressure', effectivePressure)

      ! Observation variables
      call mpas_pool_get_array(observationsPool, 'observedSurfaceVelocityX', observedSurfaceVelocityX)
      call mpas_pool_get_array(observationsPool, 'observedSurfaceVelocityY', observedSurfaceVelocityY)
      call mpas_pool_get_array(observationsPool, 'observedSurfaceVelocityUncertainty', observedSurfaceVelocityUncertainty)
      call mpas_pool_get_array(observationsPool, 'observedThicknessTendency', observedThicknessTendency)
      call mpas_pool_get_array(observationsPool, 'observedThicknessTendencyUncertainty', observedThicknessTendencyUncertainty)
      call mpas_pool_get_array(observationsPool, 'thicknessUncertainty', thicknessUncertainty)
      call mpas_pool_get_array(observationsPool, 'sfcMassBalUncertainty', sfcMassBalUncertainty)
      call mpas_pool_get_array(observationsPool, 'floatingBasalMassBalUncertainty', floatingBasalMassBalUncertainty)

      !----

      ! Calculate diagnostic variables to get 1. lowerSurface, 2. mask fields 3. updated edgemask.
      ! We could call diagnostic_solve_before_velocity to do all that, but the way
      ! code is currently organized, that would be a circular dependency.a

      call li_calculate_mask(meshPool, velocityPool, geometryPool, err)

      ! Lower surface is based on floatation for floating ice.  For grounded ice (and non-ice areas) it is the bed.
      where ( li_mask_is_floating_ice(cellMask) )
         lowerSurface = config_sea_level - thickness * (config_ice_density / config_ocean_density)
      elsewhere
         lowerSurface = bedTopography
      end where

      ! Ensure BMB uncertainty is 0 for grounded ice (and no ice locations)
      where (.not. (li_mask_is_floating_ice(cellMask)))
         floatingBasalMassBalUncertainty = 0.0_RKIND
      end where

      ! Create FEM mesh (without unanchored floating ice, as for a solve, if config_fem_prune_unanchored_ice)
      call mpas_log_write("Generating new external velocity solver FEM grid.", flushNow=.true.)
      if (config_fem_prune_unanchored_ice) then
         call li_velocity_external_prune_unanchored(domain, meshPool, geometryPool, velocityPool, err)
         call generate_fem_grid(config_velocity_solver, femVertexMask, cellMask, dirichletVelocityMask, &
                 layerThicknessFractions, lowerSurface, thickness, bedTopography, err)
      else
         call generate_fem_grid(config_velocity_solver, vertexMask, cellMask, dirichletVelocityMask, &
                 layerThicknessFractions, lowerSurface, thickness, bedTopography, err)
      endif

      ! call the C++ routine to write the mesh
      call mpas_log_write("Writing Albany ASCII mesh.", flushNow=.true.)
      call write_ascii_mesh(indexToCellID, bedTopography, lowerSurface, &
              beta, temperature, &
              surfaceAirTemperature, basalHeatFlux, &
              stiffnessFactor, &
              effectivePressure, muFriction, &
              bedRoughnessRC, bulkFriction, basalDebrisFactor, &
              thickness, thicknessUncertainty, &
              sfcMassBal, sfcMassBalUncertainty, &
              floatingBasalMassBal, floatingBasalMassBalUncertainty, &
              observedSurfaceVelocityX, observedSurfaceVelocityY, observedSurfaceVelocityUncertainty, &
              observedThicknessTendency, observedThicknessTendencyUncertainty)

      !----

      call interface_reset_stdout()


      ! kill the model so we don't actually run the forward model
      call mpas_log_write("Write of Albany ASCII mesh complete. Terminating execution normally.", MPAS_LOG_CRIT)

#else
      call mpas_log_write("To run with an external velocity solver you must compile MPAS with one.", MPAS_LOG_ERR)
      err = 1
      return
#endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_write_albany_mesh




!***********************************************************************
!  private subroutines
!***********************************************************************



!***********************************************************************
!
!  routine interface_stokes_init
!
!> \brief   Initializes stokes external velocity solver
!> \author Matt Hoffman
!> \date   3 October 2013
!> \details
!>  This routine initializes the ice velocity solver in the stokes
!>  external library (currently only PHG).
!
!-----------------------------------------------------------------------

   subroutine interface_stokes_init(domain, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

#ifdef USE_EXTERNAL_STOKES
      ! This call is needed for using any of the PHG velocity solvers
      call phg_init(domain % dminfo % comm)
#else
      call mpas_log_write("External Stokes library needed to run stokes dycore.", MPAS_LOG_ERR)
      err = 1
      return
#endif

   !--------------------------------------------------------------------
   end subroutine interface_stokes_init



!***********************************************************************
!
!  routine generate_fem_grid
!
!> \brief   Calls to interface to set FEM grid
!> \author Matt Hoffman
!> \date   2 April 2015
!> \details
!>  This routine calls functions in the C interface that generate the FEM grid.
!
!-----------------------------------------------------------------------

   subroutine generate_fem_grid(config_velocity_solver, vertexMask, cellMask, dirichletVelocityMask, &
              layerThicknessFractions, lowerSurface, thickness, bedTopography, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      character (len=StrKIND), pointer :: config_velocity_solver
      integer, pointer, dimension(:), intent(in) :: vertexMask, cellMask
      integer, pointer, dimension(:,:), intent(in) :: dirichletVelocityMask
      real(kind=RKIND), pointer, dimension(:), intent(in) :: layerThicknessFractions, &
             lowerSurface, thickness
      real(kind=RKIND), pointer, dimension(:), intent(in) :: bedTopography !< used to find land walls

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      err = 0

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || defined(USE_EXTERNAL_STOKES)
          call mpas_timer_start("velocity_solver_compute_2d_grid")
          call velocity_solver_compute_2d_grid(vertexMask, cellMask, dirichletVelocityMask, bedTopography)
          call mpas_timer_stop("velocity_solver_compute_2d_grid")
#else
          call mpas_log_write("To run with an external velocity solver you must compile MPAS with one.", MPAS_LOG_ERR)
          err = 1
          return
#endif

          select case (config_velocity_solver)
          case ('L1L2')  ! ===============================================
#ifdef USE_EXTERNAL_L1L2
              call mpas_timer_start("velocity_solver_init_L1L2")
              !call velocity_solver_extrude_3d_grid(layerThicknessFractions, lowerSurface, thickness)
              call velocity_solver_init_L1L2(layerThicknessFractions)
              call mpas_timer_stop("velocity_solver_init_L1L2")
#else
              call mpas_log_write("External LifeV library needed to run L1L2 dycore.", MPAS_LOG_ERR)
              err = 1
              return
#endif

          case ('FO') ! ===============================================
#ifdef USE_EXTERNAL_FIRSTORDER
              call mpas_timer_start("velocity_solver_extrude_3d_grid")
              call velocity_solver_extrude_3d_grid(layerThicknessFractions)
              call mpas_timer_stop("velocity_solver_extrude_3d_grid")
              call mpas_timer_start("velocity_solver_init_FO")
              call velocity_solver_init_FO(layerThicknessFractions)
              call mpas_timer_stop("velocity_solver_init_FO")
#else
              call mpas_log_write("External library needed to run FO dycore.", MPAS_LOG_ERR)
              err = 1
              return
#endif

          case ('Stokes') ! ===============================================
#ifdef USE_EXTERNAL_STOKES
              call mpas_timer_start("velocity_solver_extrude_3d_grid")
              call velocity_solver_extrude_3d_grid(layerThicknessFractions, lowerSurface, thickness)
              call mpas_timer_stop("velocity_solver_extrude_3d_grid")
              call mpas_timer_start("velocity_solver_init_stokes")
              call velocity_solver_init_stokes(layerThicknessFractions)
              call mpas_timer_stop("velocity_solver_init_stokes")
#else
              call mpas_log_write("External Stokes library needed to run stokes dycore.", MPAS_LOG_ERR)
              err = 1
              return
#endif
          end select

   !--------------------------------------------------------------------
   end subroutine generate_fem_grid



!***********************************************************************
!
!  routine array_from_exchange_list
!
!> \brief   Converts the MPAS Exchange Lists to flat arrays for external use
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine converts the MPAS Exchange Lists (type mpas_multihalo_exchange_list)
!>  to flat arrays for use by external dycores.
!-----------------------------------------------------------------------

   subroutine array_from_exchange_list(field, sendArray, recvArray)
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (field1DInteger), pointer, intent(in) :: field   !< Input: the field that holds the MPAS exchange lists.
      ! Any 1d integer fields will work, but it is suggested to use one of indexToCellID, indexToEdgeID, or IndexToVertexID

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      integer, dimension(:), pointer :: sendArray !< Input/Output: the flat array of elements to send,
                                                  !< should be unallocated on input
      integer, dimension(:), pointer :: recvArray !< Input/Output: the flat array of elements to receive,
                                                  !< should be unallocated on input

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
!      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (mpas_communication_list), pointer :: sendCommList, recvCommList  ! Communication lists that will be setup
         !from mpas_multihalo_exchange_list's as an intermediate step to flat arrays
      type (mpas_communication_list), pointer :: commListPtr  ! A temporary comm list pointer
      integer :: nHaloLayers, iHalo
      integer, dimension(:), pointer :: haloLayers  ! an array of halo layers, needed to setup comm lists - we want all of them
      type (field1DInteger), pointer :: fieldCursor
      integer :: nAdded, bufferOffset, i
      type (mpas_exchange_list), pointer :: exchListPtr


      ! ========================================================================
      ! Step 1: Generate communication lists from the mpas_multihalo_exchange_list's
      !   (this step is written to be compatible with multiple blocks per processor,
      !    even though that is not supported for external dycores.)
      !   This is done because communication lists have the various halos collapsed
      !   into a single list.
      ! ========================================================================

      ! == First prepare communication lists
      nHaloLayers = size(field % sendList % halos)
      allocate(haloLayers(nHaloLayers))
      do iHalo = 1, nHaloLayers
         haloLayers(iHalo) = iHalo
      end do
      ! Built new send/receive communication lists that have procID & nList filled out.
      call mpas_dmpar_build_comm_lists(field % sendList, field % recvList, haloLayers, &
         field % dimsizes, sendCommList, recvCommList)


      ! == Next populate the commLists' ibuffer field with the element indices to communicate

      ! NOTE:  Looping over the various block's via the field linked list is NOT needed
      !  because packing the communication list with indices will be garbage
      !  if there is more than one block per processor since the indices are block specific.
      !  External dycores currently only support one block per processor and
      !  this subroutine would need substantial modification to support more.
      !  However I am keeping the code that traverses blocks
      !  because this section is taken from mpas_dmpar_exch_halo_field1d_integer
      !  and retaining it makes comparison to that subroutine easier.  The only
      !  difference is the assignements to the ibuffers.
      !  A check for 1 block per proc is in li_velocity_external_init.


      ! Allocate space in send lists, and copy data into buffer
      commListPtr => sendCommList
      do while(associated(commListPtr))  ! Traverse all the processors to be sent to.
        allocate(commListPtr % ibuffer(commListPtr % nList))
        nullify(commListPtr % rbuffer)
        bufferOffset = 0
        do iHalo = 1, nHaloLayers
          nAdded = 0

          fieldCursor => field
          do while(associated(fieldCursor))  ! This is the linked list traversal that is NOT needed.
            exchListPtr => fieldCursor % sendList % halos(haloLayers(iHalo)) % exchList
            do while(associated(exchListPtr))
              if (exchListPtr % endPointID == commListPtr % procID) then
                do  i = 1, exchListPtr % nList
                  commListPtr % ibuffer(exchListPtr % destList(i) + bufferOffset) = exchListPtr % srcList(i)
                     ! local indices to go into the send communication list

                  nAdded = nAdded + 1

                end do
              end if

              exchListPtr => exchListPtr % next
            end do

            fieldCursor => fieldCursor % next
          end do
          bufferOffset = bufferOffset + nAdded
        end do

        commListPtr => commListPtr % next
      end do


      ! Allocate space in recv lists, and copy data into buffer
      commListPtr => recvCommList
      do while(associated(commListPtr))  ! Traverse all the processors to receive from.
        allocate(commListPtr % ibuffer(commListPtr % nList))
        nullify(commListPtr % rbuffer)
        bufferOffset = 0
        do iHalo = 1, nHaloLayers
          nAdded = 0
          fieldCursor => field
          do while(associated(fieldCursor))  ! This is the linked list traversal that is NOT needed.
            exchListPtr => fieldCursor % recvList % halos(haloLayers(iHalo)) % exchList
            do while(associated(exchListPtr))
              if (exchListPtr % endPointID == commListPtr % procID) then
                do i = 1, exchListPtr % nList
                  commListPtr % ibuffer( exchListPtr % srcList(i) + bufferOffset ) = exchListPtr % destList(i)
                     ! buffer index to go into the receive communication list

                end do
                nAdded = max(nAdded, maxval(exchListPtr % srcList))
              end if
              exchListPtr => exchListPtr % next
            end do

            fieldCursor => fieldCursor % next
          end do
          bufferOffset = bufferOffset + nAdded
        end do
        commListPtr => commListPtr % next
      end do


      ! ========================================================================
      ! Step 2: Flatten the communication lists to flat arrays
      ! ========================================================================
      call fill_exchange_array(sendCommList, sendArray)
      call fill_exchange_array(recvCommList, recvArray)


      ! Clean up
      call mpas_dmpar_destroy_communication_list(sendCommList)
      call mpas_dmpar_destroy_communication_list(recvCommList)
      deallocate(haloLayers)

   end subroutine array_from_exchange_list
!***********************************************************************


!***********************************************************************
!
!  routine fill_exchange_array
!
!> \brief   Fills the flat array for external use with information from an MPAS communication list
!> \author Matt Hoffman
!> \date   15 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine converts the MPAS Communication Lists (type mpas_communication_list)
!>  to flat arrays for use by external dycores.  The arrays have this format:
!>
!>  Pos 1: total size of array
!>  For each processor to be communicated with:
!>    Pos 1: processor ID
!>    Pos 2: nList (number of elements in this processor's sub-list
!>    Pos 3 to 3+nList-1:  local indices of elements to be communicated (using 0-based indexing for C/C++)
!-----------------------------------------------------------------------
   subroutine fill_exchange_array(commList, commArray)
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_communication_list), pointer, intent(in) :: &
         commList  !< Input: Communication list to be flattened

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      integer, dimension(:), pointer :: commArray !< Input/Output: the flat array of elements to communicate,
                                                  !< should be unallocated on input

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
!      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer :: arraySize ! size of array to house the send or receive list (sendArray, recvArray)
      integer :: offset !  offset for adding metadata about each processor into the flat commArray
      integer :: i
      type (mpas_communication_list), pointer :: commListPtr
         !< A temporary comm list pointer for traversing linked lists

      arraySize = 1 !in first position we will store the size of the array
      commListPtr => commList
      do while (associated(commListPtr))
         ! for each processor to be communicated with, we will store the procID, nList,
         ! and then the list of local indices to be communicated
         arraySize = arraySize + commListPtr % nlist + 2
         commListPtr => commListPtr % next
      end do

      allocate(commArray(arraySize))

      commArray(1) = arraySize
      offset = 2    ! we will store the procID, nList before the list of local indices
      commListPtr => commList
      do while (associated(commListPtr))
         commArray(offset) = commListPtr % procID  ! store procID
         offset = offset + 1
         commArray(offset) = commListPtr % nlist   ! store nList
         do i = 1 , commListPtr % nlist
            commArray(i+offset) = commListPtr % ibuffer(i) -1
              ! add the list of elements to be communicated, switching to 0-based indexing for C/C++
         end do
         offset = offset + commListPtr % nlist + 1

         commListPtr => commListPtr % next
      end do

   end subroutine fill_exchange_array
!***********************************************************************


end module li_velocity_external

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
