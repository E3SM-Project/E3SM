# Set cmake config options for Homme
set (HOMME_SOURCE_DIR ${SCREAM_BASE_DIR}/../homme CACHE INTERNAL "Homme source directory")
set (HOMME_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/homme CACHE INTERNAL "Homme binary directory")

# If using Intel, we need to tell Homme to link against mkl rather than lapack

if (CMAKE_CXX_COMPILER_ID MATCHES "^(Intel|IntelLLVM)$")
  option (HOMME_USE_MKL "Whether to use Intel's MKL instead of blas/lapack" ON)
  option (HOMME_FIND_BLASLAPACK "Whether to use system blas/lapack" OFF)
else ()
  option (HOMME_USE_MKL "Whether to use Intel's MKL instead of blas/lapack" OFF)
  option (HOMME_FIND_BLASLAPACK "Whether to use system blas/lapack" ON)
endif ()

# Disable all the targets by default
set(BUILD_HOMME_SWEQX        OFF CACHE BOOL "")
set(BUILD_HOMME_PREQX        OFF CACHE BOOL "")
set(BUILD_HOMME_THETA        OFF CACHE BOOL "")
set(BUILD_HOMME_PREQX_ACC    OFF CACHE BOOL "")
set(BUILD_HOMME_PREQX_KOKKOS OFF CACHE BOOL "")
set(BUILD_HOMME_PESE         OFF CACHE BOOL "")
set(BUILD_HOMME_SWIM         OFF CACHE BOOL "")
set(BUILD_HOMME_PRIM         OFF CACHE BOOL "")

set(HOMME_ENABLE_COMPOSE     ON  CACHE BOOL "")

set(BUILD_HOMME_TOOL         OFF CACHE BOOL "")

if (NOT Kokkos_ENABLE_SERIAL)
  # We don't really *need* composef90, but Homme always builds it, so we need
  # to make sure it can build without errors.
  message(FATAL_ERROR "Homme's composef90 library requires Kokkos_ENABLE_SERIAL=ON.")
endif()

# We need homme's pio support for RRM grids, so force this option if this is a
# CIME build.
set(PIO_OFF TRUE)
if (SCREAM_CIME_BUILD)
  set(PIO_OFF FALSE)
endif ()
set(BUILD_HOMME_WITHOUT_PIOLIBRARY ${PIO_OFF} CACHE BOOL "" FORCE)

# Only enable openMP in homme if Kokkos has openmp
option (ENABLE_OPENMP "OpenMP across elements" ${Kokkos_ENABLE_OPENMP})

# Enable targets in HOMME. For SCREAM, just enable theta, for now
set (BUILD_HOMME_THETA_KOKKOS ON CACHE BOOL "")

# This prevents Homme from building kokkos internally
# Note: if/when Homme will rely on EKAT for kokkos, you can get rid of this
set (E3SM_INTERNAL_KOKKOS_ALREADY_BUILT TRUE)

# Make Homme use the same pack size that scream does
set (HOMMEXX_VECTOR_SIZE ${SCREAM_PACK_SIZE} CACHE STRING "")

# Set Homme mpi on device option
option (HOMMEXX_MPI_ON_DEVICE "Whether we want to use device pointers for MPI calls (relevant only for GPU builds)" ${SCREAM_MPI_ON_DEVICE})

# configure Homme folder
add_subdirectory(${HOMME_SOURCE_DIR} ${HOMME_BINARY_DIR})

#######################################################################
#     Macro to create dyn lib with specific compile-time options      #
#######################################################################

# This internal var allows to keep track of already created libs.
# If a test needs a lib already created, we simply retrieve it,
# otherwise we build a new library.
set (DynamicsLibsCreated   "" CACHE INTERNAL "List of created dynamics libraries names")

# NOTE: this macro creates TWO libraries: a homme library,
#       and a scream dynamics one.
macro (CreateDynamicsLib HOMME_TARGET NP PLEV QSIZE)
  if (NOT ${HOMME_TARGET} STREQUAL "theta-l_kokkos")
    message (FATAL_ERROR "Error! So far, SCREAM only supports 'theta-l_kokkos' as dynamics target.")
  endif()

  add_definitions(-DHAVE_CONFIG_H)

  # Create the lib name, and proceed building only if not already built
  set (hommeLibName "${HOMME_TARGET}_${NP}_${PLEV}_${QSIZE}")
  if ("${hommeLibName}" IN_LIST DynamicsLibsCreated)
    # This dynamics lib was built already somewhere in the project. Nothing to do
    set (dynLibName scream_${hommeLibName})
  else ()

    # Add this library name to the list of created libraries
    # Note: list(APPEND var items) does *not* work for cache variables
    set (DynamicsLibsCreated
         ${DynamicsLibsCreated}
         ${hommeLibName}
         CACHE INTERNAL "List of created dynamics libraries names"
    )
    # Set the dynamics library directory

    set (PREQX_NP ${NP})
    set (PREQX_PLEV ${PLEV})
    set (PREQX_QSIZE_D ${QSIZE})
    set (PREQX_USE_ENERGY FALSE)

    #####################################
    ###      Build Homme library      ###
    #####################################

    # Gather sources
    THETAL_KOKKOS_SETUP()

    # Re-set this, so that it is visible from wherever the macro is called
    set (HOMME_USE_KOKKOS TRUE)

    # Create the library
    createExecLib (${hommeLibName} ${HOMME_TARGET} "${THETAL_DEPS}" "${EXEC_LIB_INCLUDE_DIRS}"
                   ${PREQX_NP} ${PREQX_PLEV} ${PREQX_USE_ENERGY} ${QSIZE_D})
    target_compile_definitions(${hommeLibName} PUBLIC HOMMEXX_CONFIG_IS_CMAKE SCREAM)

    # Homme's Fortran code triggers a large number of benign warnings that would
    # bury the useful ones in the build log:
    #  - conversion: implicit narrowing, e.g. quad precision GLL points to real(8)
    #  - unused-dummy-argument: interfaces are shared among different dycores
    # Silence them (for the Fortran sources of this lib only, and without
    # propagating the flags to the targets that link against it).
    target_compile_options(${hommeLibName} PRIVATE
      $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-Wno-conversion>
      $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-Wno-unused-dummy-argument>)
    # Link to cime's csm_share lib
    target_link_libraries (${hommeLibName} PUBLIC csm_share)
    if (HOMME_ENABLE_COMPOSE)
      target_link_libraries (${hommeLibName} PUBLIC composec++)
    endif()

    if (Kokkos_ENABLE_CUDA)
      # In debug builds, turn off fused multiply-add, so that device results stay BFB with host.
      # Except on pm-gpu, where --fmad=false is causing nondeterminism in RRTMGP,
      # perhaps due to an nvcc bug.
      string(TOLOWER "${CMAKE_BUILD_TYPE}" CMAKE_BUILD_TYPE_ci)
      if (CMAKE_BUILD_TYPE_ci STREQUAL "debug" AND NOT SCREAM_MACHINE STREQUAL "pm-gpu")
        target_compile_options(${hommeLibName} PUBLIC "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
      endif()
    endif()

    if (Kokkos_ENABLE_OPENMP)
      find_package(OpenMP REQUIRED COMPONENTS Fortran)
      target_link_libraries(${hommeLibName} PUBLIC OpenMP::OpenMP_Fortran)
    endif()

    #####################################
    ###     Build SCREAM library      ###
    #####################################

    # Gather sources
    set (SCREAM_DYNAMICS_SRC_DIR ${SCREAM_SRC_DIR}/dynamics/homme)

    set (SCREAM_DYNAMICS_SOURCES
      ${SCREAM_DYNAMICS_SRC_DIR}/eamxx_homme_process_interface.cpp
      ${SCREAM_DYNAMICS_SRC_DIR}/eamxx_homme_fv_phys.cpp
      ${SCREAM_DYNAMICS_SRC_DIR}/homme_instance.cpp
      ${SCREAM_DYNAMICS_SRC_DIR}/homme_model_init.cpp
      ${SCREAM_DYNAMICS_SRC_DIR}/eamxx_homme_rayleigh_friction.cpp
      ${SCREAM_DYNAMICS_SRC_DIR}/homme_grids_manager.cpp
      ${SCREAM_DYNAMICS_SRC_DIR}/eamxx_homme_3d_turbulence_strain.cpp
      ${SCREAM_DYNAMICS_SRC_DIR}/interface/homme_context_mod.F90
      ${SCREAM_DYNAMICS_SRC_DIR}/interface/homme_driver_mod.F90
      ${SCREAM_DYNAMICS_SRC_DIR}/interface/homme_grid_mod.F90
      ${SCREAM_DYNAMICS_SRC_DIR}/interface/homme_params_mod.F90
      ${SCREAM_DYNAMICS_SRC_DIR}/interface/dyn_grid_mod.F90
      ${SCREAM_DYNAMICS_SRC_DIR}/interface/phys_grid_mod.F90
    )

    # Create library
    set (dynLibName scream_${hommeLibName})
    add_library(${dynLibName} ${SCREAM_DYNAMICS_SOURCES})
    target_compile_definitions(${dynLibName} PUBLIC EAMXX_HAS_HOMME)
    target_link_libraries(${dynLibName} PUBLIC eamxx_field eamxx_grid eamxx_remap eamxx_atm_process eamxx_data_managers eamxx_algorithm ${hommeLibName})
    get_target_property(modulesDir ${hommeLibName} Fortran_MODULE_DIRECTORY)
    set_target_properties(${dynLibName} PROPERTIES Fortran_MODULE_DIRECTORY ${modulesDir})
    target_include_directories(${dynLibName} PUBLIC ${modulesDir})
  endif()
endmacro(CreateDynamicsLib)

if (NOT SCREAM_LIB_ONLY)
  add_subdirectory (tests)
endif()
