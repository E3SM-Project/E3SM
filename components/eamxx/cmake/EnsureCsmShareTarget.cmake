# Ensure the csm_share target exists.
#   - CIME build: wrap the pre-built csm_share lib in an INTERFACE target
#   - standalone build: build the needed subset of csm_share sources
# Just include this file; it is a no-op if the target already exists.

if (NOT TARGET csm_share)
  if (SCREAM_CIME_BUILD)
    find_package(CsmShare REQUIRED)

  else()
    # The csm_share sources depend on the genf90 target, which scorpio defines
    include (${CMAKE_CURRENT_LIST_DIR}/EnsureScorpioTargets.cmake)

    # Set variables needed for processing genf90 templates
    set(CIMEROOT ${SCREAM_BASE_DIR}/../../cime)
    list(APPEND CMAKE_MODULE_PATH ${CIMEROOT}/CIME/non_py/src/CMake)
    set(GENF90 ${CIMEROOT}/CIME/non_py/externals/genf90/genf90.pl)
    set(ENABLE_GENF90 True)
    include(genf90_utils)
    include(Sourcelist_utils)

    # GENF90_SOURCE lists source files we will need to run through the genf90 perl script
    set (GENF90_SOURCE
        ${SCREAM_BASE_DIR}/../../share/util/shr_infnan_mod.F90.in
        ${SCREAM_BASE_DIR}/../../share/util/shr_assert_mod.F90.in
    )
    # FORTRAN_SOURCE lists the source files we want to build that do NOT need to be run through the genf90
    # perl script. We will append to this list below with our processed genf90 files.
    set (FORTRAN_SOURCE
        ${SCREAM_BASE_DIR}/../../share/util/pcd_const.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_abort_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_const_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_file_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_kind_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_log_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_mpi_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_orb_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_strconvert_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_sys_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_reprosum_mod.F90
        ${SCREAM_BASE_DIR}/../../share/util/shr_reprosumx86.c
    )
    # Process genf90 template files. This adds a custom command (and hence target) for each f90 source
    # that needs to be built from the genf90 template files listed in GENF90_SOURCE.
    foreach (SRC_FILE ${GENF90_SOURCE})
        string(REPLACE ".in" "" SRC_FILE_STRIPPED ${SRC_FILE})
        get_filename_component(BASENAME ${SRC_FILE_STRIPPED} NAME)
        set(SRC_FILE_OUT "${CMAKE_CURRENT_BINARY_DIR}/${BASENAME}")
        add_custom_command (
            OUTPUT ${SRC_FILE_OUT}
            COMMAND ${GENF90} ${SRC_FILE} > ${SRC_FILE_OUT}
            DEPENDS ${SRC_FILE} genf90)
        list(APPEND FORTRAN_SOURCE ${SRC_FILE_OUT})
    endforeach ()
    set(share_sources ${FORTRAN_SOURCE})

    add_library(csm_share ${share_sources})

    # These CPP macros are needed in shr_infnan_mod and shr_sys_mod (the latter declares system/chdir as external
    # functions if LINUX is defined but CPRGNU is not, which breaks the link with gfortran).
    # NOTE: the C++ compiler may be Clang (e.g., hipcc) while the Fortran compiler is gfortran, so CPRGNU must
    #       also be set based on the Fortran compiler (and CPRCRAY only if the Fortran compiler is not GNU)
    target_compile_definitions(csm_share PUBLIC
      $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<OR:$<CXX_COMPILER_ID:GNU>,$<Fortran_COMPILER_ID:GNU>>>:CPRGNU>
      $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CXX_COMPILER_ID:Intel>>:CPRINTEL>
      $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CXX_COMPILER_ID:IntelLLVM>>:CPRINTEL>
      $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CXX_COMPILER_ID:Clang>,$<NOT:$<Fortran_COMPILER_ID:GNU>>>:CPRCRAY>
      $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CXX_COMPILER_ID:clang>,$<NOT:$<Fortran_COMPILER_ID:GNU>>>:CPRCRAY>
      EAMXX_STANDALONE)


    if (${CMAKE_SYSTEM} MATCHES "Linux")
      target_compile_definitions(csm_share PUBLIC LINUX)
    endif()
    set_target_properties(csm_share PROPERTIES
      Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules)
    target_include_directories(csm_share PUBLIC ${CMAKE_CURRENT_BINARY_DIR}/modules)
    # C++ header of the Physical Constants Dictionary (pcd_const.h)
    target_include_directories(csm_share PUBLIC ${SCREAM_BASE_DIR}/../../share/util_cxx)
  endif ()
endif ()

