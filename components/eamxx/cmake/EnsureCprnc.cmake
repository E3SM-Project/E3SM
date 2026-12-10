# Ensure cprnc is built (we don't use any prebuilt one, since building it is cheap
# and this way it is compiled with the same toolchain as the rest of the build)
# just by adding
#
#   include(EnsureCprnc)
#
# to your CMakeLists.txt.

include (EkatUtils)
# cprnc needs the genf90 target. In a standalone build scorpio defines it, so this
# file must be included after scorpio is configured (else, both would try to create
# it). Defining GENF90_PATH makes cprnc use the genf90 shipped with cime, rather than
# fetching it (and redefining the genf90 target).
set (GENF90_PATH ${SCREAM_BASE_DIR}/../../cime/CIME/non_py/externals/genf90)

if (NOT TARGET cprnc)
  if (SCREAM_CIME_BUILD)
    string (CONCAT MSG
            "WARNING! By default, scream should not build tests in a CIME build,\n"
            "and cprnc should only be built by scream in case tests are enabled.\n"
            "If you explicitly requested tests to be on in a CIME build,\n"
            "then you can discard this warning. Otherwise, please, contact developers.\n")
    message("${MSG}")
  endif()
  set(BLDROOT ${PROJECT_BINARY_DIR}/externals/cprnc)
  file(WRITE ${BLDROOT}/Macros.cmake
    "
    set(SCC ${CMAKE_C_COMPILER})
    set(SFC ${CMAKE_Fortran_COMPILER})
    set(FFLAGS \"${CMAKE_Fortran_FLAGS}\")
    set(NETCDF_PATH ${NetCDF_Fortran_PATH})
    "
  )
  set(SRC_ROOT ${SCREAM_BASE_DIR}/../..)
  # Let's make sure cprnc can at least find the FindNetCDF.cmake
  # module that scorpio has.
  list(APPEND CMAKE_MODULE_PATH ${SRC_ROOT}/externals/scorpio/cmake)
  add_subdirectory(${SRC_ROOT}/cime/CIME/non_py/cprnc ${BLDROOT})
  EkatDisableAllWarning(cprnc)

  set(CPRNC_BINARY ${BLDROOT}/cprnc CACHE INTERNAL "")
endif()

# Tests use these to run cprnc and compare nc files
configure_file (${SCREAM_BASE_DIR}/cmake/CprncTest.cmake.in
                ${CMAKE_BINARY_DIR}/bin/CprncTest.cmake @ONLY)
configure_file(${SCREAM_BASE_DIR}/cmake/ProcessUtils.cmake
               ${CMAKE_BINARY_DIR}/bin/ProcessUtils.cmake COPYONLY)
