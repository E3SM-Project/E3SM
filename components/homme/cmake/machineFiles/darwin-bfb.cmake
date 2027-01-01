# CMake initial cache file for macOS, for BFB (Fortran vs C++) testing
# (the HOMMEBFB tests in the E3SM homme_integration suite)
#
# NOTE: these must be set BEFORE including darwin.cmake (the first value set in the cache wins)
SET (HOMMEXX_BFB_TESTING TRUE CACHE BOOL "")

# Low optimization and no fma contractions, so that Fortran and C++ results can match
# bit-for-bit. -O1 instead of -O0, since unoptimized code (especially Kokkos) is much slower
# (same choice as ghci-gnu-bfb.cmake).
SET (ADD_Fortran_FLAGS "-fbacktrace -O1 -ffp-contract=off" CACHE STRING "")
SET (ADD_C_FLAGS       "-O1 -ffp-contract=off" CACHE STRING "")
SET (ADD_CXX_FLAGS     "-O1 -ffp-contract=off" CACHE STRING "")

include (${CMAKE_CURRENT_LIST_DIR}/darwin.cmake)
