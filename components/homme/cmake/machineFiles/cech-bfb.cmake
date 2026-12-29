# CMake initial cache file for cech (NVIDIA GB200 Grace-Blackwell) for BFB testing
#
# NOTE: BFB-specific cache variables must be set BEFORE including cech.cmake
# (the first value set in the cache wins). Compiler-specific BFB flags for GNU
# and NVHPC are selected inside cech.cmake based on HOMMEXX_BFB_TESTING.
SET (HOMMEXX_BFB_TESTING TRUE CACHE BOOL "")
SET (OPT_FLAGS "-O0" CACHE STRING "")

INCLUDE ("${CMAKE_CURRENT_LIST_DIR}/cech.cmake")
