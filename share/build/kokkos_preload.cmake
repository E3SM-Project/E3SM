# Preload script (to be used as `cmake -C kokkos_preload.cmake`) for the sharedlibs
# that build Kokkos (directly or through EKAT), to get compilers and Kokkos settings
# from the case's Macros.cmake.
#
# The caller must pass the standard cmake args (see get_standard_cmake_args in CIME),
# so that Macros.cmake can be processed just like it is in the model build.
#
# Macros.cmake uses regular variables, which are lost after a preload script is
# done. Here we forward to the cache what the Kokkos/EKAT builds need:
#  - the C/C++ compilers (set by Macros.cmake based on MPILIB)
#  - all the Kokkos_* variables (Kokkos_ARCH_*, Kokkos_ENABLE_*, Kokkos_CXX_STANDARD, ...)
#  - any variable named KOKKOS_BUILD_<NAME> becomes <NAME> (e.g., CMAKE_CXX_FLAGS)
# Note: we use non-FORCE sets, so that -D on the command line takes precedence.

include(${CASEROOT}/Macros.cmake)

set(CMAKE_C_COMPILER   "${CMAKE_C_COMPILER}"   CACHE STRING "The C compiler")
set(CMAKE_CXX_COMPILER "${CMAKE_CXX_COMPILER}" CACHE STRING "The CXX compiler")

get_cmake_property(_ALL_VARS VARIABLES)
foreach (_VAR IN LISTS _ALL_VARS)
  if (_VAR MATCHES "^Kokkos_(ARCH|ENABLE)_")
    set(${_VAR} "${${_VAR}}" CACHE BOOL "")
  elseif (_VAR MATCHES "^Kokkos_")
    set(${_VAR} "${${_VAR}}" CACHE STRING "")
  elseif (_VAR MATCHES "^KOKKOS_BUILD_(.+)$")
    set(${CMAKE_MATCH_1} "${${_VAR}}" CACHE STRING "")
  endif()
endforeach()
