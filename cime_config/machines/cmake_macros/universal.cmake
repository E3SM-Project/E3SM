# Default guess at the Kokkos settings used when building Kokkos/EKAT.
# Any variable named Kokkos_ENABLE_XYZ or Kokkos_ARCH_XYZ is passed to the
# Kokkos/EKAT builds as a cache variable. Anything else that those builds
# need (e.g., CMAKE_CXX_FLAGS) can be set as KOKKOS_BUILD_<CMAKE_VAR_NAME>.
# Later macros can override these with another set().
# The compilers and CMAKE_INSTALL_PREFIX are handled automatically by CIME.
set(Kokkos_ENABLE_SERIAL On)
# Do not build deprecated Kokkos API, nor pre-instantiate Kokkos templates
set(Kokkos_ENABLE_DEPRECATED_CODE_4 OFF)
set(Kokkos_ENABLE_EXPLICIT_INSTANTIATION OFF)
if (compile_threaded)
  set(Kokkos_ENABLE_OPENMP On)
endif()

# Unless told otherwise, set has_contiguous to FALSE
set(HAS_F2008_CONTIGUOUS "FALSE")

# By default, link with CXX
set(E3SM_LINK_WITH_FORTRAN "FALSE")

# Do not use any automatic settings for these
set(CMAKE_Fortran_FLAGS "")
set(CMAKE_Fortran_FLAGS_DEBUG "")
set(CMAKE_Fortran_FLAGS_RELEASE "")
set(CMAKE_C_FLAGS "")
set(CMAKE_C_FLAGS_DEBUG "")
set(CMAKE_C_FLAGS_RELEASE "")
set(CMAKE_CXX_FLAGS "")
set(CMAKE_CXX_FLAGS_DEBUG "")
set(CMAKE_CXX_FLAGS_RELEASE "")
set(CMAKE_Fortran_FORMAT_FIXED_FLAG "")
set(CMAKE_Fortran_FORMAT_FREE_FLAG "")


