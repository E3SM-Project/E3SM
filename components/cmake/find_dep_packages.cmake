# This file is for finding pacakges needed by E3SM. It should be included
# from the main CMakeLists.txt file.
#
# Finding the correct packages will likely depend on the ${Package}_ROOT
# environment variable being set by config_machines.xml for your machine. Note
# that is environment var is case sensitive.

# Machine env vars should follow the following pattern:
#   <env name="Package_ROOT">$SHELL{if [ -z "$Package_ROOT" ]; then echo /default/install/location; else echo "$Package_ROOT"; fi}</env>
#
# This will allow users to easily specify a different location for all their cases by
# simply setting ${Package}_ROOT in their shell.

# If using albany or trilinos, we should already have kokkos
if (USE_ALBANY OR USE_TRILINOS)
  find_package(Trilinos REQUIRED)

  # When Albany becomes a nice cmake package, that finds its deps, you can
  # move this line above if (USE_TRILINOS), and turn that if in elseif.
  # Until then, we must find Albany *after* trilinos has been found
  if (USE_ALBANY)
    find_package(Albany REQUIRED)
  endif()

  # We will use the kokkos from Trilinos
  set(ENV{Kokkos_ROOT} $ENV{Trilinos_ROOT})
endif()

if (NOT DEFINED ENV{Ekat_ROOT})
  set(ENV{Ekat_ROOT} ${INSTALL_SHAREDPATH})
endif()

if (USE_KOKKOS)
  # We will get kokkos from EKAT unless Kokkos_ROOT is set.
  if (NOT DEFINED ENV{Kokkos_ROOT})
    # Kokkos will be built in the sharedlibs if Kokkos_ROOT is unset.
    set(ENV{Kokkos_ROOT} $ENV{Ekat_ROOT})
  endif()

  find_package(Ekat REQUIRED)

  # E3SM does not support Kokkos being compiled as a cmake language (CUDA/HIP sources are compiled as CXX)
  if (Kokkos_ENABLE_COMPILE_AS_CMAKE_LANGUAGE OR Kokkos_ENABLE_MULTIPLE_CMAKE_LANGUAGES)
    message (FATAL_ERROR "Kokkos_ENABLE_COMPILE_AS_CMAKE_LANGUAGE and Kokkos_ENABLE_MULTIPLE_CMAKE_LANGUAGES "
                         "must be OFF: E3SM only supports Kokkos' default compile mode.")
  endif()
endif()

if (USE_MOAB)
  find_package(MOAB REQUIRED)
endif()

if (USE_PETSC)
  find_package(PETSc REQUIRED)
endif()

if (NOT DEFINED ENV{SCORPIO_ROOT})
  set(ENV{SCORPIO_ROOT} ${INSTALL_SHAREDPATH})
endif()

#set(CMAKE_FIND_DEBUG_MODE TRUE)
if (NOT SCORPIO_FOUND)
  find_package(SCORPIO REQUIRED)
endif()
find_package(MCT REQUIRED)
find_package(CsmShare REQUIRED)

# Hack for unsupported blas vendors
if (NOT DEFINED ENV{SKIP_BLAS})
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
endif()
