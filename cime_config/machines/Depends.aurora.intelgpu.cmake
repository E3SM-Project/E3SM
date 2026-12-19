# Aggressive (non-BFB) optimization for the MPAS-seaice EVP velocity solver kernels
if (NOT DEBUG)
  list(APPEND SEAICE_EVP_FAST_FILES
    ${CMAKE_BINARY_DIR}/core_seaice/shared/mpas_seaice_velocity_solver.f90
    ${CMAKE_BINARY_DIR}/core_seaice/shared/mpas_seaice_velocity_solver_variational.f90
    ${CMAKE_BINARY_DIR}/core_seaice/shared/mpas_seaice_velocity_solver_constitutive_relation.f90
  )
  foreach(ITEM IN LISTS SEAICE_EVP_FAST_FILES)
    e3sm_add_flags("${ITEM}" "-O3 -xSAPPHIRERAPIDS -fp-model=fast -fimf-precision=medium")
  endforeach()
endif()
