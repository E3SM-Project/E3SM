# Homme system tests: theta-l semi-Lagrangian tracer transport tests.
# See test/reg_test/README for how tests are declared, and cmake/HommeTesting.cmake for the functions' docs.

if (NOT HOMME_ENABLE_COMPOSE)
  return()
endif()

homme_add_system_test (thetah-sl-test11conv-r1t2-cdr20
  EXEC          theta-l-nlev30
  RANKS         16
  NAMELISTS     namelists/thetah-sl-test11conv-r1t2-cdr20.nl
  OUTPUTS       dcmip2012_test1_3a_conv1.nc)

homme_add_f90_cxx_system_tests (thetah-sl-test11conv-r0t1-cdr30-rrm F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev30
  RANKS         16
  MAX_RANKS     16
  NAMELISTS     namelists/thetah-sl-test11conv-r0t1-cdr30-rrm.nl
  MESH_FILES    ${HOMME_TEST_DATA_DIR}/mesh_files/mountain_10_x2.g
  OUTPUTS       dcmip2012_test1_3a_conv1.nc)

# QLT vertical_levels not yet supported on GPU (compose_cedr_qlt.cpp:182)
set (cxx_unless_gpu CXX)
if (Kokkos_ENABLE_CUDA OR Kokkos_ENABLE_HIP)
  set (cxx_unless_gpu)
endif()
homme_add_f90_cxx_system_tests (thetah-sl-dcmip16_test1pg2 F90 ${cxx_unless_gpu} CXX_VS_F90
  EXEC          theta-l-nlev30
  RANKS         16
  NAMELISTS     namelists/thetah-sl-dcmip16_test1pg2.nl
  VCOORD_FILES  ${HOMME_TEST_DATA_DIR}/vcoord/*30*
  OUTPUTS       dcmip2016_test1_pg21.nc)

# These also check the error norms printed at the end of the run
homme_add_f90_cxx_system_tests (thetah-sl-testconv-3e F90 CXX
  EXEC          theta-l-nlev30
  RANKS         16
  MAX_RANKS     800
  NAMELISTS     namelists/thetah-sl-testconv-3e.nl
  OUTPUTS       dcmip2012_test1_3e_conv1.nc)
homme_add_error_norms_test (thetah-sl-testconv-3e test1_conv thetah-sl-testconv-3e.log "9.1e-2,1.1e-1,4.0e-2,8.1e-2")
homme_add_error_norms_test (thetah-sl-testconv-3e-kokkos test1_conv thetah-sl-testconv-3e-kokkos.log "9.1e-2,1.1e-1,4.0e-2,8.1e-2")

homme_add_f90_cxx_system_tests (planar-transport-a-etm F90 CXX
  EXEC          theta-l-nlev128-native
  RANKS         16
  MAX_RANKS     160
  NAMELISTS     namelists/planar-transport-a-etm.nl
  OUTPUTS       planar_transport_a1.nc)
homme_add_error_norms_test (planar-transport-a-etm planar_conv planar-transport-a-etm.log "3.9e-3,3.9e-3,4.1e-3")
homme_add_error_norms_test (planar-transport-a-etm-kokkos planar_conv planar-transport-a-etm-kokkos.log "3.9e-3,3.9e-3,4.1e-3")
