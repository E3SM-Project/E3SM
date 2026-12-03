# Homme system tests: theta-l nonhydrostatic gravity waves (planar).
# See test/reg_test/README for how tests are declared, and cmake/HommeTesting.cmake for the functions' docs.

# TODO: also create the C++ hydrostatic tests in non-BFB builds, once the ForcingFunctor buffers are sized
#       correctly: with qsize=0 and 2+ threads, the hydrostatic kokkos runs overflow the functor buffers,
#       and crash at finalize (e.g., on the ghci intel runner).
set (cxx_if_bfb)
if (HOMMEXX_BFB_TESTING)
  set (cxx_if_bfb CXX)
endif()
homme_add_f90_cxx_system_tests (thetah-nhgw F90 ${cxx_if_bfb} CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetah-nhgw.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)

homme_add_f90_cxx_system_tests (thetanh-nhgw F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetanh-nhgw.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)

homme_add_f90_cxx_system_tests (thetah-nhgw-slice F90 ${cxx_if_bfb} CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetah-nhgw-slice.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)

homme_add_f90_cxx_system_tests (thetanh-nhgw-slice F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetanh-nhgw-slice.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)
