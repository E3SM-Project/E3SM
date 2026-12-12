# Homme system tests: theta-l nonhydrostatic gravity waves (planar).
# See test/reg_test/README for how tests are declared, and cmake/HommeTesting.cmake for the functions' docs.

homme_add_f90_cxx_system_tests (thetah-nhgw F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetah-nhgw.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)

homme_add_f90_cxx_system_tests (thetanh-nhgw F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetanh-nhgw.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)

homme_add_f90_cxx_system_tests (thetah-nhgw-slice F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetah-nhgw-slice.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)

homme_add_f90_cxx_system_tests (thetanh-nhgw-slice F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev10-native
  RANKS         4
  NAMELISTS     namelists/thetanh-nhgw-slice.nl
  OUTPUTS       planar_nonhydro_gravity_wave1.nc)
