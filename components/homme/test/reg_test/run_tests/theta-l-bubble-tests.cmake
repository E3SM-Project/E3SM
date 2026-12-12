# Homme system tests: theta-l rising bubble tests (planar).
# See test/reg_test/README for how tests are declared, and cmake/HommeTesting.cmake for the functions' docs.

# F90 and C++ versions. In BFB builds, also check that they give the same answers
homme_add_f90_cxx_system_tests (thetanh-moist-bubble F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev20-native
  RANKS         4
  NAMELISTS     namelists/thetanh-moist-bubble.nl
  OUTPUTS       planar_rising_bubble1.nc)

homme_add_f90_cxx_system_tests (thetanh-dry-bubble F90 CXX CXX_VS_F90
  EXEC          theta-l-nlev20-native
  RANKS         4
  NAMELISTS     namelists/thetanh-dry-bubble.nl
  OUTPUTS       planar_rising_bubble1.nc)

# With semi-Lagrangian transport
if (HOMME_ENABLE_COMPOSE)
  homme_add_f90_cxx_system_tests (thetanh-moist-bubble-sl F90 CXX CXX_VS_F90
    EXEC          theta-l-nlev20-native
    RANKS         16
    NAMELISTS     namelists/thetanh-moist-bubble-sl.nl
    OUTPUTS       planar_rising_bubble1.nc)

  homme_add_f90_cxx_system_tests (thetanh-moist-bubble-sl-pg2 F90 CXX CXX_VS_F90
    EXEC          theta-l-nlev20-native
    RANKS         16
    NAMELISTS     namelists/thetanh-moist-bubble-sl-pg2.nl
    OUTPUTS       planar_rising_bubble_pg21.nc)
endif()
