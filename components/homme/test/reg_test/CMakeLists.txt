# Homme system tests: tests that run a Homme executable (from test_execs) with some namelists,
# and check the outputs (against baselines, against the F90/C++ counterpart, ...).
#
# The tests are declared in run_tests/<group>-tests.cmake (one file per model or group of test
# cases), via the functions in cmake/HommeTesting.cmake. Their namelists are in namelists/.
# The tests run in <build-dir>/tests/<test-name>. See README for more details.

# Input files shared by the tests (vertical coordinates, meshes)
set (HOMME_TEST_DATA_DIR ${HOMME_SOURCE_DIR}/test)

# The testing profiles to use for the tests created for each profile (see homme_set_profile_params)
homme_get_profiles_up_to (${HOMME_TESTING_PROFILE} HOMME_TESTING_PROFILES)

# Note: relative paths in the tests declarations are relative to this folder
include (run_tests/sweqx-tests.cmake)
include (run_tests/preqx-tests.cmake)
include (run_tests/theta-l-baroclinic-tests.cmake)
include (run_tests/theta-l-held-suarez-tests.cmake)
include (run_tests/theta-l-dcmip2012-tests.cmake)
include (run_tests/theta-l-nhgw-tests.cmake)
include (run_tests/theta-l-bubble-tests.cmake)
include (run_tests/theta-l-transport-tests.cmake)
include (run_tests/tool-tests.cmake)
