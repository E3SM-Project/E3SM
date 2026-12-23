
# Set up a file to hold a list of all of the  tests
SET (HOMME_TEST_LIST ${CMAKE_BINARY_DIR}/tests/test_list.sh)
FILE (WRITE ${HOMME_TEST_LIST} "${POUND}!/bin/bash\n")
FILE (APPEND ${HOMME_TEST_LIST} "${POUND} A list of all of the HOMME tests\n")
FILE (APPEND ${HOMME_TEST_LIST} "\n")
SET (NUM_TEST_FILES 0)

SET(Homme_Build_DIR ${CMAKE_BINARY_DIR})
SET(Homme_Results_DIR ${CMAKE_SOURCE_DIR}/test/reg_test/results)

# Want this to be resetable...
IF (DEFINED HOMME_BASELINE_DIR)
  # Need to check that the files are there...
  SET(Homme_Baseline_DIR ${HOMME_BASELINE_DIR}/tests/baseline)
ELSE ()
  SET(Homme_Baseline_DIR ${CMAKE_BINARY_DIR}/tests/baseline)
ENDIF ()

MESSAGE(STATUS "Setting HOMME_BASELINE_DIR as ${Homme_Baseline_DIR}")

# Allow to skip the comparison of the tests' output against baselines (e.g., if we only care about
# comparisons within the same build, like f90 vs cxx)
OPTION(HOMME_SKIP_BASELINE_COMPARE "Skip the comparison against baseline results in the tests" OFF)
# CMake accepts many spellings of a boolean (1, YES, true, ...), but the test scripts only know ON/OFF
IF (HOMME_SKIP_BASELINE_COMPARE)
  SET (HOMME_SKIP_BASELINE_COMPARE ON)
  MESSAGE(STATUS "HOMME_SKIP_BASELINE_COMPARE is ON: tests will not be compared against baselines")
ELSE ()
  SET (HOMME_SKIP_BASELINE_COMPARE OFF)
ENDIF ()

# The MPI launcher, the max number of ranks per test, and the tests time limit are set up in
# cmake/HommeTesting.cmake (included in the top-level CMakeLists.txt), which also defines the
# macros used below to create the tests.
# There is no support for queues: the tests must run inside an allocation.
# The test scripts get the launcher flags as space-separated strings
string (JOIN " " HOMME_MPIEXEC_PREFLAGS_STR ${HOMME_MPIEXEC_PREFLAGS_LIST})
string (JOIN " " HOMME_MPIEXEC_POSTFLAGS_STR ${HOMME_MPIEXEC_POSTFLAGS_LIST})

# The following scripts prepare and run the tests' run scripts.
CONFIGURE_FILE(${HOMME_SOURCE_DIR}/test/reg_test/run_tests/createRunScripts.sh 
               ${CMAKE_BINARY_DIR}/tests/createRunScripts.sh @ONLY)
CONFIGURE_FILE(${HOMME_SOURCE_DIR}/test/reg_test/run_tests/submit_tests.sh
               ${CMAKE_BINARY_DIR}/tests/submit_tests.sh @ONLY)
CONFIGURE_FILE(${HOMME_SOURCE_DIR}/test/reg_test/run_tests/diff_output.sh
               ${CMAKE_BINARY_DIR}/tests/diff_output.sh @ONLY)
CONFIGURE_FILE(${HOMME_SOURCE_DIR}/test/reg_test/run_tests/cmake_variables.sh
               ${CMAKE_BINARY_DIR}/tests/cmake_variables.sh @ONLY)
CONFIGURE_FILE(${HOMME_SOURCE_DIR}/test/reg_test/run_tests/check_baseline.sh
               ${CMAKE_BINARY_DIR}/tests/check_baseline.sh @ONLY)

CONFIGURE_FILE(${HOMME_SOURCE_DIR}/test/reg_test/run_tests/testing-utils.sh
               ${CMAKE_BINARY_DIR}/tests/testing-utils.sh COPYONLY)


# create list of all executables needed by tests
ADD_CUSTOM_TARGET(test-execs)

ADD_CUSTOM_TARGET(check 
                  COMMAND ${CMAKE_CTEST_COMMAND} "--output-on-failure")

if(NOT BUILD_HOMME_WITHOUT_PIOLIBRARY)
# Force cprnc to be built when make check is run
ADD_DEPENDENCIES(check cprnc)
# Same for test-execs, since the tests need cprnc (a no-op if cprnc is a prebuilt binary, found via CPRNC_DIR)
ADD_DEPENDENCIES(test-execs cprnc)
endif()


# Create a target for making the reference data
ADD_CUSTOM_TARGET(baseline
         COMMAND ${CMAKE_BINARY_DIR}/tests/submit_tests.sh "baseline")

# Create a target for making the reference data
ADD_TEST(verifyBaselineResults ${CMAKE_BINARY_DIR}/tests/check_baseline.sh)
# looks like a target(check) cant depend on a test(verifyBaselineResults)
#ADD_DEPENDENCIES(check verifyBaselineResults)

# Add the test exec subdirs for the sweqx executable
IF(${BUILD_HOMME_SWEQX})
  ADD_SUBDIRECTORY(swtcA)
  ADD_SUBDIRECTORY(swtcB)
  ADD_SUBDIRECTORY(swtcC)
ENDIF()


# Add the test exec subdirs for the preqx executable
IF(${BUILD_HOMME_PREQX})
  ADD_SUBDIRECTORY(baroC)
  ADD_SUBDIRECTORY(baroCam)
  ADD_SUBDIRECTORY(preqx-nlev10-native)
  ADD_SUBDIRECTORY(preqx-nlev20-interp)
  ADD_SUBDIRECTORY(preqx-nlev20-native)
  ADD_SUBDIRECTORY(preqx-nlev30-interp)
  ADD_SUBDIRECTORY(preqx-nlev30-native)
  ADD_SUBDIRECTORY(preqx-nlev40-interp)
  ADD_SUBDIRECTORY(preqx-nlev60-interp)
  ADD_SUBDIRECTORY(preqx-nlev60-native)
#  ADD_SUBDIRECTORY(preqx-nlev100-native)
#  ADD_SUBDIRECTORY(preqx-nlev140-native)
#  ADD_SUBDIRECTORY(preqx-nlev200-native)
ENDIF()

# Add the test exec subdirs for the prim executable
IF(BUILD_HOMME_TOOL)
  ADD_SUBDIRECTORY(tool-nlev26)
ENDIF()

IF(${BUILD_HOMME_THETA})
  ADD_SUBDIRECTORY(theta-l-nlev20)
  ADD_SUBDIRECTORY(theta-l-nlev30)
  ADD_SUBDIRECTORY(theta-l-nlev40)
  ADD_SUBDIRECTORY(theta-l-nlev60)
  ADD_SUBDIRECTORY(theta-l-nlev10-native)
  ADD_SUBDIRECTORY(theta-l-nlev20-native)
#  ADD_SUBDIRECTORY(theta-l-nlev60-native)
#  ADD_SUBDIRECTORY(theta-l-nlev30-native)
#  ADD_SUBDIRECTORY(theta-l-nlev64-native)
#  ADD_SUBDIRECTORY(theta-l-nlev100-native)
  ADD_SUBDIRECTORY(theta-l-nlev128-native)
#  ADD_SUBDIRECTORY(theta-l-nlev140-native)
#  ADD_SUBDIRECTORY(theta-l-nlev150-native)
#  ADD_SUBDIRECTORY(theta-l-nlev200-native)
#  ADD_SUBDIRECTORY(theta-l-nlev256-native)
#  ADD_SUBDIRECTORY(theta-l-nlev300-native)
  # Special test for -DHOMME_WITHOUT_PIOLIBRARY.
  ADD_SUBDIRECTORY(stt)
ENDIF()

IF (${BUILD_HOMME_THETA_KOKKOS})
  ADD_SUBDIRECTORY(theta-l-nlev30-kokkos)
  ADD_SUBDIRECTORY(theta-l-nlev72-kokkos)

  ADD_SUBDIRECTORY(theta-nlev128-kokkos)

  # For doubly periodic tests.
  ADD_SUBDIRECTORY(theta-l-nlev20-native-kokkos)
  ADD_SUBDIRECTORY(theta-l-nlev10-native-kokkos)
  ADD_SUBDIRECTORY(theta-l-nlev128-native-kokkos)

  # This one we build it only if both theta and theta_kokkos are requested,
  # since it's just needed for perf/correctness comparisons
  IF (BUILD_HOMME_THETA)
    ADD_SUBDIRECTORY(theta-nlev128)
  ENDIF()

ENDIF()

IF (${BUILD_HOMME_PREQX_KOKKOS})
  ADD_SUBDIRECTORY(preqx-nlev26-kokkos)
  ADD_SUBDIRECTORY(preqx-nlev72-kokkos)
  IF (HOMMEXX_BFB_TESTING)
    ADD_SUBDIRECTORY(preqx-nlev26)
    ADD_SUBDIRECTORY(preqx-nlev72)
  ENDIF ()
    # For doubly periodic tests.
    ADD_SUBDIRECTORY(preqx-nlev10-native-kokkos)
ENDIF ()

# The rest of this file builds the unit tests executables, and creates the tests
if (NOT HOMME_ENABLE_TESTING)
  return()
endif()

# Unit tests executables (they can only be used for testing)
IF (${BUILD_HOMME_THETA_KOKKOS})
  ADD_SUBDIRECTORY(thetal_kokkos_ut)
ENDIF()
# Test some stuff in the shared folder
ADD_SUBDIRECTORY (share_kokkos_ut)
IF (${BUILD_HOMME_PREQX_KOKKOS} AND HOMMEXX_BFB_TESTING)
  ADD_SUBDIRECTORY(preqx_kokkos_ut)
ENDIF ()

# Read the test-list.cmake file to get the HOMME_TESTS list
INCLUDE(${HOMME_SOURCE_DIR}/test/reg_test/run_tests/test-list.cmake)
# Need a properly scoped variable to store the test directories for the
#  replaceBaselineResults target
SET(TEST_DIR_LIST "")
createTests(HOMME_TESTS)

IF (BUILD_HOMME_PREQX_KOKKOS)
  MESSAGE("-- Generating preqx tests no more intensive than profile ${HOMME_TESTING_PROFILE}.\n"
    "   Example ctest lines:\n"
    "     ctest -LE \"nightly\": All tests except nightly.\n"
    "     ctest -L \"dev|unit\": Tests label dev or unit.")
  make_profiles_up_to(${HOMME_TESTING_PROFILE} profiles)
  FOREACH (p ${profiles})
    MESSAGE("-- For profile ${p}:")
    createTestsWithProfile(HOMME_PREQX_TESTS_WITH_PROFILE ${p})
    CREATE_CXX_VS_F90_TESTS_WITH_PROFILE(PREQX_COMPARE_F_C_TEST ${p})
  ENDFOREACH ()
ENDIF()
IF (BUILD_HOMME_THETA_KOKKOS)
  MESSAGE("-- Generating theta tests no more intensive than profile ${HOMME_TESTING_PROFILE}.\n"
    "   Example ctest lines:\n"
    "     ctest -LE \"nightly\": All tests except nightly.\n"
    "     ctest -L \"dev|unit\": Tests label dev or unit.")
  make_profiles_up_to(${HOMME_TESTING_PROFILE} profiles)
  FOREACH (p ${profiles})
    MESSAGE("-- For profile ${p}:")
    createTestsWithProfile(HOMME_THETA_TESTS_WITH_PROFILE ${p})
    CREATE_CXX_VS_F90_TESTS_WITH_PROFILE(THETA_COMPARE_F_C_TEST ${p})
  ENDFOREACH ()
ENDIF()

# End the file with the total number of test files
FILE (APPEND ${HOMME_TEST_LIST} "\n")
FILE (APPEND ${HOMME_TEST_LIST} "NUM_TEST_FILES=${NUM_TEST_FILES}\n")

# Create a target for making the reference data
ADD_CUSTOM_TARGET(replaceBaselineResults)
FOREACH(TEST_DIR ${TEST_DIR_LIST})
  GET_FILENAME_COMPONENT(TEST_BASE_NAME ${TEST_DIR} NAME)
  ADD_CUSTOM_COMMAND(TARGET replaceBaselineResults PRE_BUILD
           COMMAND ${CMAKE_COMMAND} -E copy_directory 
           ${TEST_DIR} ${Homme_Baseline_DIR}/${TEST_BASE_NAME})
  ADD_CUSTOM_COMMAND(TARGET replaceBaselineResults PRE_BUILD
           COMMAND ${CMAKE_COMMAND} -E echo 
           "Copying test results ${TEST_DIR} to baseline directory ${Homme_Baseline_DIR}/${TEST_BASE_NAME}")
ENDFOREACH()

# Now create run scripts
# To monitor the process, disable RESULT OUTPUT ERROR lines below
# and add -x to the 1st line in createRunScripts
EXECUTE_PROCESS(
  COMMAND ${CMAKE_BINARY_DIR}/tests/createRunScripts.sh "all"
  RESULT_VARIABLE CREATE_RUNS_RESULT
  OUTPUT_VARIABLE CREATE_RUNS_OUTPUT
  ERROR_VARIABLE CREATE_RUNS_ERROR)



IF (NOT ${CREATE_RUNS_RESULT} EQUAL 0) 
  MESSAGE(FATAL_ERROR "The script \"createRunScripts.sh all\" has failed with error
                        ${CREATE_RUNS_RESULT}\n"
          "OUTPUT: \n ${CREATE_RUNS_OUTPUT}\n"
          "ERROR: \n ${CREATE_RUNS_ERROR}")
ENDIF ()

EXECUTE_PROCESS(
  COMMAND ${CMAKE_BINARY_DIR}/tests/createRunScripts.sh "baseline"
  RESULT_VARIABLE CREATE_RUNS_RESULT
  OUTPUT_VARIABLE CREATE_RUNS_OUTPUT
  ERROR_VARIABLE CREATE_RUNS_ERROR)

IF (NOT ${CREATE_RUNS_RESULT} EQUAL 0) 
  MESSAGE(FATAL_ERROR "The script \"createRunScripts.sh baseline\" has failed with error
                        ${CREATE_RUNS_RESULT}\n"
          "OUTPUT: \n ${CREATE_RUNS_OUTPUT}\n"
          "ERROR: \n ${CREATE_RUNS_ERROR}")

ENDIF ()

