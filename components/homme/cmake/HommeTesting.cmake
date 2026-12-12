# Utilities to create Homme's ctest tests.
#
# Including this file also sets up the variables used by all the tests (MPI launcher, ...).
# It is included in the top-level CMakeLists.txt, if testing is enabled (HOMME_ENABLE_TESTING=ON).

# Set up the variables used by all the tests (this code runs when the file is included)

##############################################
#          Removed testing variables         #
##############################################
# Variables that older (e.g., user-provided) machine files may still set. Error out if they are
# set at all (even to an empty or false value), rather than silently ignoring them.
# NOTE: the CMakeCache.txt of a build dir configured before these variables were removed may
#       also contain them (e.g., USE_QUEUING and USE_MPIEXEC had default values).
set (_homme_removed_var_hint "Remove it from the machine file, or, if it comes from the CMakeCache.txt of an old build, use a new build dir.")
if (DEFINED USE_QUEUING)
  message (FATAL_ERROR "Error! USE_QUEUING is no longer supported: tests cannot be submitted to a queue, "
                       "and must run inside an allocation. ${_homme_removed_var_hint}")
endif()
if (DEFINED USE_MPIEXEC)
  message (FATAL_ERROR "Error! USE_MPIEXEC is no longer supported. Use MPIEXEC_EXECUTABLE instead. ${_homme_removed_var_hint}")
endif()
if (DEFINED USE_MPI_OPTIONS)
  message (FATAL_ERROR "Error! USE_MPI_OPTIONS is no longer supported. Use MPIEXEC_PREFLAGS instead. ${_homme_removed_var_hint}")
endif()
if (DEFINED USE_MPI_RUN_SCRIPT)
  message (FATAL_ERROR "Error! USE_MPI_RUN_SCRIPT is no longer supported. Use MPIEXEC_EXECUTABLE and MPIEXEC_PREFLAGS instead. ${_homme_removed_var_hint}")
endif()

##############################################
#               MPI launcher                 #
##############################################
# Tests are launched with
#   ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} <nranks> ${MPIEXEC_PREFLAGS} <exe> ${MPIEXEC_POSTFLAGS}
# The MPIEXEC_XYZ names are the standard ones used by CMake's FindMPI module, which also
# tries to set some defaults for them.
# NOTE: the tests must run inside an allocation. There is no support for submitting jobs to a queue.
if (NOT MPIEXEC_EXECUTABLE)
  # Not set by the user, and FindMPI (if called) could not find it either
  set (MPIEXEC_EXECUTABLE "mpiexec" CACHE FILEPATH "Executable for running MPI programs" FORCE)
endif()
set (MPIEXEC_NUMPROC_FLAG "-n" CACHE STRING "Flag used by MPIEXEC_EXECUTABLE to specify the number of ranks")
set (MPIEXEC_PREFLAGS     "" CACHE STRING "Flags for MPIEXEC_EXECUTABLE, before the executable")
set (MPIEXEC_POSTFLAGS    "" CACHE STRING "Flags for MPIEXEC_EXECUTABLE, after the executable")
# MPIEXEC_PREFLAGS/POSTFLAGS can be CMake lists (as in FindMPI, e.g. "--bind-to;core") or
# space-separated strings (as in our machine files, e.g. "-K --cpu-bind=cores"), or a mix of the two.
# Turn them into lists of arguments: replace the list separators with spaces, then split as a unix
# command line (so that quotes can be used for arguments containing spaces).
string (REPLACE ";" " " _homme_flags "${MPIEXEC_PREFLAGS}")
separate_arguments (HOMME_MPIEXEC_PREFLAGS_LIST UNIX_COMMAND "${_homme_flags}")
string (REPLACE ";" " " _homme_flags "${MPIEXEC_POSTFLAGS}")
separate_arguments (HOMME_MPIEXEC_POSTFLAGS_LIST UNIX_COMMAND "${_homme_flags}")
message (STATUS "Homme tests MPI launcher: ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} <N> ${MPIEXEC_PREFLAGS} <exe> ${MPIEXEC_POSTFLAGS}")

##############################################
#             Max ranks per test             #
##############################################
if (USE_NUM_PROCS)
  # USE_NUM_PROCS is the number of ranks CIME has allocated (e.g. from a
  # _P96 test option). Treat it as the cap: each test uses as many ranks
  # as it needs, but no more than USE_NUM_PROCS.
  set (HOMME_TESTS_MAX_RANKS ${USE_NUM_PROCS})
  message (STATUS "Homme tests max ranks (from USE_NUM_PROCS): ${USE_NUM_PROCS}")
else ()
  # The default of 24 matches a typical CIME _P24 test layout
  set (HOMME_TESTING_MAX_PROCS 24 CACHE STRING "Maximum MPI ranks per test when USE_NUM_PROCS is not set")
  set (HOMME_TESTS_MAX_RANKS ${HOMME_TESTING_MAX_PROCS})
  message (STATUS "Homme tests max ranks (HOMME_TESTING_MAX_PROCS): ${HOMME_TESTING_MAX_PROCS}")
endif ()

# Per-test time limit (seconds). 0 means no limit.
set (HOMME_TESTING_TIMELIMIT 1800 CACHE STRING "Time limit (in seconds) of each Homme system test (0 = no limit)")

##############################################
#        Old (bash-based) test runner        #
##############################################
# The macros below create, for each test, the bash run scripts used by test_execs/CMakeLists.txt

macro (copyDirFiles testDir)
  # Namelists can use HOMME_TEST_QVARS in output_varnames, to output all the tracers (Homme
  # can output up to 5 tracers), e.g.: output_varnames1 = 'ps','T'${HOMME_TEST_QVARS}
  SET (HOMME_TEST_QVARS)
  IF (HOMME_TEST_QSIZE)
    FOREACH (iq RANGE 1 5)
      IF (iq GREATER HOMME_TEST_QSIZE)
        BREAK()
      ELSEIF (iq EQUAL 1)
        STRING (APPEND HOMME_TEST_QVARS ",'Q'")
      ELSE ()
        STRING (APPEND HOMME_TEST_QVARS ",'Q${iq}'")
      ENDIF ()
    ENDFOREACH ()
  ENDIF ()
  # Copy all of the files into the binary dir
  FOREACH (singleFile ${NAMELIST_FILES})
    # Some namelist contain cmake variable, to generate
    # multiple testcases with different ne or ndays,
    # so use CONFIGURE_FILE, to replace variables with values
    GET_FILENAME_COMPONENT(fileName ${singleFile} NAME)
    CONFIGURE_FILE(${singleFile} ${testDir}/${fileName})
  ENDFOREACH ()
  FOREACH (singleFile ${VCOORD_FILES})
    FILE(COPY ${singleFile} DESTINATION ${testDir}/vcoord)
  ENDFOREACH ()
  FOREACH (singleFile ${MESH_FILES})
    FILE(COPY ${singleFile} DESTINATION ${testDir})
  ENDFOREACH ()
  FOREACH (singleFile ${NCL_FILES})
    FILE(COPY ${singleFile} DESTINATION ${testDir})
  ENDFOREACH ()
  FOREACH (singleFile ${MESH_FILES})
    FILE(COPY ${singleFile} DESTINATION ${testDir})
  ENDFOREACH ()




  # Need to create the movie directory for output
  EXECUTE_PROCESS(COMMAND mkdir -p ${testDir}/movies
    RESULT_VARIABLE Homme_result
    OUTPUT_VARIABLE Homme_output
    ERROR_VARIABLE Homme_error
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )

  # Need to create the restart directory for restart files
  EXECUTE_PROCESS(COMMAND mkdir -p ${testDir}/restart
    RESULT_VARIABLE Homme_result
    OUTPUT_VARIABLE Homme_output
    ERROR_VARIABLE Homme_error
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )

endmacro (copyDirFiles)

macro (setUpTestDir TEST_DIR)

  SET(TEST_DIR_LIST ${TEST_DIR_LIST} ${TEST_DIR})
  SET(THIS_BASELINE_TEST_DIR ${HOMME_BINARY_DIR}/tests/baseline/${TEST_NAME})

  copyDirFiles(${TEST_DIR})
  copyDirFiles(${THIS_BASELINE_TEST_DIR})

  # Create a template TEST.sh for a run script
  SET(THIS_TEST_SCRIPT ${TEST_DIR}/${TEST_NAME}.sh)

  FILE(WRITE  ${THIS_TEST_SCRIPT} "${POUND}!/bin/bash\n")
  FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND}===============================\n")
  FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND} Test script generated by CMake\n")
  FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND}===============================\n")
  FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND} Used for running ${TEST_NAME}\n")
  FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND}===============================\n")

  FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line
  IF ("${NUM_CPUS}" STREQUAL "")
    MESSAGE(FATAL_ERROR "In test ${TEST_NAME} NUM_CPUS not defined. Quitting")
  ENDIF ()
  # Adjust the number of ranks to the available ones (see homme_resolve_test_ranks)
  homme_resolve_test_ranks (NUM_CPUS ${NUM_CPUS} "${MAX_NUM_CPUS}" "${NAMELIST_FILES}")
  FILE(APPEND ${THIS_TEST_SCRIPT} "NUM_CPUS=${NUM_CPUS}\n") # new line
  FILE(APPEND ${THIS_TEST_SCRIPT} "EXEC=${EXEC_NAME}\n")


  FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line

  SET (TEST_INDEX 1)
  FOREACH (singleFile ${NAMELIST_FILES})
    GET_FILENAME_COMPONENT(fileName ${singleFile} NAME)
    FILE(APPEND ${THIS_TEST_SCRIPT} "TEST_${TEST_INDEX}=\"${CMAKE_CURRENT_BINARY_DIR}/${EXEC_NAME}/${EXEC_NAME} < ${fileName}\"\n")
    FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line
    MATH(EXPR TEST_INDEX "${TEST_INDEX} + 1")
  ENDFOREACH ()
  MATH(EXPR TEST_INDEX "${TEST_INDEX} - 1")
  FILE(APPEND ${THIS_TEST_SCRIPT} "NUM_TESTS=${TEST_INDEX}\n") # new line
  FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line

  # openMP runs

  IF (EXEC_NAME MATCHES "kokkos$")
    #not doing logic around omp_num_mpi...
    FILE(APPEND ${THIS_TEST_SCRIPT} "OMP_NUMBER_THREADS_KOKKOS=${OMP_NUM_THREADS}\n") # new line
  ENDIF()

  IF (NOT "${OMP_NAMELIST_FILES}" STREQUAL "")
    IF (${ENABLE_HORIZ_OPENMP})
      FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND}===============================\n")
      FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND} OpenMP Tests\n")
      FILE(APPEND ${THIS_TEST_SCRIPT} "${POUND}===============================\n")
      FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line
      MATH(EXPR OMP_MOD "${NUM_CPUS} % ${OMP_NUM_THREADS}")
      IF (NOT ${OMP_MOD} EQUAL 0)
      # MT: why is this a fatal error?  i'm just trying to build preqx and not run regression tests.
        MESSAGE(STATUS "In test ${TEST_NAME} NUM_CPUS not divisible by OMP_NUM_THREADS. Quitting.")
      ENDIF ()
      MATH(EXPR OMP_NUM_MPI "${NUM_CPUS} / ${OMP_NUM_THREADS}")
      FILE(APPEND ${THIS_TEST_SCRIPT} "OMP_NUM_MPI=${OMP_NUM_MPI}\n") # new line
      FILE(APPEND ${THIS_TEST_SCRIPT} "OMP_NUMBER_THREADS=${OMP_NUM_THREADS}\n") # new line
      FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line
      SET (TEST_INDEX 1)
      FOREACH (singleFile ${OMP_NAMELIST_FILES})
        FILE(APPEND ${THIS_TEST_SCRIPT} "OMP_TEST_${TEST_INDEX}=\"${CMAKE_CURRENT_BINARY_DIR}/${EXEC_NAME}/${EXEC_NAME} < ${singleFile}\"\n")
        FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line
        MATH(EXPR TEST_INDEX "${TEST_INDEX} + 1")
      ENDFOREACH ()
      MATH(EXPR TEST_INDEX "${TEST_INDEX} - 1")
      FILE(APPEND ${THIS_TEST_SCRIPT} "OMP_NUM_TESTS=${TEST_INDEX}\n") # new line
    ELSE ()
      MESSAGE(STATUS "  Not including OpenMP tests")
    ENDIF()
  ENDIF ()

  # Add this test to the list of tests
  MATH(EXPR NUM_TEST_FILES "${NUM_TEST_FILES} + 1")
  FILE (APPEND ${HOMME_TEST_LIST} "TEST_FILE_${NUM_TEST_FILES}=${THIS_TEST_SCRIPT}\n")

  FILE(APPEND ${THIS_TEST_SCRIPT} "\n") # new line

  # Deal with the Netcdf output files
  FILE(APPEND ${THIS_TEST_SCRIPT} "NC_OUTPUT_FILES=\"")
  FOREACH (singleFile ${NC_OUTPUT_FILES})
    FILE(APPEND ${THIS_TEST_SCRIPT} "${singleFile} ")
  ENDFOREACH ()
  # Add the OPENMP netcdf outpuf files
  IF (${ENABLE_HORIZ_OPENMP})
    FOREACH (singleFile ${OMP_NC_OUTPUT_FILES})
      FILE(APPEND ${THIS_TEST_SCRIPT} "${singleFile} ")
    ENDFOREACH ()
  ENDIF()
  FILE(APPEND ${THIS_TEST_SCRIPT} "\"\n")

  FILE(APPEND ${THIS_TEST_SCRIPT} "NC_OUTPUT_REF=\"")
  FOREACH (singleFile ${NC_OUTPUT_REF})
    FILE(APPEND ${THIS_TEST_SCRIPT} "${singleFile} ")
  ENDFOREACH ()
  FILE(APPEND ${THIS_TEST_SCRIPT} "\"\n")

  FILE(APPEND ${THIS_TEST_SCRIPT} "NC_OUTPUT_CHECKREF=\"")
  FOREACH (singleFile ${NC_OUTPUT_CHECKREF})
    FILE(APPEND ${THIS_TEST_SCRIPT} "${singleFile} ")
  ENDFOREACH ()
  FILE(APPEND ${THIS_TEST_SCRIPT} "\"\n")

  FILE(APPEND ${THIS_TEST_SCRIPT} "TESTCASE_REF_TOL=\"")
  FILE(APPEND ${THIS_TEST_SCRIPT} "${TESTCASE_REF_TOL}")
  FILE(APPEND ${THIS_TEST_SCRIPT} "\"\n")



endmacro (setUpTestDir)

# Compute the number of ranks for a test, given its requested number of ranks (nranks_in)
# and the max number of ranks it supports (max_ranks, can be empty):
#  - lower it to min(HOMME_TESTS_MAX_RANKS, max_ranks)
#  - raise it toward that cap if there is headroom: use the largest divisor of the number
#    of elements that is <= the cap (so that no rank gets 0 elements). The number of
#    elements is deduced from the namelists (ne, or ne_x/ne_y for planar grids).
function (homme_resolve_test_ranks out_var nranks_in max_ranks namelists)
  set (NUM_CPUS ${nranks_in})
  set (_HOMME_MAX_PROCS ${HOMME_TESTS_MAX_RANKS})
  if (max_ranks AND max_ranks LESS _HOMME_MAX_PROCS)
    set (_HOMME_MAX_PROCS ${max_ranks})
  endif ()
  if (NUM_CPUS GREATER _HOMME_MAX_PROCS)
    message (STATUS "Test ${TEST_NAME}: lowering NUM_CPUS from ${NUM_CPUS} to ${_HOMME_MAX_PROCS} (MAX_NUM_PROCS=${HOMME_TESTS_MAX_RANKS}, MAX_NUM_CPUS=${max_ranks})")
    set (NUM_CPUS ${_HOMME_MAX_PROCS})
  endif ()
  # Scan all namelists for ne/ne_x/ne_y, using the first file that contains a non-zero value
  # (a mesh-file namelist with "ne = 0" may sort ahead of the one with a non-zero ne).
  # Both hard-coded values (e.g. ne = 10) and ne = ${HOMME_TEST_NE} are handled.
  if (NUM_CPUS LESS _HOMME_MAX_PROCS AND namelists)
    set (_HOMME_TOTAL_ELEM 0)
    foreach (_HOMME_NL_FILE IN LISTS namelists)
      if (EXISTS "${_HOMME_NL_FILE}" AND _HOMME_TOTAL_ELEM EQUAL 0)
        file (READ "${_HOMME_NL_FILE}" _HOMME_NL_CONTENTS)
        if ("${_HOMME_NL_CONTENTS}" MATCHES "ne_x[ \t]*=[ \t]*([0-9]+)")
          # Planar
          set (_HOMME_NE_X "${CMAKE_MATCH_1}")
          if ("${_HOMME_NL_CONTENTS}" MATCHES "ne_y[ \t]*=[ \t]*([0-9]+)")
            set (_HOMME_NE_Y "${CMAKE_MATCH_1}")
          else ()
            # ne_y not found; assume square domain
            set (_HOMME_NE_Y "${_HOMME_NE_X}")
            message (STATUS "Test ${TEST_NAME}: ne_y not found in namelist; assuming ne_y = ne_x = ${_HOMME_NE_X} for MPI-count computation")
          endif ()
          math (EXPR _HOMME_TOTAL_ELEM "${_HOMME_NE_X} * ${_HOMME_NE_Y}")
        else ()
          # Cube-sphere. Skip ne = 0, which means the namelist uses a mesh file
          if ("${_HOMME_NL_CONTENTS}" MATCHES "[\n\t ]ne[ \t]*=[ \t]*([0-9]+)")
            set (_HOMME_NE_VAL "${CMAKE_MATCH_1}")
          elseif ("${_HOMME_NL_CONTENTS}" MATCHES "[\n\t ]ne[ \t]*=[ \t]*\\$\\{HOMME_TEST_NE\\}")
            set (_HOMME_NE_VAL "${HOMME_TEST_NE}")
          else ()
            set (_HOMME_NE_VAL "")
          endif ()
          if (_HOMME_NE_VAL)
            math (EXPR _HOMME_TOTAL_ELEM "6 * ${_HOMME_NE_VAL} * ${_HOMME_NE_VAL}")
          endif ()
        endif ()
      endif ()
    endforeach ()
    if (_HOMME_TOTAL_ELEM EQUAL 0)
      # Unknown grid size (e.g., RRM mesh file): keep the requested NUM_CPUS.
      message (STATUS "Test ${TEST_NAME}: keeping NUM_CPUS at ${NUM_CPUS} (total_elem unknown/mesh-file, max_procs=${_HOMME_MAX_PROCS})")
    elseif (_HOMME_TOTAL_ELEM GREATER_EQUAL _HOMME_MAX_PROCS)
      # Large grid: every rank gets >= 1 element
      message (STATUS "Test ${TEST_NAME}: raising NUM_CPUS from ${NUM_CPUS} to ${_HOMME_MAX_PROCS} (total_elem=${_HOMME_TOTAL_ELEM}, max_procs=${_HOMME_MAX_PROCS})")
      set (NUM_CPUS ${_HOMME_MAX_PROCS})
    else ()
      # Small grid: find the largest divisor of total_elem that is <= _HOMME_MAX_PROCS
      set (_HOMME_BEST_CPUS ${NUM_CPUS})
      set (_HOMME_CANDIDATE ${_HOMME_TOTAL_ELEM})
      while (_HOMME_CANDIDATE GREATER NUM_CPUS)
        math (EXPR _HOMME_REM "${_HOMME_TOTAL_ELEM} % ${_HOMME_CANDIDATE}")
        if (_HOMME_REM EQUAL 0)
          set (_HOMME_BEST_CPUS ${_HOMME_CANDIDATE})
          break ()
        endif ()
        math (EXPR _HOMME_CANDIDATE "${_HOMME_CANDIDATE} - 1")
      endwhile ()
      if (_HOMME_BEST_CPUS GREATER NUM_CPUS)
        message (STATUS "Test ${TEST_NAME}: raising NUM_CPUS from ${NUM_CPUS} to ${_HOMME_BEST_CPUS} (total_elem=${_HOMME_TOTAL_ELEM}, max_procs=${_HOMME_MAX_PROCS})")
        set (NUM_CPUS ${_HOMME_BEST_CPUS})
      endif ()
    endif ()
  endif ()
  set (${out_var} ${NUM_CPUS} PARENT_SCOPE)
endfunction()

###############################################################################
#  Support for the test description files in test/reg_test/run_tests/*.cmake  #
###############################################################################

# Macro to create the individual tests
macro(createTest testFile)

  SET (THIS_TEST_INPUT ${HOMME_SOURCE_DIR}/test/reg_test/run_tests/${testFile})

  resetTestVariables()

  SET(HOMME_ROOT ${HOMME_SOURCE_DIR})

  INCLUDE(${THIS_TEST_INPUT})

  IF (DEFINED PROFILE)
    set_homme_tests_parameters(${testFile} ${PROFILE})
    if ("${TEST_NAME}" MATCHES "theta-f")
      set (TEST_NAME "${TEST_NAME}-ne${HOMME_TEST_NE}-nu${HOMME_TEST_NU}-ndays${HOMME_TEST_NDAYS}")
    elseif ("${TEST_NAME}" MATCHES "preqx-nlev")
      set (TEST_NAME "${TEST_NAME}-ne${HOMME_TEST_NE}-ndays${HOMME_TEST_NDAYS}")
    endif()
  ENDIF ()

  FILE(GLOB NAMELIST_FILES ${NAMELIST_FILES})
  FILE(GLOB VCOORD_FILES ${VCOORD_FILES})
  FILE(GLOB NCL_FILES ${NCL_FILES})
  FILE(GLOB MESH_FILES ${MESH_FILES})
  FILE(GLOB OMP_NAMELIST_FILES ${OMP_NAMELIST_FILES})

  # Determine if the executable this tests depeds upon is built
  LIST(FIND EXEC_LIST ${EXEC_NAME} FIND_INDEX)

  IF (${FIND_INDEX} LESS 0)
    MESSAGE(STATUS "Not configuring test ${TEST_NAME} since it depends upon the executable ${EXEC_NAME}
                    which isn't built with this configuration")
  ELSE ()

    MESSAGE(STATUS "Adding test: ${TEST_NAME}, using exec ${EXEC_NAME}")

    OPTION(TEST_SUMMARY "Print out information about the tests" OFF)

    IF (${TEST_SUMMARY})
      printTestSummary()
    ENDIF()

    # Set up the directory
    SET(THIS_TEST_DIR ${HOMME_BINARY_DIR}/tests/${TEST_NAME})

    # Set up the test directory for both the baseline and the comparison tests
    setUpTestDir(${THIS_TEST_DIR})
    #setUpTestDir(${THIS_BASELINE_TEST_DIR})

    # The test (not the baseline) run script
    SET(THIS_TEST_RUN_SCRIPT "${THIS_TEST_DIR}/${TEST_NAME}-run.sh")

    SET(THIS_TEST "${TEST_NAME}")

    # The test runs and then diffs the output. This is handled by the submit_tests.sh script
    ADD_TEST(NAME ${THIS_TEST}
             COMMAND ${HOMME_BINARY_DIR}/tests/submit_tests.sh "${THIS_TEST_RUN_SCRIPT}" "${TEST_NAME}"
             DEPENDS ${EXEC_NAME})

    # Force cprnc to be built when the individual test is run
    SET_TESTS_PROPERTIES(${THIS_TEST} PROPERTIES DEPENDS cprnc)

    IF (DEFINED PROFILE)
      SET_TESTS_PROPERTIES(${THIS_TEST} PROPERTIES LABELS ${PROFILE})
    ENDIF()

    # Individual target to rerun and diff the tests
    SET(THIS_TEST_INDIV "test-${TEST_NAME}")

    ADD_CUSTOM_TARGET(${THIS_TEST_INDIV}
             COMMAND ${HOMME_BINARY_DIR}/tests/submit_tests.sh "${THIS_TEST_RUN_SCRIPT}" "${TEST_NAME}")

    ADD_DEPENDENCIES(${THIS_TEST_INDIV} ${EXEC_NAME})

    # test execs
    ADD_DEPENDENCIES(test-execs ${EXEC_NAME})

    # Check target
    ADD_DEPENDENCIES(check ${EXEC_NAME})

    # Baseline target
    ADD_DEPENDENCIES(baseline ${EXEC_NAME})

    # Force cprnc to be built when the individual test is run
    IF (TARGET cprnc)
      ADD_DEPENDENCIES(${THIS_TEST_INDIV} cprnc)
    ENDIF()

    # This helped in some builds on GPU, where the test hanged for a VERY long time
    IF (NOT "${TIMEOUT}" STREQUAL "")
      SET_TESTS_PROPERTIES(${THIS_TEST} PROPERTIES TIMEOUT ${TIMEOUT})
    ENDIF ()

    # Now make the Individual targets
    #ADD_CUSTOM_COMMAND(TARGET ${THIS_TEST_INDIV}
    #                   COMMENT "Running the HOMME regression test: ${THIS_TEST}"
    #                   POST_BUILD COMMAND ${CMAKE_CTEST_COMMAND} ARGS --output-on-failure -R ${THIS_TEST_INDIV}
    #                   WORKING_DIRECTORY ${HOMME_BINARY_DIR})

  ENDIF ()
endmacro(createTest)

function(check_transport_error_norms
    TEST_NAME TCEN_ERROR_ANCHOR TCEN_FILENAME TCEN_UPPER_BOUNDS)
  # Check prescribed-wind tracer transport test error-norm output, which is
  # available with some of these tests. This function encapsulates the setup
  # steps to add a check after a tracer transport test runs. See
  # TransportCheckErrorNorms.cmake.in for details.
  # This is called from the test file, before the test is created (see createTest). If the
  # executable of the test is not built, the test is not created, so don't create the check either.
  list(FIND EXEC_LIST "${EXEC_NAME}" TCEN_EXEC_INDEX)
  if (TCEN_EXEC_INDEX LESS 0)
    return()
  endif()
  configure_file(
    ${HOMME_SOURCE_DIR}/cmake/TransportCheckErrorNorms.cmake.in
    ${HOMME_BINARY_DIR}/tests/${TEST_NAME}/check.cmake
    @ONLY)
  add_test(
    NAME "${TEST_NAME}_l2err"
    COMMAND ${CMAKE_COMMAND} -P check.cmake
    WORKING_DIRECTORY ${HOMME_BINARY_DIR}/tests/${TEST_NAME})
  set_tests_properties(
    "${TEST_NAME}_l2err" PROPERTIES DEPENDS "${TEST_NAME}")
endfunction()

macro (createTests testList)
  FOREACH (test ${${testList}})
    createTest(${test})
  ENDFOREACH ()
endmacro (createTests)

macro(createTestsWithProfile testList testsProfile)
  SET (PROFILE ${testsProfile})
  FOREACH (test ${${testList}})
    createTest(${test})
  ENDFOREACH ()
  UNSET(PROFILE)
endmacro(createTestsWithProfile)

macro(resetTestVariables)
  # Reset the variables
  SET(TEST_NAME)
  SET(EXEC_NAME)
  SET(NAMELIST_FILES)
  SET(VCOORD_FILES)
  SET(MESH_FILES)
  SET(NCL_FILES)
  SET(MESH_FILES)
  SET(NC_OUTPUT_FILES)
  SET(OMP_NC_OUTPUT_FILES)
  SET(NC_OUTPUT_REF)
  SET(NC_OUTPUT_CHECKREF)
  SET(TESTCASE_REF_TOL)
  SET(NUM_CPUS)
  SET(MAX_NUM_CPUS)
  SET(OMP_NAMELIST_FILES)
  SET(OMP_NUM_THREADS)
endmacro(resetTestVariables)

macro(printTestSummary)
  MESSAGE(STATUS "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%")
  MESSAGE(STATUS "Summary of test ${TEST_NAME}")
  IF (NOT "${NAMELIST_FILES}" STREQUAL "")
    MESSAGE(STATUS "  namelist_files=")
    FOREACH (singleFile ${NAMELIST_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${VCOORD_FILES}" STREQUAL "")
    MESSAGE(STATUS "  vcoord_files=")
    FOREACH (singleFile ${VCOORD_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${MESH_FILES}" STREQUAL "")
    MESSAGE(STATUS "  mesh_files=")
    FOREACH (singleFile ${MESH_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${NCL_FILES}" STREQUAL "")
    MESSAGE(STATUS "  ncl_files=")
    FOREACH (singleFile ${NCL_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${NC_OUTPUT_FILES}" STREQUAL "")
    MESSAGE(STATUS "  nc_output_files=")
    FOREACH (singleFile ${NC_OUTPUT_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${NC_OUTPUT_REF}" STREQUAL "")
    MESSAGE(STATUS "  nc_output_files=")
    FOREACH (singleFile ${NC_OUTPUT_REF})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${NC_OUTPUT_CHECKREF}" STREQUAL "")
    MESSAGE(STATUS "  nc_output_files=")
    FOREACH (singleFile ${NC_OUTPUT_CHECKREF})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${TESTCASE_REF_TOL}" STREQUAL "")
    MESSAGE(STATUS "  testcase_ref_tol=")
    MESSAGE(STATUS "  ${TESTCASE_REF_TOL}")
  ENDIF ()
  IF (NOT "${MESH_FILES}" STREQUAL "")
    MESSAGE(STATUS "  mesh_files=")
    FOREACH (singleFile ${MESH_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${OMP_NAMELIST_FILES}" STREQUAL "")
    MESSAGE(STATUS "  omp_namelist_files=")
    FOREACH (singleFile ${OMP_NAMELIST_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()
  IF (NOT "${OMP_NC_OUTPUT_FILES}" STREQUAL "")
    MESSAGE(STATUS "  omp_nc_output_files=")
    FOREACH (singleFile ${OMP_NC_OUTPUT_FILES})
      MESSAGE(STATUS "    ${singleFile}")
    ENDFOREACH ()
  ENDIF ()

endmacro(printTestSummary)

macro (set_homme_tests_parameters testFile profile)
#example on how to customize tests lengths
#  if ("${testFile}" MATCHES ".*-moist.*")

#theta tests for kokkos targets
#HV scaled at 3.0 rate: 
#ne30 1e15, ne2 3.4e18, ne4 4.2e17
#ne6 1.25e17, ne13 1.23e16, ne1024 2.5e10
  if ("${testFile}" MATCHES "theta-f")
    if ("${profile}" STREQUAL "dev")
      set (HOMME_TEST_NE 2)
      set (HOMME_TEST_NDAYS 1)
      set (HOMME_TEST_NU 3.4e18)
    elseif ("${profile}" STREQUAL "short")
      set (HOMME_TEST_NE 6)
      set (HOMME_TEST_NDAYS 1) #should be 9 but for GB reduce
      set (HOMME_TEST_NU 1.25e17)
    else ()
      set (HOMME_TEST_NE 13)
      set (HOMME_TEST_NDAYS 1) #should be 9 but for GB reduce
      set (HOMME_TEST_NU 1.2e16)
    endif ()
#preqx tests for kokkos targets
  elseif ("${testFile}" MATCHES "preqx-nlev")
    if ("${testFile}" MATCHES ".*-tensorhv-*")
      if ("${profile}" STREQUAL "dev")
        set (HOMME_TEST_NE 2)
        set (HOMME_TEST_NDAYS 1)
      elseif ("${profile}" STREQUAL "short")
        set (HOMME_TEST_NE 4)
        set (HOMME_TEST_NDAYS 3)
      else ()
        set (HOMME_TEST_NE 12)
        set (HOMME_TEST_NDAYS 3)
      endif ()
    else ()
      if ("${profile}" STREQUAL "dev")
        set (HOMME_TEST_NE 2)
        set (HOMME_TEST_NDAYS 1)
      elseif ("${profile}" STREQUAL "short")
        set (HOMME_TEST_NE 4)
        set (HOMME_TEST_NDAYS 9)
      else ()
        set (HOMME_TEST_NE 12)
        set (HOMME_TEST_NDAYS 9)
      endif ()
    endif()
  endif ()

endmacro ()

# Make a list of all testing profiles no more intensive than the given profile.
function (make_profiles_up_to profile profiles)
  string (TOLOWER "${profile}" profile_ci)
  set (tmp)
  if ("${profile_ci}" STREQUAL "dev")
    list (APPEND tmp "dev")
  elseif ("${profile_ci}" STREQUAL "short")
    list (APPEND tmp "dev")
    list (APPEND tmp "short")

  elseif ("${profile_ci}" STREQUAL "nightly")
    list (APPEND tmp "dev")
    list (APPEND tmp "short")
    list (APPEND tmp "nightly")
  else ()
    message (FATAL_ERROR "Testing profile '${profile}' not implemented.")
  endif ()
  set (profiles "${tmp}" PARENT_SCOPE)
endfunction ()

MACRO(CREATE_CXX_VS_F90_TESTS_WITH_PROFILE TESTS_LIST testProfile)
  FOREACH (TEST ${${TESTS_LIST}})
    SET (TEST_FILE_F90 "${TEST}.cmake")

    set_homme_tests_parameters(${TEST} ${testProfile})
    set (PROFILE ${testProfile})
    INCLUDE (${HOMME_SOURCE_DIR}/test/reg_test/run_tests/${TEST_FILE_F90})

    set (TEST_NAME_SUFFIX)
    if ("${TEST}" MATCHES "theta-f")
      SET (TEST_NAME_SUFFIX "-ne${HOMME_TEST_NE}-nu${HOMME_TEST_NU}-ndays${HOMME_TEST_NDAYS}")
    elseif ("${TEST}" MATCHES "preqx-nlev")
      SET (TEST_NAME_SUFFIX "-ne${HOMME_TEST_NE}-ndays${HOMME_TEST_NDAYS}")
    endif ()

    SET (F90_TEST_NAME "${TEST}${TEST_NAME_SUFFIX}")
    SET (CXX_TEST_NAME "${TEST}-kokkos${TEST_NAME_SUFFIX}")
    SET (F90_DIR ${HOMME_BINARY_DIR}/tests/${F90_TEST_NAME})
    SET (CXX_DIR ${HOMME_BINARY_DIR}/tests/${CXX_TEST_NAME})

    # Compare netcdf output files bit-for-bit AND compare diagnostic lines
    # in the raw output files
    SET (TEST_NAME "${TEST}${TEST_NAME_SUFFIX}_cxx_vs_f90")
    MESSAGE ("-- Creating cxx-f90 comparison test ${TEST_NAME}")

    CONFIGURE_FILE (${HOMME_SOURCE_DIR}/cmake/CxxVsF90.cmake.in
                    ${HOMME_BINARY_DIR}/tests/${CXX_TEST_NAME}/CxxVsF90.cmake @ONLY)

    ADD_TEST (NAME "${TEST_NAME}"
              COMMAND ${CMAKE_COMMAND} -P CxxVsF90.cmake
              WORKING_DIRECTORY ${HOMME_BINARY_DIR}/tests/${CXX_TEST_NAME})

    SET_TESTS_PROPERTIES(${TEST_NAME} PROPERTIES DEPENDS "${F90_TEST_NAME};${CXX_TEST_NAME}"
      LABELS ${testProfile})
  ENDFOREACH ()
ENDMACRO(CREATE_CXX_VS_F90_TESTS_WITH_PROFILE)

# Sets NUM_CPUS = min(USE_NUM_PROCS, MPI_MAX_PROCS).
# MPI_MAX_PROCS: maximum MPI ranks this test supports (default: 24).
# Override by setting MPI_MAX_PROCS before calling this macro.
#
# Implicit inputs  (read from calling scope, CMake macro convention):
#   USE_NUM_PROCS  -- the total MPI rank budget allocated by CIME (e.g. from a
#                     _P24 test option).  If unset or 0, MPI_MAX_PROCS is used
#                     as the rank count.
#   MPI_MAX_PROCS  -- per-test rank ceiling (max ranks the problem can use
#                     without wasting tasks or triggering "too many MPI tasks"
#                     aborts).  Defaults to 24 if not set before the call.
# Output (written to calling scope):
#   NUM_CPUS       -- the resolved MPI rank count: min(USE_NUM_PROCS, MPI_MAX_PROCS).
macro(set_mpi_num_cpus)
  if(NOT DEFINED MPI_MAX_PROCS)
    set(MPI_MAX_PROCS 24)
  endif()
  IF (USE_NUM_PROCS)
    IF (${USE_NUM_PROCS} GREATER ${MPI_MAX_PROCS})
      MESSAGE(STATUS "Test ${TEST_NAME}: lowering NUM_CPUS from ${USE_NUM_PROCS} to ${MPI_MAX_PROCS} (MPI_MAX_PROCS=${MPI_MAX_PROCS})")
      SET (NUM_CPUS ${MPI_MAX_PROCS})
    ELSE ()
      SET (NUM_CPUS ${USE_NUM_PROCS})
    ENDIF ()
  ELSE ()
    SET (NUM_CPUS ${MPI_MAX_PROCS})
  ENDIF ()
endmacro()
