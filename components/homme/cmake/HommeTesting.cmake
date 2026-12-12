# Utilities to create Homme's ctest tests.
#
# Everything here is plain CMake: tests are registered with add_test. A system test 'foo' runs
#   <mpi-launcher> <exe> foo.nl foo.log
# in its folder ${HOMME_TESTS_DIR}/foo, which contains the input files and the outputs (foo.log,
# movies/*.nc). The checks on the outputs are separate tests, which run CMake scripts (in cmake/testing)
# via 'cmake -P'. Use 'ctest -R foo -V' to see the commands of foo and its checks.
#
# Including this file also sets up the variables used by all the tests (MPI launcher, ...).
# It is included in the top-level CMakeLists.txt, if testing is enabled (HOMME_ENABLE_TESTING=ON).

set (HOMME_TESTING_SCRIPTS_DIR ${CMAKE_CURRENT_LIST_DIR}/testing)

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
#   ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} <nranks> [${HOMME_MPIEXEC_THREADS_FLAG} <nthreads>] ${MPIEXEC_PREFLAGS} <exe> ${MPIEXEC_POSTFLAGS}
# The MPIEXEC_XYZ names are the standard ones used by CMake's FindMPI module, which also
# tries to set some defaults for them. The threads flag is only used for runs where the test
# specifies a number of threads (e.g., '-c' for srun, which is the default if the launcher is srun).
# NOTE: the tests must run inside an allocation. There is no support for submitting jobs to a queue.
if (NOT MPIEXEC_EXECUTABLE)
  # Not set by the user, and FindMPI (if called) could not find it either
  set (MPIEXEC_EXECUTABLE "mpiexec" CACHE FILEPATH "Executable for running MPI programs" FORCE)
endif()
set (MPIEXEC_NUMPROC_FLAG "-n" CACHE STRING "Flag used by MPIEXEC_EXECUTABLE to specify the number of ranks")
set (MPIEXEC_PREFLAGS     "" CACHE STRING "Flags for MPIEXEC_EXECUTABLE, before the executable")
set (MPIEXEC_POSTFLAGS    "" CACHE STRING "Flags for MPIEXEC_EXECUTABLE, after the executable")
get_filename_component (_homme_mpiexec_name "${MPIEXEC_EXECUTABLE}" NAME)
if (_homme_mpiexec_name STREQUAL "srun")
  set (_homme_threads_flag_default "-c")
else()
  set (_homme_threads_flag_default "")
endif()
set (HOMME_MPIEXEC_THREADS_FLAG "${_homme_threads_flag_default}" CACHE STRING
     "Flag used by MPIEXEC_EXECUTABLE to specify the threads per rank, for tests that set the number of threads")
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
#                 Baselines                  #
##############################################
# Tests run in ${HOMME_TESTS_DIR}/<test-name>
set (HOMME_TESTS_DIR ${CMAKE_BINARY_DIR}/tests)

# The baselines for test X are in ${HOMME_BASELINES_DIR}/X/movies.
# NOTE: CIME's HOMME test relies on the '/tests/baseline' suffix.
if (DEFINED HOMME_BASELINE_DIR)
  set (HOMME_BASELINES_DIR ${HOMME_BASELINE_DIR}/tests/baseline)
else ()
  set (HOMME_BASELINES_DIR ${HOMME_TESTS_DIR}/baseline)
endif ()
message (STATUS "Homme baselines dir: ${HOMME_BASELINES_DIR}")

# Allow to skip the comparison of the tests' output against baselines (e.g., if we only care about
# comparisons within the same build, like f90 vs cxx)
option (HOMME_SKIP_BASELINE_COMPARE "Skip the comparison against baseline results in the tests" OFF)

# If ON, instead of tests comparing against baselines, create tests that copy the output files
# in the baselines dir. These tests have the 'baseline_gen' label, so baselines can be generated
# by running 'ctest -L baseline_gen'.
option (HOMME_GENERATE_BASELINES "Create tests that copy the tests outputs to the baselines dir" OFF)
if (HOMME_GENERATE_BASELINES AND HOMME_SKIP_BASELINE_COMPARE)
  message (FATAL_ERROR "HOMME_GENERATE_BASELINES and HOMME_SKIP_BASELINE_COMPARE cannot be both ON")
endif()

# The 'baseline' target runs the tests that generate baselines, and copies their outputs in
# ${HOMME_TESTS_DIR}/baseline. This script, created at the end of the configuration, does the copy.
set (HOMME_COPY_BASELINES_SCRIPT ${HOMME_TESTS_DIR}/copy-baselines.cmake)
set_property (GLOBAL PROPERTY HOMME_COPY_BASELINES_CMDS "")

# Create a system test, that is, a test that runs a Homme executable with one or more namelists
#
# Usage:
#   homme_add_system_test (<name>
#     EXEC <exe-target>          # The Homme executable to run (must be a target)
#     RANKS <n>                  # Number of MPI ranks (adjusted to the available ranks, see homme_resolve_test_ranks)
#     NAMELISTS <files...>       # Namelists, run in the given order. They are configured (via configure_file) in the test dir.
#     [MAX_RANKS <n>]            # Max number of ranks that the test supports
#     [VCOORD_FILES <files...>]  # Copied in <test-dir>/vcoord
#     [MESH_FILES <files...>]    # Copied in <test-dir>
#     [NCL_FILES <files...>]     # Copied in <test-dir>
#     [OUTPUTS <files...>]       # Files in <test-dir>/movies to compare against the baselines
#     [OMP_THREADS <n...>]       # If ENABLE_HORIZ_OPENMP=ON, rerun the last namelist with n threads per rank, for each n
#                                # (test <name>_omp<n>), with RANKS/max(n) ranks. See below.
#     [REF_OUTPUTS <files...>]   # Compare these files in <test-dir>/movies against the CHECK_OUTPUTS (test <name>_ref_cmp)
#     [CHECK_OUTPUTS <files...>]
#     [REF_TOL <tol>]            # Tolerance on the normalized RMS difference for the REF/CHECK comparison (default: 0)
#     [ERROR_NORMS <anchor> <upper-bounds...>]
#                                # Check the error norms printed in the log of the (last) run (test <name>_l2err)
#     [LABELS <labels...>]
#     [TIMEOUT <seconds>])       # Default: HOMME_TESTING_TIMELIMIT
#
# The test is not created if EXEC is not a target. The following tests are created:
#   <name>              : runs EXEC with the namelist (see homme_add_run_tests). With N>1 namelists, there are N tests
#                         <name>_run1, ..., <name>_runN, run in this order.
#                         Labels: system, and baseline_gen (if OUTPUTS are given).
#   <name>_baseline_cmp : compares the OUTPUTS against the baselines (if OUTPUTS are given). Label: baseline_cmp.
#                         Not created if HOMME_SKIP_BASELINE_COMPARE or HOMME_GENERATE_BASELINES is ON.
#   <name>_baseline_gen : copies the OUTPUTS in the baselines dir (if HOMME_GENERATE_BASELINES is ON). Label: baseline_gen
#   <name>_omp<n>       : reruns the last namelist with n threads per rank (if OMP_THREADS is given, and
#                         ENABLE_HORIZ_OPENMP is ON). The namelist is configured again (as <namelist>-omp<n>.nl)
#                         with HOMME_TEST_NTHREADS=n and HOMME_TEST_OUTPUT_SUFFIX=-omp<n> (1 and empty for the
#                         other runs): the namelist should set NThreads = ${HOMME_TEST_NTHREADS}, and add
#                         ${HOMME_TEST_OUTPUT_SUFFIX} to its output_prefix, so the outputs are not overwritten.
#                         The <name>_omp<n> tests run after <name>, one after the other.
#   <name>_ref_cmp      : compares CHECK_OUTPUTS against REF_OUTPUTS (if given)
#   <name>_l2err        : checks the l2 error norms printed in the log of the (last) run of <name> (if ERROR_NORMS
#                         is given), against the upper bounds. See testing/HommeCheckErrorNorms.cmake.
# The tests that check the outputs of <name> require the fixture <name> (set up by all the runs of
# NAMELISTS), so 'ctest -R <name>_baseline_cmp' also runs <name> (or <name>_run1, ..., <name>_runN) first.
function (homme_add_system_test name)
  set (options)
  set (single_args EXEC RANKS MAX_RANKS REF_TOL TIMEOUT)
  set (multi_args NAMELISTS VCOORD_FILES MESH_FILES NCL_FILES OUTPUTS OMP_THREADS REF_OUTPUTS CHECK_OUTPUTS LABELS ERROR_NORMS)
  cmake_parse_arguments (PARSE_ARGV 1 hast "${options}" "${single_args}" "${multi_args}")
  if (hast_UNPARSED_ARGUMENTS)
    message (FATAL_ERROR "homme_add_system_test(${name}): unrecognized arguments: ${hast_UNPARSED_ARGUMENTS}")
  endif()
  foreach (arg IN ITEMS EXEC RANKS NAMELISTS)
    if (NOT hast_${arg})
      message (FATAL_ERROR "homme_add_system_test(${name}): missing required argument ${arg}")
    endif()
  endforeach()

  if (NOT TARGET ${hast_EXEC})
    message (STATUS "Not configuring test ${name} since it depends upon the executable ${hast_EXEC}, which isn't built with this configuration")
    return()
  endif()
  message (STATUS "Adding test: ${name}, using exec ${hast_EXEC}")

  # Allow wildcards in file names. The namelists are run in the given order, so only expand
  # the entries that contain a wildcard (file(GLOB) sorts the files).
  foreach (arg IN ITEMS VCOORD_FILES MESH_FILES NCL_FILES)
    file (GLOB hast_${arg} ${hast_${arg}})
  endforeach()
  set (files)
  foreach (f IN LISTS hast_NAMELISTS)
    if (f MATCHES "[*?]")
      file (GLOB expanded ${f})
      list (APPEND files ${expanded})
    else()
      list (APPEND files ${f})
    endif()
  endforeach()
  set (hast_NAMELISTS ${files})

  #################################
  #     Set up the test folder    #
  #################################
  set (test_dir ${HOMME_TESTS_DIR}/${name})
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
  # Some namelists contain cmake variables (e.g., to generate multiple testcases
  # with different ne or ndays), so use configure_file to replace them with their values
  set (HOMME_TEST_NTHREADS 1)
  set (HOMME_TEST_OUTPUT_SUFFIX)
  foreach (nl IN LISTS hast_NAMELISTS)
    get_filename_component (nl_name ${nl} NAME)
    configure_file (${nl} ${test_dir}/${nl_name})
  endforeach()
  # The OMP runs rerun the last namelist with threads (see above)
  set (omp_namelists)
  if (hast_OMP_THREADS AND ENABLE_HORIZ_OPENMP)
    list (GET hast_NAMELISTS -1 nl)
    get_filename_component (nl_name_we ${nl} NAME_WLE)
    foreach (HOMME_TEST_NTHREADS IN LISTS hast_OMP_THREADS)
      set (HOMME_TEST_OUTPUT_SUFFIX -omp${HOMME_TEST_NTHREADS})
      configure_file (${nl} ${test_dir}/${nl_name_we}-omp${HOMME_TEST_NTHREADS}.nl)
      list (APPEND omp_namelists ${test_dir}/${nl_name_we}-omp${HOMME_TEST_NTHREADS}.nl)
    endforeach()
  endif()
  if (hast_VCOORD_FILES)
    file (COPY ${hast_VCOORD_FILES} DESTINATION ${test_dir}/vcoord)
  endif()
  if (hast_MESH_FILES OR hast_NCL_FILES)
    file (COPY ${hast_MESH_FILES} ${hast_NCL_FILES} DESTINATION ${test_dir})
  endif()
  file (MAKE_DIRECTORY ${test_dir}/movies ${test_dir}/restart)

  #################################
  #        The run test(s)        #
  #################################
  set (TEST_NAME ${name}) # Used in homme_resolve_test_ranks messages
  homme_resolve_test_ranks (nranks ${hast_RANKS} "${hast_MAX_RANKS}" "${hast_NAMELISTS}")

  set (labels system ${hast_LABELS})
  if (hast_OUTPUTS)
    list (APPEND labels baseline_gen)
  endif()
  if (DEFINED hast_TIMEOUT)
    set (timeout ${hast_TIMEOUT})
  else()
    set (timeout ${HOMME_TESTING_TIMELIMIT})
  endif()

  homme_add_run_tests (${name} ${hast_EXEC} ${test_dir} ${nranks} 0 "${hast_NAMELISTS}" "" "${labels}" ${timeout})

  set (all_fixtures ${name})
  if (omp_namelists)
    # All the OMP runs use the same number of ranks, so that the total number of threads
    # does not exceed the number of ranks of the other runs
    set (max_threads 1)
    foreach (nthreads IN LISTS hast_OMP_THREADS)
      if (nthreads GREATER max_threads)
        set (max_threads ${nthreads})
      endif()
    endforeach()
    math (EXPR omp_mod "${nranks} % ${max_threads}")
    if (NOT omp_mod EQUAL 0)
      message (STATUS "In test ${name} NUM_CPUS not divisible by OMP_NUM_THREADS.")
    endif()
    math (EXPR omp_nranks "${nranks} / ${max_threads}")
    # The OMP runs may need files from the first runs (e.g., restart files), and they
    # run one after the other (they share the test dir)
    set (requires ${name})
    foreach (nthreads IN LISTS hast_OMP_THREADS)
      list (GET omp_namelists 0 nl)
      list (REMOVE_AT omp_namelists 0)
      homme_add_run_tests (${name}_omp${nthreads} ${hast_EXEC} ${test_dir} ${omp_nranks} ${nthreads}
                           "${nl}" ${requires} "system;${hast_LABELS}" ${timeout})
      list (APPEND all_fixtures ${name}_omp${nthreads})
      set (requires ${name}_omp${nthreads})
    endforeach()
  endif()

  #################################
  #   Checks on the test outputs  #
  #################################
  # NOTE: lists passed to add_test would be expanded into separate arguments, so we join them with commas
  string (REPLACE ";" "," outputs "${hast_OUTPUTS}")
  string (REPLACE ";" "," ref_outputs "${hast_REF_OUTPUTS}")
  string (REPLACE ";" "," check_outputs "${hast_CHECK_OUTPUTS}")
  if (hast_OUTPUTS)
    if (HOMME_GENERATE_BASELINES)
      add_test (NAME ${name}_baseline_gen
                COMMAND ${CMAKE_COMMAND} -DSRC_DIR=${test_dir}/movies -DDST_DIR=${HOMME_BASELINES_DIR}/${name}/movies
                        -DFILES=${outputs}
                        -P ${HOMME_TESTING_SCRIPTS_DIR}/HommeCopyFiles.cmake)
      set_tests_properties (${name}_baseline_gen PROPERTIES FIXTURES_REQUIRED ${name} LABELS "baseline_gen;${hast_LABELS}")
    elseif (NOT HOMME_SKIP_BASELINE_COMPARE)
      add_test (NAME ${name}_baseline_cmp
                COMMAND ${CMAKE_COMMAND} -DCPRNC=${CPRNC_BINARY} -DSRC_DIR=${test_dir}/movies
                        -DTGT_DIR=${HOMME_BASELINES_DIR}/${name}/movies -DFILES=${outputs}
                        -DLOG_PREFIX=${name}
                        -P ${HOMME_TESTING_SCRIPTS_DIR}/HommeCprncCompare.cmake
                WORKING_DIRECTORY ${test_dir})
      set_tests_properties (${name}_baseline_cmp PROPERTIES FIXTURES_REQUIRED ${name} LABELS "baseline_cmp;${hast_LABELS}")
    endif()

    # Used by the 'baseline' target
    set_property (GLOBAL APPEND PROPERTY HOMME_COPY_BASELINES_CMDS
      "homme_copy_files(\"${test_dir}/movies\" \"${HOMME_TESTS_DIR}/baseline/${name}/movies\" \"${outputs}\")")
  endif()

  if (hast_CHECK_OUTPUTS)
    list (LENGTH hast_REF_OUTPUTS nref)
    list (LENGTH hast_CHECK_OUTPUTS nchk)
    if (nchk GREATER nref)
      message (FATAL_ERROR "homme_add_system_test(${name}): CHECK_OUTPUTS has more entries than REF_OUTPUTS")
    endif()
    if (NOT DEFINED hast_REF_TOL)
      set (hast_REF_TOL 0.0)
    endif()
    add_test (NAME ${name}_ref_cmp
              COMMAND ${CMAKE_COMMAND} -DCPRNC=${CPRNC_BINARY} -DTGT_DIR=${test_dir}/movies -DSRC_DIR=${test_dir}/movies
                      -DTGT_FILES=${ref_outputs} -DFILES=${check_outputs} -DTOL=${hast_REF_TOL}
                      -DLOG_PREFIX=${name}.ref
                      -P ${HOMME_TESTING_SCRIPTS_DIR}/HommeCprncCompare.cmake
              WORKING_DIRECTORY ${test_dir})
    set_tests_properties (${name}_ref_cmp PROPERTIES FIXTURES_REQUIRED "${all_fixtures}" LABELS "system;${hast_LABELS}")
  endif()

  # Check the error norms printed at the end of the (last) run
  if (hast_ERROR_NORMS)
    list (POP_FRONT hast_ERROR_NORMS anchor)
    if (NOT hast_ERROR_NORMS)
      message (FATAL_ERROR "homme_add_system_test(${name}): ERROR_NORMS needs an anchor and at least one upper bound")
    endif()
    list (JOIN hast_ERROR_NORMS "," upper_bounds)
    list (LENGTH hast_NAMELISTS nruns)
    if (nruns GREATER 1)
      set (log_file ${name}_run${nruns}.log)
    else()
      set (log_file ${name}.log)
    endif()
    add_test (NAME ${name}_l2err
              COMMAND ${CMAKE_COMMAND} -DANCHOR=${anchor} -DFILENAME=${log_file} -DUPPER_BOUNDS=${upper_bounds}
                      -P ${HOMME_TESTING_SCRIPTS_DIR}/HommeCheckErrorNorms.cmake
              WORKING_DIRECTORY ${test_dir})
    set_tests_properties (${name}_l2err PROPERTIES FIXTURES_REQUIRED ${name} LABELS "system;${hast_LABELS}")
  endif()

  add_dependencies (test-execs ${hast_EXEC})
endfunction()

# Internal: create the tests that run an executable, one test per namelist. With one namelist,
# the test is <name>, otherwise the tests are <name>_run1, <name>_run2, ... Each test runs (in test_dir)
#   ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} <nranks> [${HOMME_MPIEXEC_THREADS_FLAG} <nthreads>]
#       ${MPIEXEC_PREFLAGS} <exe> ${MPIEXEC_POSTFLAGS} <namelist> <test>.log
# so Homme reads the namelist file, and writes its log in <test_dir>/<test>.log.
# The runs happen in order (each run requires the previous one, and the first one requires the
# fixture <requires>, if not empty), and they are all setup tests of the fixture <name>, so the
# tests requiring <name> run after all of them. If nthreads>0, OMP_NUM_THREADS is set for the runs.
function (homme_add_run_tests name exe test_dir nranks nthreads namelists requires labels timeout)
  set (cmd ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nranks})
  if (nthreads GREATER 0 AND HOMME_MPIEXEC_THREADS_FLAG)
    list (APPEND cmd ${HOMME_MPIEXEC_THREADS_FLAG} ${nthreads})
  endif()
  list (APPEND cmd ${HOMME_MPIEXEC_PREFLAGS_LIST} $<TARGET_FILE:${exe}> ${HOMME_MPIEXEC_POSTFLAGS_LIST})

  set (nprocs ${nranks})
  if (nthreads GREATER 0)
    math (EXPR nprocs "${nranks} * ${nthreads}")
  endif()

  list (LENGTH namelists nruns)
  set (irun 0)
  foreach (nl IN LISTS namelists)
    math (EXPR irun "${irun} + 1")
    if (nruns EQUAL 1)
      set (test_name ${name})
    else()
      set (test_name ${name}_run${irun})
    endif()
    get_filename_component (nl_name ${nl} NAME)
    add_test (NAME ${test_name} COMMAND ${cmd} ${nl_name} ${test_name}.log WORKING_DIRECTORY ${test_dir})
    set (fixtures ${name} ${test_name})
    list (REMOVE_DUPLICATES fixtures)
    set_tests_properties (${test_name} PROPERTIES FIXTURES_SETUP "${fixtures}"
                          LABELS "${labels}" PROCESSORS ${nprocs})
    if (requires)
      set_tests_properties (${test_name} PROPERTIES FIXTURES_REQUIRED ${requires})
    endif()
    if (timeout GREATER 0)
      set_tests_properties (${test_name} PROPERTIES TIMEOUT ${timeout})
    endif()
    if (nthreads GREATER 0)
      set_tests_properties (${test_name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=${nthreads};OMP_STACKSIZE=128M")
    endif()
    set (requires ${test_name})
  endforeach()
endfunction()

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
# Create a test that checks that the netcdf outputs of a F90 test and a C++ test are bit-for-bit identical.
#   homme_add_cxx_vs_f90_test (<name> F90_TEST <f90-test> CXX_TEST <cxx-test> OUTPUTS <files...> [LABELS ...])
function (homme_add_cxx_vs_f90_test name)
  set (options)
  set (single_args F90_TEST CXX_TEST)
  set (multi_args OUTPUTS LABELS)
  cmake_parse_arguments (PARSE_ARGV 1 hacvf "${options}" "${single_args}" "${multi_args}")
  string (REPLACE ";" "," outputs "${hacvf_OUTPUTS}")
  add_test (NAME ${name}
            COMMAND ${CMAKE_COMMAND} -DCPRNC=${CPRNC_BINARY}
                    -DF90_DIR=${HOMME_TESTS_DIR}/${hacvf_F90_TEST}
                    -DCXX_DIR=${HOMME_TESTS_DIR}/${hacvf_CXX_TEST}
                    -DFILES=${outputs}
                    -P ${HOMME_TESTING_SCRIPTS_DIR}/HommeCxxVsF90.cmake
            WORKING_DIRECTORY ${HOMME_TESTS_DIR}/${hacvf_CXX_TEST})
  set_tests_properties (${name} PROPERTIES FIXTURES_REQUIRED "${hacvf_F90_TEST};${hacvf_CXX_TEST}"
                        LABELS "cxx_vs_f90;${hacvf_LABELS}")
endfunction()

# Create the script used by the 'baseline' target to copy the tests outputs in ${HOMME_TESTS_DIR}/baseline
function (homme_write_copy_baselines_script)
  get_property (cmds GLOBAL PROPERTY HOMME_COPY_BASELINES_CMDS)
  set (content "# Generated by CMake: copies the outputs of the tests in ${HOMME_TESTS_DIR}/baseline\n")
  string (APPEND content "include (\"${HOMME_TESTING_SCRIPTS_DIR}/HommeCopyFiles.cmake\")\n")
  foreach (cmd IN LISTS cmds)
    string (APPEND content "${cmd}\n")
  endforeach()
  file (WRITE ${HOMME_COPY_BASELINES_SCRIPT} "${content}")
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
