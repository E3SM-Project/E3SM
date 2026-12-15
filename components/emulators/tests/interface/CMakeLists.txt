if(EMULATOR_ENABLE_LIBTORCH)
  add_executable(test_harness test_harness.cpp)
  target_link_libraries(test_harness PRIVATE emulator_common emulator_inference Catch2 emulator_interface)
  target_compile_definitions(test_harness PRIVATE
    TEST_DATA_DIR="${EMULATOR_TEST_FIXTURE_DIR}")
  add_test(NAME test_harness COMMAND test_harness)
endif()

# The CPL7 cap's C API, from Fortran, with MCT-shaped buffers on 1-3 ranks
if(NOT STANDALONE_MODE AND EMULATOR_ENABLE_PYTHON)
  set(CPL7_FIXTURE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/cpl7_fixtures--MOVE") # FIXME: temporary location
  find_package(MPI COMPONENTS C Fortran REQUIRED)
  add_executable(test_cpl7_cap test_cpl7_cap.F90)
  target_link_libraries(test_cpl7_cap PRIVATE emulator_interface MPI::MPI_Fortran)
  set_target_properties(test_cpl7_cap PROPERTIES LINKER_LANGUAGE Fortran)

  target_compile_definitions(test_cpl7_cap PRIVATE
    TEST_DATA_DIR="${EMULATOR_TEST_FIXTURE_DIR}")
  foreach(nranks 1 2 3)
    add_test(NAME test_cpl7_cap_${nranks}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nranks} ${MPIEXEC_PREFLAGS}
              $<TARGET_FILE:test_cpl7_cap> ${CPL7_FIXTURE_DIR})
    set_tests_properties(test_cpl7_cap_${nranks} PROPERTIES ENVIRONMENT
      "PYTHONHOME=${EMULATOR_PYTHON_HOME};PYTHONPATH=${CPL7_FIXTURE_DIR}:${EMULATOR_PYTHON_SITE_PACKAGES}")
  endforeach()
endif()
