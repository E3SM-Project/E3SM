cmake_minimum_required(VERSION 3.18)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(TraceCollectorTests C Fortran)
  enable_testing()
  find_package(Threads REQUIRED)
  add_library(trace_test_library ../trace.c ../trace_clock.c ../trace_cpu.c ../trace_cpu_sampler.c ../trace_gpu.c ../trace_pti.c
              ../trace_writer.c ../trace_mod.F90)
  target_compile_features(trace_test_library PRIVATE c_std_11)
  target_link_libraries(trace_test_library PUBLIC Threads::Threads)
  target_include_directories(trace_test_library PUBLIC .. ${CMAKE_CURRENT_BINARY_DIR})
  # Exercise the repository GPTL hooks without the MPI/perf_mod startup layer.
  add_library(trace_gptl_library STATIC ../../gptl.c ../../GPTLutil.c)
  target_include_directories(trace_gptl_library PUBLIC ../..)
  target_link_libraries(trace_gptl_library PUBLIC Threads::Threads m)
  find_package(OpenMP COMPONENTS C)
  if(OpenMP_C_FOUND)
    target_link_libraries(trace_gptl_library PUBLIC OpenMP::OpenMP_C)
  endif()
  target_compile_features(trace_gptl_library PRIVATE c_std_11)
  target_compile_definitions(trace_test_library PRIVATE E3SM_TRACE_GPTL)
  target_include_directories(trace_test_library PRIVATE ../..)
  target_link_libraries(trace_test_library PUBLIC trace_gptl_library)
  set(trace_test_target trace_test_library)
  include(../TracePTI.cmake)
  trace_configure_pti(trace_test_library)
else()
  set(trace_test_target gptl)
endif()

find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_test(NAME trace_cpu_analysis
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_cpu_analysis.py)
add_test(NAME trace_gpu_export
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_export.py)
add_executable(trace_gpu_fallback_test gpu_test.c)
# The portable library deliberately contains no vendor adapter, even in a PTI build.
target_link_libraries(trace_gpu_fallback_test PRIVATE trace_cpu_portable_library)
add_test(NAME trace_gpu_fallback
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu.py $<TARGET_FILE:trace_gpu_fallback_test>)
set(PTI_GPU_TEST_INCLUDE_DIR "" CACHE PATH "PTI 0.17.0 include directory for deterministic adapter tests")
if(PTI_GPU_TEST_INCLUDE_DIR)
  add_test(NAME trace_pti_adapter
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_pti.py
            ${CMAKE_C_COMPILER} ${PTI_GPU_TEST_INCLUDE_DIR})
endif()
option(GPTL_BUILD_PTI_SMOKE "Build the manual SYCL GPU smoke test (oneAPI compiler required)" OFF)
if(GPTL_BUILD_PTI_SMOKE)
  if(NOT GPTL_ENABLE_PTI_GPU)
    message(FATAL_ERROR "The SYCL smoke test requires GPTL_ENABLE_PTI_GPU=ON")
  endif()
  enable_language(CXX)
  add_executable(trace_pti_sycl_smoke pti_sycl_smoke.cpp)
  target_compile_features(trace_pti_sycl_smoke PRIVATE cxx_std_17)
  target_compile_options(trace_pti_sycl_smoke PRIVATE -fsycl)
  target_link_options(trace_pti_sycl_smoke PRIVATE -fsycl)
  target_include_directories(trace_pti_sycl_smoke PRIVATE ..)
  target_link_libraries(trace_pti_sycl_smoke PRIVATE ${trace_test_target} Threads::Threads)
  # This requires an allocated Intel GPU node; never run it automatically in CTest.
endif()
find_package(Threads REQUIRED)
add_executable(trace_cpu_sampler_test cpu_sampler_test.c)
target_compile_features(trace_cpu_sampler_test PRIVATE c_std_11)
target_include_directories(trace_cpu_sampler_test PRIVATE ..)
target_link_libraries(trace_cpu_sampler_test PRIVATE ${trace_test_target})
add_library(trace_cpu_portable_library STATIC ../trace.c ../trace_clock.c ../trace_cpu.c
            ../trace_cpu_sampler.c ../trace_gpu.c ../trace_pti.c ../trace_writer.c)
target_compile_features(trace_cpu_portable_library PRIVATE c_std_11)
target_compile_definitions(trace_cpu_portable_library PRIVATE E3SM_TRACE_CPU_PORTABLE_ONLY)
target_include_directories(trace_cpu_portable_library PUBLIC ..)
target_link_libraries(trace_cpu_portable_library PUBLIC Threads::Threads)
add_executable(trace_cpu_sampler_fallback_test cpu_sampler_test.c)
target_compile_features(trace_cpu_sampler_fallback_test PRIVATE c_std_11)
target_link_libraries(trace_cpu_sampler_fallback_test PRIVATE trace_cpu_portable_library)
add_test(NAME trace_cpu_sampler
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_cpu_sampler.py
          $<TARGET_FILE:trace_cpu_sampler_test> $<TARGET_FILE:trace_cpu_sampler_fallback_test>)
add_executable(trace_cpu_test cpu_test.c)
target_compile_features(trace_cpu_test PRIVATE c_std_11)
target_include_directories(trace_cpu_test PRIVATE ..)
target_link_libraries(trace_cpu_test PRIVATE ${trace_test_target})
if(compile_threaded)
  find_package(OpenMP REQUIRED COMPONENTS C)
  target_link_libraries(trace_cpu_test PRIVATE OpenMP::OpenMP_C)
endif()
add_test(NAME trace_cpu
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_cpu.py $<TARGET_FILE:trace_cpu_test>)
# Compile the portable branch on Linux too, without OpenMP or collector state.
add_executable(trace_cpu_fallback_test cpu_fallback_test.c ../trace_cpu.c ../trace_clock.c)
target_include_directories(trace_cpu_fallback_test PRIVATE ..)
target_compile_features(trace_cpu_fallback_test PRIVATE c_std_11)
target_compile_definitions(trace_cpu_fallback_test PRIVATE E3SM_TRACE_CPU_PORTABLE_ONLY)
add_test(NAME trace_cpu_fallback COMMAND trace_cpu_fallback_test)
add_test(NAME trace_export
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_export.py)
add_test(NAME trace_reduce
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_reduce.py)
add_executable(trace_clock_test clock_test.c)
target_include_directories(trace_clock_test PRIVATE ..)
target_link_libraries(trace_clock_test PRIVATE ${trace_test_target})
add_test(NAME trace_clock
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_clock.py
          $<TARGET_FILE:trace_clock_test>)
add_executable(trace_gptl_test gptl_test.c)
target_include_directories(trace_gptl_test PRIVATE .. ../..)
target_link_libraries(trace_gptl_test PRIVATE ${trace_test_target})
if(compile_threaded)
  find_package(OpenMP REQUIRED COMPONENTS C)
  target_link_libraries(trace_gptl_test PRIVATE OpenMP::OpenMP_C)
endif()
add_test(NAME trace_gptl
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_gptl.py
          $<TARGET_FILE:trace_gptl_test>)
add_test(NAME trace_export_gptl
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_export_gptl.py
          $<TARGET_FILE:trace_gptl_test>)
add_executable(trace_collector_test collector_test.c)
target_link_libraries(trace_collector_test PRIVATE ${trace_test_target})
target_include_directories(trace_collector_test PRIVATE ..)
add_executable(trace_fortran_test fortran_test.F90)
target_link_libraries(trace_fortran_test PRIVATE ${trace_test_target})
target_include_directories(trace_fortran_test PRIVATE ${CMAKE_BINARY_DIR})
add_executable(trace_context_test context_test.c)
target_link_libraries(trace_context_test PRIVATE ${trace_test_target})
target_include_directories(trace_context_test PRIVATE ..)
add_test(NAME trace_context
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_context.py
          $<TARGET_FILE:trace_context_test>)

add_test(NAME trace_collector
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_collector.py
          $<TARGET_FILE:trace_collector_test> $<TARGET_FILE:trace_fortran_test>)

add_test(NAME trace_driver_source
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_driver_source.py
          "${CMAKE_Fortran_COMPILER}")

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../../../cime/CIME/nmlgen.py")
  add_test(NAME trace_pti_machine
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_pti_machine.py)
  add_test(NAME trace_namelist
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_namelist.py)
endif()

# The startup module uses the same MPI implementation as perf_mod. The isolated
# collector tests deliberately remain independent of MPI.
if(NOT CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  add_executable(trace_config_test config_test.F90)
  target_link_libraries(trace_config_test PRIVATE gptl)
  target_include_directories(trace_config_test PRIVATE ${CMAKE_BINARY_DIR})
  add_test(NAME trace_config
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_config.py
            $<TARGET_FILE:trace_config_test>)

  foreach(backend enabled disabled)
    set(driver_module_dir "${CMAKE_CURRENT_BINARY_DIR}/driver_${backend}")
    file(MAKE_DIRECTORY "${driver_module_dir}")
    add_library(trace_driver_${backend} STATIC driver_support.F90 ../../driver/driver_trace_mod.F90)
    set_target_properties(trace_driver_${backend} PROPERTIES Fortran_MODULE_DIRECTORY "${driver_module_dir}")
    target_include_directories(trace_driver_${backend} PUBLIC "${driver_module_dir}")
    target_include_directories(trace_driver_${backend} PRIVATE "${CMAKE_BINARY_DIR}")
    target_link_libraries(trace_driver_${backend} PUBLIC gptl)
    if(MPILIB STREQUAL "mpi-serial")
      target_compile_definitions(trace_driver_${backend} PRIVATE E3SM_TRACE_SERIAL_MPI)
    endif()
    if(backend STREQUAL "enabled")
      target_compile_definitions(trace_driver_${backend} PRIVATE E3SM_HAVE_COMPONENT_TRACE)
    endif()
    add_executable(trace_driver_test_${backend} driver_test.F90 driver_context_test.c)
    target_include_directories(trace_driver_test_${backend} PRIVATE "${CMAKE_BINARY_DIR}")
    target_link_libraries(trace_driver_test_${backend} PRIVATE trace_driver_${backend})
  endforeach()
  add_test(NAME trace_driver
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_driver.py
            $<TARGET_FILE:trace_driver_test_enabled> $<TARGET_FILE:trace_driver_test_disabled>)
  add_test(NAME trace_export_driver
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_export_driver.py
            $<TARGET_FILE:trace_driver_test_enabled>)
  if(NOT MPILIB STREQUAL "mpi-serial")
    add_test(NAME trace_driver_build
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_driver_build.py
              $<TARGET_FILE:gptl> "${CMAKE_BINARY_DIR}" "${CMAKE_C_COMPILER}" "${CMAKE_Fortran_COMPILER}")
  elseif(CMAKE_Fortran_STANDARD_LIBRARIES MATCHES "^[^; ]*/libmpi-serial[.]a$")
    # The standalone shared-timing test setup supplies the serial archive here.
    add_test(NAME trace_driver_build
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_driver_build.py
              $<TARGET_FILE:gptl> "${CMAKE_BINARY_DIR}" "${CMAKE_C_COMPILER}" "${CMAKE_Fortran_COMPILER}"
              "${CMAKE_Fortran_STANDARD_LIBRARIES}")
  endif()
endif()
