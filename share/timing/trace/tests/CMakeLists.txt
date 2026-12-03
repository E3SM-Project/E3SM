cmake_minimum_required(VERSION 3.18)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(TraceCollectorTests C Fortran)
  enable_testing()
  find_package(Threads REQUIRED)
  add_library(trace_test_library ../trace.c ../trace_writer.c ../trace_mod.F90)
  target_compile_features(trace_test_library PRIVATE c_std_11)
  target_link_libraries(trace_test_library PUBLIC Threads::Threads)
  target_include_directories(trace_test_library PUBLIC .. ${CMAKE_CURRENT_BINARY_DIR})
  set(trace_test_target trace_test_library)
else()
  set(trace_test_target gptl)
endif()

find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_executable(trace_collector_test collector_test.c)
target_link_libraries(trace_collector_test PRIVATE ${trace_test_target})
target_include_directories(trace_collector_test PRIVATE ..)
add_executable(trace_fortran_test fortran_test.F90)
target_link_libraries(trace_fortran_test PRIVATE ${trace_test_target})
target_include_directories(trace_fortran_test PRIVATE ${CMAKE_BINARY_DIR})

add_test(NAME trace_collector
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_collector.py
          $<TARGET_FILE:trace_collector_test> $<TARGET_FILE:trace_fortran_test>)
