cmake_minimum_required(VERSION 3.18)

# Needs to happen before project call
function(set_compilers_e3sm)
  # Grab CXX compiler from CIME
  include(${CASEROOT}/Macros.cmake)

  set(CMAKE_CXX_COMPILER     ${CMAKE_CXX_COMPILER}     CACHE STRING "The CXX compiler")
  set(CMAKE_C_COMPILER       ${CMAKE_C_COMPILER}       CACHE STRING "The C   compiler")
  set(CMAKE_Fortran_COMPILER ${CMAKE_Fortran_COMPILER} CACHE STRING "The Fortran compiler")

endfunction()
set_compilers_e3sm()

include(${CASEROOT}/Macros.cmake)

project(GPTL C Fortran)

set(CMAKE_VERBOSE_MAKEFILE TRUE)

include(${CASEROOT}/Macros.cmake)

include(FortranCInterface)
FortranCInterface_HEADER(cmake_fortran_c_interface.h
  MACRO_NAMESPACE  "FCI_")

# FortranCInterface detection can fail on HPC login nodes when CMake cannot run
# test programs (e.g. Cray-wrapped NVHPC compilers). Check whether FCI_GLOBAL
# was actually defined in the generated header; if not, fall back to
# FORTRANUNDERSCORE which the machine cmake_macros already define.
file(READ "${CMAKE_CURRENT_BINARY_DIR}/cmake_fortran_c_interface.h" _FCI_HEADER_CONTENT)
if(_FCI_HEADER_CONTENT MATCHES "define FCI_GLOBAL")
  set(_GPTL_USE_CMAKE_FCI TRUE)
else()
  message(STATUS "FortranCInterface detection failed; GPTL will use FORTRANUNDERSCORE name-mangling fallback")
  set(_GPTL_USE_CMAKE_FCI FALSE)
endif()
unset(_FCI_HEADER_CONTENT)

# Just assume all files are free
set(CMAKE_Fortran_FORMAT FREE)

set(SRCS_C
  GPTLget_memusage.c
  GPTLprint_memusage.c
  GPTLutil.c
  f_wrappers.c
  gptl.c
  gptl_papi.c
  trace/trace.c
  trace/trace_clock.c
  trace/trace_cpu.c
  trace/trace_cpu_sampler.c
  trace/trace_gpu.c
  trace/trace_pti.c
  trace/trace_writer.c)

set(SRCS_F90
  perf_mod.F90
  perf_utils.F90
  trace/trace_mod.F90
  trace/trace_config_mod.F90)

set(TIMING_INCLUDE_DIRS
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/trace
  ${CMAKE_CURRENT_BINARY_DIR}
  ${GPTL_DIR}
  ${INSTALL_SHAREDPATH}/include)

if(_GPTL_USE_CMAKE_FCI)
  set(TIMING_CPPDEFS "-DINCLUDE_CMAKE_FCI")
else()
  set(TIMING_CPPDEFS "")
endif()
if (NOT MPILIB STREQUAL "mpi-serial")
  string(APPEND TIMING_CPPDEFS " -DHAVE_MPI")
endif()
if (compile_threaded)
  string(APPEND TIMING_CPPDEFS " -DTHREADED_OMP")
endif()
string(TOUPPER COMP_INTERFACE UPVAR)
string(APPEND TIMING_CPPDEFS " -D${UPVAR}_INTERFACE")
if (DEBUG)
  string(APPEND TIMING_CPPDEFS " -DDEBUG")
endif()
if (CMAKE_SYSTEM_NAME STREQUAL "Linux")
  string(APPEND TIMING_CPPDEFS " -DHAVE_SLASHPROC")
endif()

if (CPRE)
  # Not sure what to do here or if this is really needed
endif()

set(CPPDEFS "${CPPDEFS} ${TIMING_CPPDEFS}")
separate_arguments(CPPDEFS_LIST UNIX_COMMAND "${CPPDEFS}")

add_library(gptl ${SRCS_F90} ${SRCS_C})
find_package(Threads REQUIRED)
target_link_libraries(gptl PUBLIC Threads::Threads)
set_property(TARGET gptl PROPERTY C_STANDARD 11)
set_property(TARGET gptl PROPERTY C_STANDARD_REQUIRED ON)
target_include_directories(gptl PRIVATE ${TIMING_INCLUDE_DIRS})
target_compile_definitions(gptl PRIVATE ${CPPDEFS_LIST})
target_compile_definitions(gptl PRIVATE E3SM_TRACE_GPTL)
include(trace/TracePTI.cmake)
trace_configure_pti(gptl)
set_target_properties(gptl PROPERTIES PUBLIC_HEADER "gptl.h;trace/trace.h;${CMAKE_BINARY_DIR}/perf_mod.mod;${CMAKE_BINARY_DIR}/perf_utils.mod;${CMAKE_BINARY_DIR}/trace_mod.mod;${CMAKE_BINARY_DIR}/trace_config_mod.mod;")

install(TARGETS gptl
  PUBLIC_HEADER DESTINATION include)

option(GPTL_BUILD_TRACE_TESTS "Build resource trace collector tests" OFF)
if(GPTL_BUILD_TRACE_TESTS)
  enable_testing()
  add_subdirectory(trace/tests)
endif()
