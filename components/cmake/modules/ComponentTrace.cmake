# Detect the collector selected by the model's actual GPTL link dependency.
function(e3sm_configure_component_trace target gptl_library)
  get_filename_component(gptl_libdir "${gptl_library}" DIRECTORY)
  get_filename_component(gptl_prefix "${gptl_libdir}" DIRECTORY)
  set(trace_include "${gptl_prefix}/include")
  if(NOT EXISTS "${trace_include}/trace.h" OR
     NOT EXISTS "${trace_include}/trace_mod.mod" OR
     NOT EXISTS "${trace_include}/trace_config_mod.mod")
    return()
  endif()

  find_package(Threads REQUIRED)
  include(CMakePushCheckState)
  include(CheckCSourceCompiles)
  include(CheckFortranSourceCompiles)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_INCLUDES "${trace_include}")
  set(CMAKE_REQUIRED_LIBRARIES "${gptl_library}" Threads::Threads ${CMAKE_DL_LIBS})
  # Recheck on reconfiguration: an installed library can change at the same path.
  unset(E3SM_COMPONENT_TRACE_LINKS CACHE)
  check_c_source_compiles("#include <trace.h>
#include <gptl.h>
int main(void) {
  trace_config c; trace_process p = {0}; trace_statistics s; trace_context context; trace_clock_sample sample;
  int id; int64_t token;
  trace_config_default(&c);
  c.detail_limit = 0;
  c.clock_check_final = 0;
  c.gpu_backend = 0;
  c.gpu_buffer_bytes = 67108864;
  trace_clock_now(&token);
  trace_clock_resolution(&token);
  trace_clock_estimate(0, 0, 0, 0, &sample);
  trace_set_clock_calibration(TRACE_PHASE_INIT, 0, 1, &sample);
  GPTLobserver_register((GPTLobserver)0, 0);
  GPTLobserver_unregister((GPTLobserver)0, 0);
  trace_initialize(&c, &p);
  trace_register_name(\"test\", 4, &id);
  trace_register_component(id, id, 1, 1);
  trace_register_communicator(1, 0, 1, 1);
  trace_span_begin(id, id, 1, 1, TRACE_PHASE_RUN, 1, &token);
  trace_span_end(token);
  trace_callback_begin(id, id, 1, 1, TRACE_PHASE_RUN, 1, &token);
  trace_context_snapshot(&context);
  trace_span_begin_context(id, &context, &token);
  trace_set_phase(TRACE_PHASE_FINAL);
  trace_set_step(1, 20000101, 0);
  trace_finalize();
  return trace_get_statistics(&s);
}" E3SM_COMPONENT_TRACE_LINKS)
  unset(E3SM_COMPONENT_TRACE_FORTRAN_LINKS CACHE)
  if(E3SM_COMPONENT_TRACE_LINKS)
    if(TARGET MPI::MPI_Fortran)
      list(APPEND CMAKE_REQUIRED_LIBRARIES MPI::MPI_Fortran)
    elseif(PIO_MPI_SERIAL_LIBRARY)
      list(APPEND CMAKE_REQUIRED_LIBRARIES "${PIO_MPI_SERIAL_LIBRARY}")
    endif()
    check_fortran_source_compiles("program trace_probe
  use trace_mod, only: trace_config, trace_register_component, trace_register_communicator
  use trace_mod, only: trace_context, trace_context_snapshot, trace_callback_begin, trace_span_begin_context
  use trace_mod, only: trace_set_phase, trace_clock_sample, trace_clock_now, trace_clock_resolution
  use trace_mod, only: trace_clock_estimate, trace_set_clock_calibration
  use, intrinsic :: iso_c_binding, only: c_int64_t
  use trace_config_mod, only: trace_get_config
  type(trace_config) :: config
  type(trace_context) :: context
  type(trace_clock_sample) :: sample
  integer(c_int64_t) :: token
  integer :: status
  call trace_get_config(config)
  config%detail_limit = 0
  config%clock_check_final = 0
  config%gpu_backend = 0
  config%gpu_buffer_bytes = 67108864_c_int64_t
  status = trace_clock_now(token)
  status = trace_clock_resolution(token)
  status = trace_clock_estimate(0_c_int64_t, 0_c_int64_t, 0_c_int64_t, 0_c_int64_t, sample)
  status = trace_set_clock_calibration(1, 0, 1, sample)
  status = trace_register_component(1, 1, 1, 1)
  status = trace_register_communicator(1, 0, 1, 1)
  status = trace_callback_begin(1, 1, 1, 1, 2, 1, token)
  status = trace_context_snapshot(context)
  status = trace_span_begin_context(1, token, context)
  status = trace_set_phase(3)
end program" E3SM_COMPONENT_TRACE_FORTRAN_LINKS SRC_EXT F90)
  endif()
  cmake_pop_check_state()
  if(E3SM_COMPONENT_TRACE_LINKS AND E3SM_COMPONENT_TRACE_FORTRAN_LINKS)
    set_property(TARGET ${target} PROPERTY E3SM_COMPONENT_TRACE_SUPPORTED TRUE)
    set_property(TARGET ${target} PROPERTY E3SM_COMPONENT_TRACE_INCLUDE_DIR "${trace_include}")
    target_compile_definitions(${target} INTERFACE E3SM_HAVE_COMPONENT_TRACE)
    target_include_directories(${target} INTERFACE "${trace_include}")
    target_link_libraries(${target} INTERFACE Threads::Threads ${CMAKE_DL_LIBS})
    if(PIO_MPI_SERIAL_LIBRARY)
      set_property(TARGET ${target} PROPERTY E3SM_COMPONENT_TRACE_SERIAL_MPI TRUE)
      target_compile_definitions(${target} INTERFACE E3SM_TRACE_SERIAL_MPI)
    endif()
  else()
    message(STATUS "Selected GPTL lacks usable component tracing; compile the disabled driver fallback")
  endif()
endfunction()

# Usage requirements from a privately linked component library do not reach the
# executable. Copy compile requirements only, preserving the model's link order.
function(e3sm_configure_trace_driver target provider)
  get_target_property(trace_supported ${provider} E3SM_COMPONENT_TRACE_SUPPORTED)
  if(trace_supported)
    get_target_property(trace_include ${provider} E3SM_COMPONENT_TRACE_INCLUDE_DIR)
    target_compile_definitions(${target} PRIVATE E3SM_HAVE_COMPONENT_TRACE)
    target_include_directories(${target} PRIVATE "${trace_include}")
    get_target_property(trace_serial ${provider} E3SM_COMPONENT_TRACE_SERIAL_MPI)
    if(trace_serial)
      target_compile_definitions(${target} PRIVATE E3SM_TRACE_SERIAL_MPI)
    endif()
  endif()
endfunction()
