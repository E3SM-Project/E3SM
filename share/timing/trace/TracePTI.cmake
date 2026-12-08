# PTI is an explicit build option, independent of the runtime namelist switch.
set(_pti_default OFF)
if(DEFINED ENV{E3SM_TRACE_PTI_GPU})
  set(_pti_default "$ENV{E3SM_TRACE_PTI_GPU}")
endif()
option(GPTL_ENABLE_PTI_GPU "Build the optional Intel PTI GPU 0.17.0 adapter" ${_pti_default})
unset(_pti_default)

function(trace_configure_pti target)
  if(NOT GPTL_ENABLE_PTI_GPU)
    return()
  endif()
  find_path(PTI_GPU_INCLUDE_DIR pti/pti_callback.h
    HINTS "$ENV{PTI_GPU_ROOT}" PATH_SUFFIXES include)
  find_library(PTI_GPU_LIBRARY NAMES pti_view
    HINTS "$ENV{PTI_GPU_ROOT}" PATH_SUFFIXES lib lib64)
  if(NOT PTI_GPU_INCLUDE_DIR OR NOT PTI_GPU_LIBRARY)
    message(FATAL_ERROR "PTI adapter requested: load pti-gpu/0.17.0 or set PTI_GPU_INCLUDE_DIR and PTI_GPU_LIBRARY")
  endif()
  file(STRINGS "${PTI_GPU_INCLUDE_DIR}/pti/pti_version.h" _pti_version
    REGEX "^#define PTI_VERSION_STRING ")
  if(NOT _pti_version MATCHES "\"0\\.17\\.0\"")
    message(FATAL_ERROR "The initial PTI callback adapter requires headers for PTI GPU 0.17.0")
  endif()
  target_include_directories(${target} PRIVATE "${PTI_GPU_INCLUDE_DIR}")
  target_compile_definitions(${target} PRIVATE E3SM_TRACE_PTI_GPU
    "E3SM_TRACE_PTI_LIBRARY=\"${PTI_GPU_LIBRARY}\"")
  target_link_libraries(${target} PUBLIC ${CMAKE_DL_LIBS})
  message(STATUS "Intel GPU trace adapter: PTI GPU 0.17.0; runtime loading from ${PTI_GPU_LIBRARY}")
endfunction()
