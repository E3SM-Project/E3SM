# Apply the per-component additions of the machine config (see
# share/build/machine_config.py, config["component"][...]). They come in the cmake cache as
# E3SM_COMP_<COMP_NAME>_APPEND_<VAR>; each is appended to the plain variable <VAR>,
# which shadows the cache entry in the current scope only, so other components
# are not affected. Expects COMP_NAME to be set.
get_cmake_property(_e3sm_cache_vars CACHE_VARIABLES)
set(_e3sm_comp_prefix "E3SM_COMP_${COMP_NAME}_APPEND_")
string(LENGTH "${_e3sm_comp_prefix}" _e3sm_comp_prefix_len)
foreach (_e3sm_cv IN LISTS _e3sm_cache_vars)
  if (_e3sm_cv MATCHES "^${_e3sm_comp_prefix}")
    string(SUBSTRING "${_e3sm_cv}" ${_e3sm_comp_prefix_len} -1 _e3sm_target)
    string(STRIP "${${_e3sm_target}} ${${_e3sm_cv}}" ${_e3sm_target})
  endif()
endforeach()
