set(EXTERNAL_INTERFACE_CXX_SOURCES
  external_process.cpp
  harness.cpp
  hook.cpp
)

set(EXTERNAL_INTERFACE_F90_SOURCES
  fortran/api_functions_mod.F90
  fortran/harness_handle.F90
)

add_library(emulator_interface
  ${EXTERNAL_INTERFACE_CXX_SOURCES}
  ${EXTERNAL_INTERFACE_F90_SOURCES}
)

if (NOT STANDALONE_MODE)
  # NOTE: for now, we assume an atmosphere emulator. Let's find a better place for this.
  set(COMP          atm)
  set(C             a)    # single-character component identifier
  set(EMULATOR_NAME ace2)

  configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/fortran/emu_comp_mct.F90.in
    ${CMAKE_CURRENT_BINARY_DIR}/fortran/emu_${COMP}_mct.F90
    @ONLY
  )

  set(EXTERNAL_INTERFACE_F90_SOURCES ${EXTERNAL_INTERFACE_F90_SOURCES}
    ${CMAKE_CURRENT_BINARY_DIR}/fortran/emu_${COMP}_mct.F90
  )
endif()

target_compile_features(emulator_interface PUBLIC cxx_std_20)

set_target_properties(emulator_interface PROPERTIES 
  Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules
)

target_include_directories(emulator_interface PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_BINARY_DIR}/modules
  ${CMAKE_CURRENT_SOURCE_DIR}/../coupler_api
  ${CMAKE_CURRENT_SOURCE_DIR}/../emulator
)

target_link_libraries(emulator_interface PUBLIC
  E3SM::coupler_api
  emulator_common
  emulator_field_types
)

# Runs one emulator through the Harness with CPL7-style buffers, outside E3SM
if(STANDALONE_MODE)
  add_executable(emulator_offline_driver tools/emulator_offline_driver.cpp)
  target_link_libraries(emulator_offline_driver PRIVATE emulator_interface)
else()
  target_link_libraries(emulator_interface PUBLIC csm_share)
endif()

# ------------------------------------------------------------------------------
# CPL7 caps for emulated components
#
# emulator_cpl7_cap(<comp>) writes <comp>_comp_mct.F90 from
# fortran/emu_comp_mct.F90.in for a component class (atm, lnd, ocn, ice, rof,
# glc, wav) and builds it into the library emulator<comp>, which E3SM links in
# place of that class's model. Inside E3SM a cap is built for each emulated
# component the case selects; standalone builds compile the atm cap only when
# the driver's modules are available, which they are not, so they skip it.
# ------------------------------------------------------------------------------
function(emulator_cpl7_cap comp)
  set(COMP ${comp})
  string(SUBSTRING ${comp} 0 1 C)
  if(comp STREQUAL "atm")
    set(IF_ATM "")
    set(IF_NOT_ATM "!")
  else()
    set(IF_ATM "!")
    set(IF_NOT_ATM "")
  endif()
  # MOAB driver: the iMOAB app id the driver reads, the component id offset,
  # and the infodata key through which the coupler gets the domain file
  set(MOAB_CID_OFFSET 0)
  if(comp STREQUAL "atm")
    set(MOAB_APPID mphaid)
    set(MOAB_CID_OFFSET 200)
    set(MOAB_MESH_KEY atm_mesh)
  elseif(comp STREQUAL "lnd")
    set(MOAB_APPID mlnid)
    set(MOAB_MESH_KEY lnd_domain)
  elseif(comp STREQUAL "ocn")
    set(MOAB_APPID mpoid)
    set(MOAB_MESH_KEY ocn_domain)
  elseif(comp STREQUAL "ice")
    set(MOAB_APPID mpsiid)
    set(MOAB_MESH_KEY ice_domain)
  elseif(USE_MOAB)
    message(FATAL_ERROR "emulator${comp}: the MOAB driver is not supported for ${comp}")
  endif()
  set(cap ${CMAKE_CURRENT_BINARY_DIR}/${comp}_comp_mct.F90)
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/fortran/emu_comp_mct.F90.in ${cap} @ONLY)
  add_library(emulator${comp} ${cap})
  set_target_properties(emulator${comp} PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules_${comp})
  target_include_directories(emulator${comp} PUBLIC ${CMAKE_CURRENT_BINARY_DIR}/modules_${comp})
  target_link_libraries(emulator${comp} PUBLIC emulator_interface)
  # The cap uses the driver's and share's modules (esmf, mct_mod, seq_*,
  # shr_*), which E3SM installs where INCLDIR (common_setup.cmake) points
  if(DEFINED INCLDIR)
    target_include_directories(emulator${comp} PRIVATE ${INCLDIR})
  endif()
  if(USE_MOAB)
    target_compile_definitions(emulator${comp} PRIVATE HAVE_MOAB)
  endif()
endfunction()

if(NOT STANDALONE_MODE)
  foreach(_comp IN LISTS COMP_NAMES)
    if(_comp MATCHES "^emulator(atm|lnd|ocn|ice|rof|glc|wav)$")
      emulator_cpl7_cap(${CMAKE_MATCH_1})
    endif()
  endforeach()
endif()
