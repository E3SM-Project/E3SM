list(APPEND drv_sources
  ${CMAKE_CURRENT_LIST_DIR}/../../share/timing/driver/driver_trace_mod.F90
  cplcomp_moab_helpers_mod.F90
  component_type_mod.F90
  map_glc2lnd_mod.F90
  map_lnd2rof_irrig_mod.F90
  seq_map_mod.F90
  seq_map_type_mod.F90
  )

sourcelist_to_parent(drv_sources)
