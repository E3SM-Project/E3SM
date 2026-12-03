# Homme system tests: homme_tool.
# See test/reg_test/README for how tests are declared, and cmake/HommeTesting.cmake for the functions' docs.

homme_add_system_test (hommetool
  EXEC          tool-nlev26
  RANKS         16
  NAMELISTS
    namelists/tool-mappingfiles.nl
    namelists/tool-template1.nl
    namelists/tool-template2.nl
    namelists/tool-topooutput.nl
    namelists/tool-toposmooth-gll.nl
    namelists/tool-zinterpolate.nl
  VCOORD_FILES  ${HOMME_TEST_DATA_DIR}/vcoord/*26*
  MESH_FILES
    ${HOMME_TEST_DATA_DIR}/mesh_files/mountain_10_x2.g
    ${HOMME_TEST_DATA_DIR}/mesh_files/9x16_scrip.nc
  OUTPUTS
    map_ne4np4_to_9x16_scrip_bilin.nc
    template1-ne4np4_tmp1.nc
    template2-ne0np4_tmp1.nc
    phis-baroclinic1.nc
    phis-smoothed1.nc
    phis-smoothed1.interp1.nc)
