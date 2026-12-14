INCLUDE (ScreamUtils)

set (TEST_BASE_NAME p3_zm_mam4_wetscav)
set (FIXTURES_BASE_NAME ${TEST_BASE_NAME}_generate_output_nc_files)

# Create the exec, shared by the three gas-transport options below
CreateADUnitTestExec(${TEST_BASE_NAME}
  LIBS p3 zm mam
)

# Set AD configurable options
set (ATM_TIME_STEP 1800)
SetVarDependingOnTestSize(NUM_STEPS 2 5 48)  # 1h 4h 24h
set (RUN_T0 2021-10-12-45000)

# Determine num subcycles needed to keep p3 dt<=300s
set (P3_MAX_DT 300)
math (EXPR MAC_MIC_SUBCYCLES "(${ATM_TIME_STEP} + ${P3_MAX_DT} - 1) / ${P3_MAX_DT}")

# Ensure test input files are present in the data dir
GetInputFile(scream/init/${EAMxx_tests_IC_FILE_MAM4xx_72lev})
GetInputFile(cam/topo/${EAMxx_tests_TOPO_FILE})

include (CompareNCFiles)

# Convective transport of the MAM gases (O3, H2O2, H2SO4, SO2, DMS, SOAG).
# Each option gets its own input/output yaml (configured from the templates
# in this dir) and its own test; interstitial aerosols always use convproc.
#   zm_dry  : ZM zm_transport_tracer, dry formulation on the dry MAM state (EAM equivalent)
#   zm_wet  : ZM zm_transport_tracer, moist formulation on the wet EAMxx tracers
#   convproc: convective processing (ma_convproc) inside aero_model_wetdep
foreach (POSTFIX zm_dry zm_wet convproc)
  if (POSTFIX STREQUAL "zm_dry")
    set (CONVPROC_DO_GAS            false)
    set (ZM_TRACER_TRANSPORT        true)
    set (ZM_TRACER_TRANSPORT_IS_DRY true)
  elseif (POSTFIX STREQUAL "zm_wet")
    set (CONVPROC_DO_GAS            false)
    set (ZM_TRACER_TRANSPORT        true)
    set (ZM_TRACER_TRANSPORT_IS_DRY false)
  else ()
    set (CONVPROC_DO_GAS            true)
    set (ZM_TRACER_TRANSPORT        false)
    set (ZM_TRACER_TRANSPORT_IS_DRY true)  # ignored when zm_tracer_transport=false
  endif()

  ## Copy (and configure) yaml files needed by this option
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/input.yaml
                 ${CMAKE_CURRENT_BINARY_DIR}/input_${POSTFIX}.yaml)
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/output.yaml
                 ${CMAKE_CURRENT_BINARY_DIR}/output_${POSTFIX}.yaml)

  CreateUnitTestFromExec(${TEST_BASE_NAME}_${POSTFIX} ${TEST_BASE_NAME}
    EXE_ARGS "--args --ifile=input_${POSTFIX}.yaml"
    LABELS p3 zm physics mam4_wetscav driver
    MPI_RANKS ${TEST_RANK_START} ${TEST_RANK_END}
    FIXTURES_SETUP_INDIVIDUAL ${FIXTURES_BASE_NAME}_${POSTFIX}
  )

  # Compare output files produced by npX tests, to ensure they are bfb
  CompareNCFilesFamilyMpi (
    TEST_BASE_NAME ${TEST_BASE_NAME}_${POSTFIX}
    FILE_META_NAME ${TEST_BASE_NAME}_${POSTFIX}_output.INSTANT.nsteps_x${NUM_STEPS}.npMPIRANKS.${RUN_T0}.nc
    MPI_RANKS ${TEST_RANK_START} ${TEST_RANK_END}
    LABELS p3 zm physics mam4_wetscav
    META_FIXTURES_REQUIRED ${FIXTURES_BASE_NAME}_${POSTFIX}_npMPIRANKS_omp1
  )
endforeach()
