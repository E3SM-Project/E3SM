include(ScreamUtils)

if (NOT SCREAM_ONLY_GENERATE_BASELINES)
  CreateUnitTest(mam_photo_table_test
    SOURCES mam_photo_table_test.cpp
    LIBS mam eamxx_scorpio_interface eamxx_io ekat::YamlParser
    LABELS "mam;physics"
    MPI_RANKS 1
    THREADS 1
  )
  target_compile_definitions(mam_photo_table_test PRIVATE
    SCREAM_DATA_DIR="${SCREAM_DATA_DIR}"
  )
  # Ensure test input files are present in the data dir
  GetInputFile(scream/mam4xx/photolysis/table_photo_input_ts_355.yaml)
  GetInputFile(scream/mam4xx/photolysis/jlong_input_ts_355.yaml)
endif()

# Gas-mass conservation of the ZM convective tracer transport in mam4_wetscav.
# The zm library is only built in double precision.
if (TARGET zm AND NOT SCREAM_ONLY_GENERATE_BASELINES)
  CreateUnitTest(mam_wetscav_zm_transport_conservation_test
    SOURCES mam_wetscav_zm_transport_conservation_test.cpp
    LIBS mam zm
    LABELS "mam;zm;physics"
    MPI_RANKS 1
    THREADS 1
  )
endif()
