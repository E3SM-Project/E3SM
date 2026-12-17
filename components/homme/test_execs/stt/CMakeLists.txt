# Set the variables for this test executable
#                                 NP  NC PLEV USE_PIO  WITH_ENERGY  QSIZE_D
homme_add_model_exec(stt theta-l 4   4   3   FALSE        TRUE     5)
target_compile_definitions (stt PRIVATE HOMME_WITHOUT_PIOLIBRARY)
