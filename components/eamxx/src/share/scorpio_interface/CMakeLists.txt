#########################################
#       SCORPIO interface library       #
#########################################

# This small lib contains some interfaces to scorpio, which are formulated
# in terms of names rather than IDs. Internally, we store a list of
# small structs, holding handlers to PIO data and extra metadata, which
# allows to perform sanity checks and print more helpful messages

# Make sure the scorpio targets (pioc/piof/gptl) and csm_share exist. This is the
# first eamxx lib to need them; the targets are global, so other libs can use them.
# NOTE: in a CIME build, csm_share is used by this lib, while in a standalone build
#       it is only needed by downstream libs (e.g., eamxx_utils).
include (EnsureScorpioTargets)
include (EnsureCsmShareTarget)

add_library(eamxx_scorpio_interface
  eamxx_scorpio_types.cpp
  eamxx_scorpio_interface.cpp
)
target_link_libraries(eamxx_scorpio_interface PUBLIC eamxx_core ekat::Core)
target_link_libraries(eamxx_scorpio_interface PRIVATE pioc)

if (DEFINED ENV{ADIOS2_ROOT})
  target_include_directories(eamxx_scorpio_interface PRIVATE $ENV{ADIOS2_ROOT}/include)
endif ()

if (SCREAM_CIME_BUILD)
  # Add interface to E3SM shr lib (to retrieve PIO subsystem info)
  target_sources (eamxx_scorpio_interface PRIVATE
    eamxx_shr_interface_c2f.F90
  )
  target_compile_definitions (eamxx_scorpio_interface PRIVATE SCREAM_CIME_BUILD)
  set_target_properties(eamxx_scorpio_interface PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules
  )
  target_include_directories(eamxx_scorpio_interface PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/modules)
  target_link_libraries(eamxx_scorpio_interface PUBLIC csm_share)
endif()

if (NOT SCREAM_LIB_ONLY)
  add_subdirectory(tests)
endif()
