# Ensure the targets pioc, piof, and gptl exist.
#   - CIME build: wrap the pre-built scorpio libs in INTERFACE targets
#   - standalone build: add the scorpio subdirectory (which builds them)
# Just include this file; it is a no-op if the target already exists.
if (NOT TARGET pioc)
  set (E3SM_EXTERNALS_DIR ${SCREAM_BASE_DIR}/../../externals)

  if (SCREAM_CIME_BUILD)
    find_package(PIO REQUIRED)

    add_library (pioc INTERFACE)
    target_link_libraries (pioc INTERFACE spio)

    add_library (piof INTERFACE)
    target_link_libraries (piof INTERFACE spio)

    # HACK: CIME only copies headers from the bld dir to the CSM_SHR_INCLUDE dir
    #       This means all the pioc headers in the src folder are not copied.
    #       It would be nice if CIME used the cmake-generated makefile, and
    #       ran 'make install' rather than copy files. Alas, we don't control
    #       that, so we need another way. Including the src tree folder works.
    target_include_directories(pioc INTERFACE ${E3SM_EXTERNALS_DIR}/scorpio/src/clib)

    add_library (gptl INTERFACE)
    target_link_libraries(gptl INTERFACE spio)
    target_include_directories(gptl INTERFACE ${INSTALL_SHAREDPATH}/include)
  else ()
    # We don't need (yet) SCORPIO tools
    option (PIO_ENABLE_TOOLS "Enable SCORPIO tools" OFF)

    # We want to use GPTL internally
    option (PIO_ENABLE_TIMING    "Enable the use of the GPTL timing library" ON)

    # This is the default, but just in case scorpio changes it
    option (PIO_ENABLE_FORTRAN "Enable the Fortran library builds" ON)

    # Use malloc (instead of the custom bget) for mallocs
    option (PIO_USE_MALLOC "Use native malloc (instead of bget package)" ON)

    add_subdirectory (${E3SM_EXTERNALS_DIR}/scorpio ${CMAKE_BINARY_DIR}/externals/scorpio)

    # Scorpio sets the include dirs of its targets as PRIVATE properties, so we add them
    if (NOT GPTL_PATH)
      set (GPTL_PATH ${E3SM_EXTERNALS_DIR}/scorpio/src/gptl CACHE INTERNAL "Path to GPTL library")
    endif ()
    target_include_directories(gptl PUBLIC $<BUILD_INTERFACE:${GPTL_PATH}>)
    target_include_directories(gptl PUBLIC $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/externals/scorpio/src/gptl>)
    target_include_directories(pioc PUBLIC
      $<BUILD_INTERFACE:${E3SM_EXTERNALS_DIR}/scorpio/src/clib>
      $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/externals/scorpio/src/clib>)
    target_include_directories(piof PUBLIC
      $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/externals/scorpio/src/flib>)

    EkatDisableAllWarning(pioc)
    EkatDisableAllWarning(piof)
    EkatDisableAllWarning(gptl)
  endif ()
endif ()

