# EAMxx manages its own build (including Kokkos settings and compiler flags), so
# this file does very little besides calling add_subdirectory. In particular,
# Kokkos is built (or found) before we get here, and handed to EAMxx via find_package.

function(build_eamxx)

  if (COMP_NAMES MATCHES ".*scream.*")

    message(STATUS "Found scream component")

    include(${CMAKE_SOURCE_DIR}/cmake/common_setup.cmake)

    # CPPDEFS is a string of space-separated '-DFOO[=bar]' entries. Turn it into a list,
    # which add_compile_definitions can digest (it strips the leading '-D' on its own).
    # NOTE: build_model.cmake does the same, but it needs to do it on its own, since
    #       it appends more definitions to CPPDEFS after calling common_setup.
    separate_arguments(CPPDEFS_LIST UNIX_COMMAND "${CPPDEFS}")
    add_compile_definitions (${CPPDEFS_LIST})

    # Include a machine file, if there is one. Prefer a compiler-specific file.
    # Machine files in this directory are optional for CIME builds: the build must
    # NOT rely on them being there.
    set(SCREAM_MACH_FILE_ROOT ${CMAKE_SOURCE_DIR}/eamxx/cmake/machine-files)
    foreach (MACH_FILE_NAME ${MACH}-${COMPILER} ${MACH})
      if (EXISTS ${SCREAM_MACH_FILE_ROOT}/${MACH_FILE_NAME}.cmake)
        include(${SCREAM_MACH_FILE_ROOT}/${MACH_FILE_NAME}.cmake)
        break()
      endif()
    endforeach()

    # The machine files may enable kokkos stuff we don't want
    # NOTE: many machine files include EKAT's kokkos/openmp.cmake unconditionally.
    if (NOT compile_threaded)
      set(Kokkos_ENABLE_OPENMP FALSE)
    endif()

    add_subdirectory("eamxx")
  endif()

endfunction(build_eamxx)
