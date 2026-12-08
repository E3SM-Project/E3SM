def apply(config, settings):
    if settings.mpilib != "mpi-serial":
        config["CMAKE_C_COMPILER"] = "cc"
        config["CMAKE_CXX_COMPILER"] = "CC"
        config["CMAKE_Fortran_COMPILER"] = "ftn"
    config["CONFIG_ARGS"] += " --host=cray"

    # Intel LLVM (ifx) 2025 or newer: this is the Intel 2025.3 sanitization workaround
    if settings.compiler_version >= (2025, 0):
        config["CMAKE_Fortran_FLAGS_DEBUG"] += " -check nouninit"

    # " -qno-opt-dynamic-align" is not used
    config["CMAKE_Fortran_FLAGS_RELEASE"] += " -g -traceback"
    config["CMAKE_Fortran_FLAGS"] += " -DHAVE_ERF_INTRINSICS"
    config["CMAKE_Fortran_FLAGS_DEBUG"] += " -fpe0 -init=snan,arrays"

    config["component"]["gptl"]["CPPDEFS"] += " -DHAVE_NANOTIME -DBIT64 -DHAVE_SLASHPROC -DHAVE_GETTIMEOFDAY"
    config["component"]["cice"]["CMAKE_Fortran_FLAGS_DEBUG"] += " -init=nosnan,arrays"
