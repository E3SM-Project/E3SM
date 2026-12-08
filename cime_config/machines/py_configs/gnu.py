def apply(config, settings):
    serial = settings.mpilib == "mpi-serial"
    config["CMAKE_C_COMPILER"] = "gcc" if serial else "mpicc"
    config["CMAKE_CXX_COMPILER"] = "g++" if serial else "mpicxx"
    config["CMAKE_Fortran_COMPILER"] = "gfortran" if serial else "mpif90"

    config["CPPDEFS"] += " -DFORTRANUNDERSCORE -DNO_R16 -DCPRGNU"
    if settings.debug:
        config["CPPDEFS"] += " -DYAKL_DEBUG"
    config["CMAKE_C_FLAGS_DEBUG"] += " -g -Wall -fcheck=bounds -ffpe-trap=invalid,zero,overflow"
    config["CMAKE_CXX_FLAGS_DEBUG"] += " -g -Wall"
    config["CMAKE_Fortran_FLAGS_DEBUG"] += " -g -Wall -fbacktrace -fcheck=bounds,pointer -ffpe-trap=invalid,zero,overflow"
    config["CMAKE_C_FLAGS_RELEASE"] += " -O"
    config["CMAKE_CXX_FLAGS_RELEASE"] += " -O"
    config["CMAKE_Fortran_FLAGS_RELEASE"] += " -O"
    config["CMAKE_Fortran_FORMAT_FIXED_FLAG"] += " -ffixed-form"
    config["CMAKE_Fortran_FORMAT_FREE_FLAG"] += " -ffree-form"

    if settings.arch == "aarch64":
        model = "small"
    elif settings.arch == "arm64":
        model = "large"
    else:
        model = "medium"
    config["CMAKE_C_FLAGS"] += f" -mcmodel={model}"
    config["CMAKE_Fortran_FLAGS"] += f" -mcmodel={model}"

    config["CMAKE_Fortran_FLAGS"] += " -fconvert=big-endian -ffree-line-length-none -ffixed-line-length-none"
    if settings.compiler_version >= (10,):
        config["CMAKE_Fortran_FLAGS"] += " -fallow-argument-mismatch"

    if settings.threaded:
        config["CMAKE_C_FLAGS"] += " -fopenmp"
        config["CMAKE_CXX_FLAGS"] += " -fopenmp"
        config["CMAKE_Fortran_FLAGS"] += " -fopenmp"
        config["CMAKE_EXE_LINKER_FLAGS"] += " -fopenmp"

    # Only for the csm_share sources
    config["component"]["csm_share"]["CMAKE_C_FLAGS"] += " -std=c99"
