def apply(config, settings):
    config["HAS_F2008_CONTIGUOUS"] = True
    config["E3SM_LINK_WITH_FORTRAN"] = True
    serial = settings.mpilib == "mpi-serial"
    config["CMAKE_C_COMPILER"] = "icx" if serial else "mpicc"
    config["CMAKE_CXX_COMPILER"] = "icpx" if serial else "mpicxx"
    config["CMAKE_Fortran_COMPILER"] = "ifx" if serial else "mpifort"

    if settings.threaded:
        for var in ("CMAKE_C_FLAGS", "CMAKE_Fortran_FLAGS", "CMAKE_CXX_FLAGS", "CMAKE_EXE_LINKER_FLAGS"):
            config[var] += " -qopenmp"

    config["CMAKE_C_FLAGS"] += " -fp-model=consistent"
    config["CMAKE_C_FLAGS_RELEASE"] += " -fp-model=consistent -O2 -debug minimal"
    config["CMAKE_C_FLAGS_DEBUG"] += " -fp-model=consistent -O0 -g"

    # EAMxx ignores generic CMAKE_CXX_FLAGS, includes CMAKE_CXX_FLAGS_[RELEASE,DEBUG]
    config["CMAKE_CXX_FLAGS"] += " -fp-model=consistent -fimf-use-svml=true"
    config["CMAKE_CXX_FLAGS_RELEASE"] += " -fp-model=consistent -fimf-use-svml=true -O2 -debug minimal"
    config["CMAKE_CXX_FLAGS_DEBUG"] += " -fp-model=consistent -fimf-use-svml=true -O0 -g"

    config["CMAKE_Fortran_FLAGS"] += " -traceback -convert big_endian -assume byterecl -ftz -assume realloc_lhs -fp-model=consistent -fimf-use-svml=true"
    config["CMAKE_Fortran_FLAGS_RELEASE"] += " -O2 -debug minimal"
    config["CMAKE_Fortran_FLAGS_DEBUG"] += " -O0 -g -check bounds -check pointers -check noarg_temp_created"

    config["CPPDEFS"] += " -DFORTRANUNDERSCORE -DNO_R16 -DCPRINTEL -DHAVE_SLASHPROC -DHIDE_MPI"
    config["CMAKE_Fortran_FORMAT_FIXED_FLAG"] += " -fixed -132"
    config["CMAKE_Fortran_FORMAT_FREE_FLAG"] += " -free"

    gcam = config["component"]["gcam"]
    gcam["CMAKE_EXE_LINKER_FLAGS"] += " -Wl,--no-relax"
    gcam["CMAKE_Fortran_FLAGS"] += " -mcmodel=medium"
    gcam["CMAKE_C_FLAGS"] += " -mcmodel=medium"
    gcam["CMAKE_CXX_FLAGS"] += " -DNDEBUG"
