import os


def apply(config, settings):
    mpich = settings.mpilib == "mpich"

    config["USE_CUDA"] = True
    config["Kokkos_ENABLE_IMPL_CUDA_MALLOC_ASYNC"] = False
    config["CPPDEFS"] += " -DGPU"
    config["CPPDEFS"] += " -DTHRUST_IGNORE_CUB_VERSION_CHECK"
    config["CMAKE_C_FLAGS_RELEASE"] += " -O2"
    config["CMAKE_Fortran_FLAGS_RELEASE"] += " -O2"

    if mpich:
        config["CONFIG_ARGS"] += " --host=cray"
        config["CMAKE_CUDA_FLAGS"] += " -ccbin CC -O2 -arch sm_80 --use_fast_math"
    else:
        config["CMAKE_CUDA_FLAGS"] += " -ccbin mpicxx -O2 -arch sm_80 --use_fast_math"
        config["NetCDF_C_PATH"] = os.environ["NETCDF_PATH"]
        config["NetCDF_Fortran_PATH"] = os.environ["NETCDF_PATH"]
        config["BLA_VENDOR"] = "Cray"
        libsci = os.environ["CRAY_LIBSCI_PREFIX_DIR"] + "/lib/libsci_gnu.so"
        config["BLAS_LIBRARIES"] = libsci
        config["LAPACK_LIBRARIES"] = libsci

    # The Cray wrappers (also for the serial builds), or the MPI wrappers of openmpi
    cray = mpich or settings.mpilib == "mpi-serial"
    config["CMAKE_C_COMPILER"] = "cc" if cray else "mpicc"
    config["CMAKE_CXX_COMPILER"] = "CC" if cray else "mpicxx"
    config["CMAKE_Fortran_COMPILER"] = "ftn" if cray else "mpifort"

    config["component"]["gptl"]["CPPDEFS"] += " -DHAVE_NANOTIME -DBIT64 -DHAVE_SLASHPROC -DHAVE_GETTIMEOFDAY"
