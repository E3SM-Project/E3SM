# CMake initial cache file for cech (NVIDIA GB200 Grace-Blackwell)
#
# Inherit common cech settings (aarch64 check, compilers, -tp=grace, -nonvmalloc)
# from cime_config/machines/cmake_macros/cech.cmake.
INCLUDE ("${CMAKE_CURRENT_LIST_DIR}/../../../../cime_config/machines/cmake_macros/cech.cmake")

SET (CMAKE_Fortran_COMPILER "${MPIFC}"  CACHE FILEPATH "")
SET (CMAKE_C_COMPILER       "${MPICC}"  CACHE FILEPATH "")
SET (CMAKE_CXX_COMPILER     "${MPICXX}" CACHE FILEPATH "")

# Detect whether the active MPI Fortran wrapper is GNU (gfortran) or NVHPC (nvfortran)
EXECUTE_PROCESS(
    COMMAND "${MPIFC}" --version
    OUTPUT_VARIABLE _CECH_MPIFC_OUT
    ERROR_VARIABLE  _CECH_MPIFC_ERR
    RESULT_VARIABLE _CECH_MPIFC_RES
)
STRING(STRIP "${_CECH_MPIFC_OUT}\n${_CECH_MPIFC_ERR}" _CECH_MPIFC_RAW)
STRING(REGEX MATCH "^[^\n]*" _CECH_MPIFC_SUMMARY "${_CECH_MPIFC_RAW}")
IF (_CECH_MPIFC_SUMMARY MATCHES "gfortran|GNU")
    SET (CECH_COMPILER_TYPE "GNU" CACHE STRING "Detected compiler on cech")
    MESSAGE(STATUS "cech.cmake: Detected GNU compiler (${_CECH_MPIFC_SUMMARY})")
ELSE()
    SET (CECH_COMPILER_TYPE "NVHPC" CACHE STRING "Detected compiler on cech")
    MESSAGE(STATUS "cech.cmake: Detected NVHPC compiler (${_CECH_MPIFC_SUMMARY})")
ENDIF()

IF (CECH_COMPILER_TYPE STREQUAL "GNU")
    SET (NETCDF_DIR           "/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/netcdf"  CACHE FILEPATH "")
    SET (NetCDF_C_PATH        "/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/netcdf"  CACHE STRING   "")
    SET (NetCDF_Fortran_PATH  "/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/netcdf"  CACHE STRING   "")
    SET (PNETCDF_DIR          "/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/pnetcdf" CACHE FILEPATH "")
    SET (PnetCDF_C_PATH       "/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/pnetcdf" CACHE STRING   "")
    SET (PnetCDF_Fortran_PATH "/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/pnetcdf" CACHE STRING   "")
    SET (HDF5_PATH            "/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/hdf5"    CACHE STRING   "")
    SET (WITH_PNETCDF         TRUE                                                    CACHE BOOL     "")
    SET (WITH_HDF5            TRUE                                                    CACHE BOOL     "")
    SET (_NVPL_BLAS_LIB       "/software/nersc-pe/gb200-ib-rocky10.2-nersc-gnu/0.6.0/install/linux-neoverse_v2/nvpl-blas-0.6.0-ptozsqyd7cyvbozk4j7tg7jkokkgbphk/lib")
    SET (_NVPL_LAPACK_LIB     "/software/nersc-pe/gb200-ib-rocky10.2-nersc-gnu/0.6.0/install/linux-neoverse_v2/nvpl-lapack-0.4.0.1-4kkgrwhjbns7q4xocqrb255zyxk5iyko/lib")
    SET (BLAS_LIBRARIES       "${_NVPL_BLAS_LIB}/libnvpl_blas_lp64_seq.so;${_NVPL_BLAS_LIB}/libnvpl_blas_core.so" CACHE STRING "" FORCE)
    SET (LAPACK_LIBRARIES     "${_NVPL_LAPACK_LIB}/libnvpl_lapack_lp64_seq.so;${_NVPL_LAPACK_LIB}/libnvpl_lapack_core.so;${_NVPL_BLAS_LIB}/libnvpl_blas_lp64_seq.so;${_NVPL_BLAS_LIB}/libnvpl_blas_core.so" CACHE STRING "" FORCE)
ELSE()
    SET (NETCDF_DIR           "/global/homes/n/ndk/e3sm/3rdparty/compute/netcdf"  CACHE FILEPATH "")
    SET (NetCDF_C_PATH        "/global/homes/n/ndk/e3sm/3rdparty/compute/netcdf"  CACHE STRING   "")
    SET (NetCDF_Fortran_PATH  "/global/homes/n/ndk/e3sm/3rdparty/compute/netcdf"  CACHE STRING   "")
    SET (PNETCDF_DIR          "/global/homes/n/ndk/e3sm/3rdparty/compute/pnetcdf" CACHE FILEPATH "")
    SET (PnetCDF_C_PATH       "/global/homes/n/ndk/e3sm/3rdparty/compute/pnetcdf" CACHE STRING   "")
    SET (PnetCDF_Fortran_PATH "/global/homes/n/ndk/e3sm/3rdparty/compute/pnetcdf" CACHE STRING   "")
    SET (HDF5_PATH            "/global/homes/n/ndk/e3sm/3rdparty/compute/hdf5"    CACHE STRING   "")
    SET (WITH_PNETCDF         TRUE                                                CACHE BOOL     "")
    SET (WITH_HDF5            TRUE                                                CACHE BOOL     "")
ENDIF()

# for standalone HOMME builds:
SET (CPRNC_DIR /global/homes/n/ndk/e3sm/tools/cprnc CACHE FILEPATH "")

SET (HOMMEXX_BFB_TESTING      FALSE   CACHE BOOL "")
SET (BUILD_HOMME_PREQX_KOKKOS TRUE    CACHE BOOL "")
SET (BUILD_HOMME_THETA_KOKKOS TRUE    CACHE BOOL "")
SET (HOMME_TESTING_PROFILE    "short" CACHE STRING "")

SET (HOMME_FIND_BLASLAPACK TRUE CACHE BOOL "")

IF (CECH_COMPILER_TYPE STREQUAL "GNU")
    IF (HOMMEXX_BFB_TESTING)
        SET (ADD_Fortran_FLAGS "-DFORTRANUNDERSCORE -DNO_R16 -DCPRGNU -fconvert=big-endian -ffree-line-length-none -ffixed-line-length-none -fallow-argument-mismatch -mcpu=neoverse-v2 -fbacktrace -ffp-contract=off -O0" CACHE STRING "")
        SET (ADD_C_FLAGS       "-DFORTRANUNDERSCORE -DNO_R16 -DCPRGNU -mcpu=neoverse-v2 -std=gnu17 -ffp-contract=off -O0" CACHE STRING "")
        SET (ADD_CXX_FLAGS     "-DTHRUST_IGNORE_CUB_VERSION_CHECK -DFORTRANUNDERSCORE -DNO_R16 -DCPRGNU -mcpu=neoverse-v2 -ffp-contract=off -Wno-template-body -O0" CACHE STRING "")
    ELSE()
        SET (ADD_Fortran_FLAGS "-DFORTRANUNDERSCORE -DNO_R16 -DCPRGNU -fconvert=big-endian -ffree-line-length-none -ffixed-line-length-none -fallow-argument-mismatch -mcpu=neoverse-v2" CACHE STRING "")
        SET (ADD_C_FLAGS       "-DFORTRANUNDERSCORE -DNO_R16 -DCPRGNU -mcpu=neoverse-v2 -std=gnu17" CACHE STRING "")
        SET (ADD_CXX_FLAGS     "-DTHRUST_IGNORE_CUB_VERSION_CHECK -DFORTRANUNDERSCORE -DNO_R16 -DCPRGNU -mcpu=neoverse-v2 -Wno-template-body" CACHE STRING "")
    ENDIF()
    SET (ADD_LINKER_FLAGS  "-lstdc++ -L/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/hdf5/lib -lhdf5_hl -lhdf5" CACHE STRING "")
ELSE()
    IF (HOMMEXX_BFB_TESTING)
        SET (ADD_Fortran_FLAGS "-i4 -Mstack_arrays -Mextend -byteswapio -Mnoflushz -DHAVE_IEEE_ARITHMETIC -Mallocatable=03 -DNO_R16 -traceback -DCPRNVIDIA -DFORTRANUNDERSCORE${CMAKE_Fortran_FLAGS} -noacc -Mnofma -O0 -Mnovect -Kieee" CACHE STRING "")
        SET (ADD_C_FLAGS       "-DFORTRANUNDERSCORE -DNO_R16 -DCPRNVIDIA${CMAKE_C_FLAGS} -noacc -Mnofma -O0 -Mnovect -Kieee" CACHE STRING "")
        SET (ADD_CXX_FLAGS     "-DTHRUST_IGNORE_CUB_VERSION_CHECK -DFORTRANUNDERSCORE -DNO_R16 -DCPRNVIDIA${CMAKE_CXX_FLAGS} -noacc -Mnofma -O0 -Mnovect -Kieee" CACHE STRING "")
    ELSE()
        SET (ADD_Fortran_FLAGS "-i4 -Mstack_arrays -Mextend -byteswapio -Mflushz -Kieee -DHAVE_IEEE_ARITHMETIC -Mallocatable=03 -DNO_R16 -traceback -DCPRNVIDIA -DFORTRANUNDERSCORE${CMAKE_Fortran_FLAGS} -noacc -O2" CACHE STRING "")
        SET (ADD_C_FLAGS       "-DFORTRANUNDERSCORE -DNO_R16 -DCPRNVIDIA${CMAKE_C_FLAGS} -noacc -Kieee -O2 -Mnovect" CACHE STRING "")
        SET (ADD_CXX_FLAGS     "-DTHRUST_IGNORE_CUB_VERSION_CHECK -DFORTRANUNDERSCORE -DNO_R16 -DCPRNVIDIA${CMAKE_CXX_FLAGS} -noacc -Kieee -O2 -Mnovect" CACHE STRING "")
    ENDIF()
    SET (ADD_LINKER_FLAGS  "-Wl,--allow-multiple-definition -lstdc++${CMAKE_EXE_LINKER_FLAGS} -noacc -lacchost -L/global/homes/n/ndk/e3sm/3rdparty/compute/hdf5/lib -lhdf5_hl -lhdf5" CACHE STRING "")

    # Prevent CMake's default NVHPC Debug flags (-g -O0 -Mbounds / -g -O0) from
    # being appended after ADD_*_FLAGS when CMAKE_BUILD_TYPE=Debug (HOMME_D).
    # SetCompilerFlags.cmake already prepends -g, and -Mbounds inserts pgf90_subchk64
    # calls on every subscript causing a ~46x Fortran slowdown and Slurm timeouts.
    SET (CMAKE_Fortran_FLAGS_DEBUG "" CACHE STRING "")
    SET (CMAKE_C_FLAGS_DEBUG       "" CACHE STRING "")
    SET (CMAKE_CXX_FLAGS_DEBUG     "" CACHE STRING "")
ENDIF()

SET (HOMMEXX_EXEC_SPACE CUDA CACHE STRING "")
SET (HOMMEXX_CUDA_MIN_BLOCKS "3" CACHE STRING "")
SET (HOMMEXX_CUDA_MAX_WARP_PER_TEAM 8 CACHE STRING "")

SET (BUILD_HOMME_WITHOUT_PIOLIBRARY FALSE CACHE BOOL "")


SET (Kokkos_ENABLE_OPENMP OFF CACHE BOOL "")
SET (Kokkos_ENABLE_SERIAL ON CACHE BOOL "")
SET (Kokkos_ENABLE_CUDA ON CACHE BOOL "")
SET (Kokkos_ENABLE_CUDA_LAMBDA ON CACHE BOOL "")
SET (Kokkos_ARCH_BLACKWELL100 ON CACHE BOOL "")
SET (CMAKE_CUDA_ARCHITECTURES "100" CACHE STRING "")
SET (Kokkos_ENABLE_IMPL_CUDA_MALLOC_ASYNC OFF CACHE BOOL "")
SET (Kokkos_ENABLE_EXPLICIT_INSTANTIATION OFF CACHE BOOL "")

SET (CXXLIB_SUPPORTED_CACHE FALSE CACHE BOOL "")

SET (ENABLE_OPENMP OFF CACHE BOOL "")
SET (ENABLE_COLUMN_OPENMP OFF CACHE BOOL "")
SET (ENABLE_HORIZ_OPENMP OFF CACHE BOOL "")

SET (CMAKE_VERBOSE_MAKEFILE ON CACHE BOOL "")

SET (USE_NUM_PROCS 4 CACHE STRING "") # only default

GET_FILENAME_COMPONENT(CECH_AFFINITY_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/../../../../cime_config/machines/scripts/cech_set_affinity.sh" ABSOLUTE)
SET (MPIEXEC_EXECUTABLE "srun" CACHE FILEPATH "")
SET (MPIEXEC_PREFLAGS "--mpi=pmix -K -c 36 --cpu-bind=cores -m block:block ${CECH_AFFINITY_SCRIPT}" CACHE STRING "")
SET (HOMME_TESTING_TIMELIMIT 1800 CACHE STRING "")
