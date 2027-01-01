# cech_gnu.cmake: GNU CPU settings on cech (NVIDIA Grace aarch64)

if (COMP_NAME STREQUAL gptl)
  string(APPEND CPPDEFS " -DBIT64 -DHAVE_SLASHPROC -DHAVE_GETTIMEOFDAY")
endif()

# GCC 15 defaults to -std=gnu23, which rejects older K&R C declarations in E3SM
string(APPEND CMAKE_C_FLAGS         " -mcpu=neoverse-v2 -std=gnu17")
string(APPEND CMAKE_CXX_FLAGS       " -mcpu=neoverse-v2")
string(APPEND CMAKE_Fortran_FLAGS   " -mcpu=neoverse-v2")

string(APPEND CMAKE_C_FLAGS_RELEASE       " -O2")
string(APPEND CMAKE_CXX_FLAGS_RELEASE     " -O2")
string(APPEND CMAKE_Fortran_FLAGS_RELEASE " -O2")

string(APPEND KOKKOS_OPTIONS " -DKokkos_ARCH_ARMV9_GRACE=On")
set(KOKKOS_USE_EKAT_MACH_FILE "FALSE")

set(MPICC "mpicc")
set(MPICXX "mpicxx")
set(MPIFC "mpifort")
set(SCC "gcc")
set(SCXX "g++")
set(SFC "gfortran")

# Use NVIDIA Grace-tuned NVPL BLAS/LAPACK (lock-free sequential LP64) instead of
# Spack openblas (which was built with threads=none + locking=true and causes
# severe pthread_mutex_lock contention in 36-thread OpenMP ELM dgbsv calls).
set(_NVPL_BLAS_LIB "/software/nersc-pe/gb200-ib-rocky10.2-nersc-gnu/0.6.0/install/linux-neoverse_v2/nvpl-blas-0.6.0-ptozsqyd7cyvbozk4j7tg7jkokkgbphk/lib")
set(_NVPL_LAPACK_LIB "/software/nersc-pe/gb200-ib-rocky10.2-nersc-gnu/0.6.0/install/linux-neoverse_v2/nvpl-lapack-0.4.0.1-4kkgrwhjbns7q4xocqrb255zyxk5iyko/lib")
set(BLAS_LIBRARIES "${_NVPL_BLAS_LIB}/libnvpl_blas_lp64_seq.so;${_NVPL_BLAS_LIB}/libnvpl_blas_core.so" CACHE STRING "NVPL BLAS libraries" FORCE)
set(LAPACK_LIBRARIES "${_NVPL_LAPACK_LIB}/libnvpl_lapack_lp64_seq.so;${_NVPL_LAPACK_LIB}/libnvpl_lapack_core.so;${_NVPL_BLAS_LIB}/libnvpl_blas_lp64_seq.so;${_NVPL_BLAS_LIB}/libnvpl_blas_core.so" CACHE STRING "NVPL LAPACK libraries" FORCE)
string(APPEND CMAKE_EXE_LINKER_FLAGS " -L/global/homes/n/ndk/e3sm/3rdparty/compute-gnu/hdf5/lib -lhdf5_hl -lhdf5 -Wl,-rpath,${_NVPL_LAPACK_LIB} -Wl,-rpath,${_NVPL_BLAS_LIB}")
