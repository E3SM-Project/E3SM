set(Kokkos_ENABLE_OPENMP ON)
set(Kokkos_ARCH_SPR ON)

# Help find_package to find the correct BLAS (i.e., the MKL installations)
set (BLA_VENDOR "Intel10_64lp" CACHE STRING "")
