# Kokkos settings: A100 arch, CUDA backend (Serial is always enabled)
set(Kokkos_ARCH_AMPERE80 ON)
set(Kokkos_ENABLE_CUDA ON)
set(Kokkos_ENABLE_CUDA_LAMBDA ON)
set(Kokkos_ENABLE_OPENMP OFF)
set(Kokkos_ENABLE_AGGRESSIVE_VECTORIZATION OFF)
set(Kokkos_ENABLE_DEPRECATED_CODE_4 OFF)
set(Kokkos_ENABLE_EXPLICIT_INSTANTIATION OFF)
# This var is needed by relatively recent CMake when CUDA language is enabled
# If not defined, CMake issues a warning
set(KOKKOS_BUILD_CMAKE_CUDA_ARCHITECTURES 80)
