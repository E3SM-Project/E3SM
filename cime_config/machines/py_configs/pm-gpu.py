# Kokkos settings for Perlmutter GPU nodes (NVIDIA A100), with the CUDA backend.
# These used to come from EKAT's cmake/machine-files/pm-gpu.cmake.
def apply(config, settings):
    config["Kokkos_ARCH_AMPERE80"] = True
    config["Kokkos_ENABLE_CUDA"] = True
    config["Kokkos_ENABLE_CUDA_LAMBDA"] = True
    config["Kokkos_ENABLE_AGGRESSIVE_VECTORIZATION"] = False
    config["Kokkos_ENABLE_OPENMP"] = False
    config["CMAKE_CUDA_ARCHITECTURES"] = "80"
