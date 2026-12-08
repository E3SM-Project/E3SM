# Kokkos settings for Perlmutter CPU nodes (AMD Milan, Zen3), with the OpenMP backend
# (enabled for threaded builds in universal.py).
# These used to come from EKAT's cmake/machine-files/pm-cpu.cmake.
def apply(config, settings):
    config["Kokkos_ARCH_ZEN3"] = True
    config["Kokkos_ENABLE_AGGRESSIVE_VECTORIZATION"] = True
