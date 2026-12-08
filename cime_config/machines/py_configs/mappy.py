# Kokkos settings for mappy (AMD EPYC, Zen2). Valid for any compiler.
# These used to come from EKAT's cmake/machine-files/mappy.cmake.
def apply(config, settings):
    config["Kokkos_ARCH_ZEN2"] = True
    config["Kokkos_ENABLE_AGGRESSIVE_VECTORIZATION"] = True
