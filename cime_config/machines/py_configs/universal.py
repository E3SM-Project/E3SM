# Layer 1/4, always applied. Layers: universal -> <compiler> -> <machine> -> <machine>_<compiler>
# (see share/build/machine_config.py); each file defines apply(config, settings).
# Missing layers are skipped, later layers override/extend earlier ones.
# Python bools become CMake BOOLs, everything else is a STRING.


def apply(config, settings):
    config["CMAKE_BUILD_TYPE"] = "DEBUG" if settings.debug else "RELEASE"
    config["Kokkos_ENABLE_SERIAL"] = True
    config["Kokkos_ENABLE_OPENMP"] = settings.threaded
    config["Kokkos_ENABLE_DEPRECATED_CODE_4"] = False
    config["Kokkos_ENABLE_EXPLICIT_INSTANTIATION"] = False
    config["HAS_F2008_CONTIGUOUS"] = False
    config["E3SM_LINK_WITH_FORTRAN"] = False

    # Do not use any automatic settings for these
    for lang in ("Fortran", "C", "CXX"):
        for suffix in ("", "_DEBUG", "_RELEASE"):
            config[f"CMAKE_{lang}_FLAGS{suffix}"] = ""
    config["CMAKE_Fortran_FORMAT_FIXED_FLAG"] = ""
    config["CMAKE_Fortran_FORMAT_FREE_FLAG"] = ""
