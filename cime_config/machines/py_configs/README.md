# Machine configs

Python replacement of `../cmake_macros`. For a case, `share/build/machine_config.py` applies
these files in order, and the result is a dictionary of CMake variables, which the shared-lib
buildlibs get as a cmake cache file (`cmake -C`) or read by name:

    universal.py -> <compiler>.py -> <machine>.py -> <machine>_<compiler>.py

A file that does not exist is skipped. Each file defines `apply(config, settings)`:

```python
def apply(config, settings):
    config["CMAKE_C_COMPILER"] = "gcc" if settings.mpilib == "mpi-serial" else "mpicc"
    config["CMAKE_C_FLAGS"] += " -mcmodel=medium"      # unset variables read as ""
    config["Kokkos_ENABLE_CUDA"] = True                # bools are CMake BOOLs
    if settings.compiler_version >= (10,):             # a tuple of ints
        config["CMAKE_Fortran_FLAGS"] += " -fallow-argument-mismatch"
    config["component"]["csm_share"]["CMAKE_C_FLAGS"] += " -std=c99"   # for csm_share only
```

`settings` has `machine`, `compiler`, `threaded`, `mpilib`, `debug`, `arch` and
`compiler_version` (it runs the Fortran compiler, so set `CMAKE_Fortran_COMPILER` before
reading it). A file can start from another one: `from gnu import apply as apply_gnu`.

To see the result for a configuration (all the values, or the cmake cache with `--cache`):

    python3 share/build/machine_config.py --machine mappy --compiler gnu --compiler-version 13.2.0
