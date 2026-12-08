from CIME.utils import run_bld_cmd_ensure_logging
from pathlib import Path
from machine_config import machine_dict, resolve_for_case, to_cache_script

###############################################################################
def get_machine_config(case, comp_name):
###############################################################################
    """
    Machine config for comp_name (the global values plus that component's additions),
    for consumers that compose their own command lines (autoconf configure, ...):
    cfg["CMAKE_Fortran_FLAGS"], cfg["CMAKE_C_COMPILER"], ... Unset variables
    read as "". CMAKE_{Fortran,C,CXX}_COMPILER are the MPI compilers (the serial ones
    for mpi-serial).
    """
    values = resolve_for_case(case)
    return machine_dict(values, comp_name)

###############################################################################
def write_machine_cache(case, name="all", select=None):
###############################################################################
    """
    Write the machine config as a cmake cache file in the case's Buildconf/machine_cache
    and return its path, to be given to cmake as `-C <path>` (after any -D options, so
    that they win). One file serves all components: per-component additions are
    namespaced entries, applied by the component's own cmake setup.
    name: the file name, without extension (use a different one for each distinct selection)
    select: optional list of globs, to only put matching variables in the cache
    """
    values = resolve_for_case(case)
    path = Path(case.get_value("CASEROOT")) / "Buildconf" / "machine_cache" / f"{name}.cmake"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(to_cache_script(values, select))
    return path

###############################################################################
def config_if_not_configured(name, bldroot, cmd, log_obj, is_cmake=True):
###############################################################################
    check_file = Path(bldroot) / ("CMakeCache.txt" if is_cmake else "config.status")
    # Don't re-run config if it has already been called
    if not check_file.exists():
        log_obj.info(f"Configuring {name} in {bldroot}")
        run_bld_cmd_ensure_logging(cmd, log_obj, from_dir=bldroot)
    else:
        log_obj.info(f"{name} appears to have been configured already in {bldroot}, skipping CMake")
