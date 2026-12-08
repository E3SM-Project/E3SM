"""
Resolve E3SM machine/compiler python configs into one dictionary of values, which is
either written as a CMake initial-cache file (`cmake -C <file>`) or read by name
by the buildlibs that compose their own command lines.

Config files live in cime_config/machines/py_configs. Each defines
apply(config, settings), and they are applied in this order (missing files are
skipped, later layers override/extend earlier ones):

    universal.py -> <compiler>.py -> <machine>.py -> <machine>_<compiler>.py

config is a dict of the CMake variables. A variable that was not set reads as "", so
`config["CMAKE_C_FLAGS"] += " -foo"` always works. Python bools are CMake BOOLs,
everything else is a STRING. config["component"]["csm_share"]["CMAKE_C_FLAGS"] += ...
adds to a variable for one component only: it is stored as
E3SM_COMP_csm_share_APPEND_CMAKE_C_FLAGS, which components/cmake/component_flags.cmake
appends to CMAKE_C_FLAGS when it sets up that component, and which machine_dict
applies for the buildlibs. A layer can start from another one by importing it,
e.g. gnugpu.py does `from gnu import apply as apply_gnu`.

settings has: machine, compiler, threaded, mpilib, debug, arch (e.g. "x86_64"), and
compiler_version, a tuple of ints (compare with `>= (10,)`) that is only queried from
the compiler (CMAKE_Fortran_COMPILER, so set that first) if a layer reads it.

The cache file only has plain (non-FORCE) entries, so -D options win over it.
Run this file as a script to print the final values of a configuration.
"""

import argparse
import fnmatch
import importlib.util
import logging
import platform
import re
import subprocess
import sys
from collections import defaultdict
from importlib.machinery import PathFinder
from pathlib import Path

from CIME.utils import expect

logger = logging.getLogger(__name__)

DEFAULT_CONFIG_DIR = (
    Path(__file__).resolve().parents[2] / "cime_config" / "machines" / "py_configs"
)

_COMP_RE = re.compile(r"^E3SM_COMP_(.+?)_APPEND_(.+)$")


###############################################################################
def detect_compiler_version(exe):
###############################################################################
    out = subprocess.run([exe, "--version"], capture_output=True, text=True, check=True).stdout
    m = re.search(r"\d+(\.\d+)+", out)
    expect(m, f"Could not parse a version from '{exe} --version'")
    return tuple(int(x) for x in m.group(0).split("."))


###############################################################################
class CMakeVariables(dict):
###############################################################################
    """The CMake variables of a configuration: unset ones read as ""."""
    def __missing__(self, key):
        if key == "component":  # config["component"]["gptl"]["CPPDEFS"] += " -DFOO"
            self[key] = defaultdict(lambda: defaultdict(str))
            return self[key]
        return ""


###############################################################################
class Settings:
###############################################################################
    def __init__(self, machine, compiler, threaded, mpilib, debug, arch, compiler_version, values):
        self.machine, self.compiler, self.mpilib = machine, compiler, mpilib
        self.threaded, self.debug = bool(threaded), bool(debug)
        self.arch = arch or platform.machine()
        self._compiler_version, self._values = compiler_version, values

    @property
    def compiler_version(self):
        """Tuple of ints. Only queried (once) from the compiler if a layer reads it."""
        if self._compiler_version is None:
            fc = self._values["CMAKE_Fortran_COMPILER"]
            expect(fc, "compiler_version needed, but CMAKE_Fortran_COMPILER has not been set yet")
            self._compiler_version = detect_compiler_version(fc)
        return self._compiler_version


###############################################################################
def resolve(machine, compiler, threaded, mpilib, compiler_version=None, arch=None,
            debug=False, config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """
    Returns a dict NAME -> str (or bool). Layer files that do not exist are skipped, with a message.
    compiler_version (a tuple of ints) is queried from the compiler if None, but only if
    a layer reads settings.compiler_version.
    """
    values = CMakeVariables()
    settings = Settings(machine, compiler, threaded, mpilib, debug, arch, compiler_version, values)

    # The layer files are modules: while they run, config_dir is in sys.path, so that one
    # can start from another (gnugpu.py does `from gnu import apply as apply_gnu`).
    sys.path.insert(0, str(config_dir))
    for name in ["universal", compiler, machine, f"{machine}_{compiler}"]:
        # Look in config_dir only, so a layer that does not exist is skipped, and cannot
        # be mistaken for some installed module of the same name (e.g. mappy)
        spec = PathFinder.find_spec(name, [str(config_dir)])
        if spec is None:
            logger.info("No machine config layer %s.py in %s", name, config_dir)
            continue
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module.apply(values, settings)
    sys.path.remove(str(config_dir))

    # config["component"][comp][var] -> E3SM_COMP_<comp>_APPEND_<var>, which is how they are
    # stored in the cache
    for comp, additions in values.pop("component", {}).items():
        for var, val in additions.items():
            if val.strip():
                values[f"E3SM_COMP_{comp}_APPEND_{var}"] = val

    return {k: v.strip() if isinstance(v, str) else v for k, v in values.items()}


###############################################################################
def machine_dict(values, component):
###############################################################################
    """
    The resolved values as seen by one component, for the buildlibs that compose their
    own command lines: its additions are folded in, a variable that is not set reads as
    "", and BOOLs are "TRUE"/"FALSE".
    """
    result = defaultdict(str)
    for name, val in values.items():
        if not _COMP_RE.match(name):
            result[name] = ("TRUE" if val else "FALSE") if isinstance(val, bool) else val
    for name, val in values.items():
        m = _COMP_RE.match(name)
        if m and m.group(1) == component:
            result[m.group(2)] = f"{result[m.group(2)]} {val}".strip()
    return result


###############################################################################
def to_cache_script(values, select=None):
###############################################################################
    """CMake script of plain cache entries; select: optional fnmatch globs of names to emit."""
    lines = ["# Generated by share/build/machine_config.py -- DO NOT EDIT.",
             # lets the CMakeLists know not to include the case's Macros.cmake
             'set(E3SM_MACHINE_CONFIG ON CACHE BOOL "E3SM machine config comes from py_configs")']
    for name, val in values.items():
        if select is not None and not any(fnmatch.fnmatchcase(name, g) for g in select):
            continue
        if isinstance(val, bool):
            lines.append(f'set({name} "{"ON" if val else "OFF"}" CACHE BOOL "E3SM machine config")')
        else:
            esc = val.replace("\\", "\\\\").replace('"', '\\"').replace("$", "\\$")
            lines.append(f'set({name} "{esc}" CACHE STRING "E3SM machine config")')
    return "\n".join(lines) + "\n"


###############################################################################
def to_text(values):
###############################################################################
    """Readable dump of the final values."""
    lines = [f"{name} = {val!r}" for name, val in sorted(values.items())]
    return "\n".join(lines) + "\n"


###############################################################################
def resolve_for_case(case, config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """
    Resolve for a CIME case (only needs get_value() and get_build_threaded()). Must be
    called with the module environment loaded, since the compiler may be queried.
    """
    return resolve(
        machine=case.get_value("MACH"),
        compiler=case.get_value("COMPILER"),
        threaded=case.get_build_threaded(),
        mpilib=case.get_value("MPILIB"),
        debug=bool(case.get_value("DEBUG")),
        config_dir=config_dir,
    )


###############################################################################
def main():
###############################################################################
    p = argparse.ArgumentParser(description="Print the final machine config values")
    p.add_argument("--machine", required=True)
    p.add_argument("--compiler", required=True)
    p.add_argument("--mpilib", default="openmpi")
    p.add_argument("--threaded", action="store_true")
    p.add_argument("--debug", action="store_true")
    p.add_argument("--arch", default=None, help="default: this host's")
    p.add_argument("--compiler-version", default=None, help="e.g. 13.2.0 (default: queried from the Fortran compiler)")
    p.add_argument("--cache", action="store_true", help="print the cmake cache script instead")
    a = p.parse_args()
    cv = tuple(int(x) for x in a.compiler_version.split(".")) if a.compiler_version else None
    values = resolve(a.machine, a.compiler, a.threaded, a.mpilib, cv, a.arch, a.debug)
    print((to_cache_script if a.cache else to_text)(values), end="")


if __name__ == "__main__":
    main()
