#!/usr/bin/env python3
"""
Check that the YAML configs resolve to the same values as the legacy
cmake_macros files, by evaluating the legacy files with `cmake -P`.

    python3 share/build/test_yaml_config.py [machine compiler]   (default: mappy gnu)

Legacy KOKKOS_OPTIONS strings are translated to Kokkos_* variables, mirroring
what buildlib.ekat does with them (including OPENMP=Off for non-threaded).
"""

import itertools
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import yaml_config as yc  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
MACROS = ROOT / "cime_config" / "machines" / "cmake_macros"
# Variables we preset to emulate what CIME/CMake provide to the macros
PRESET = {"compile_threaded", "CMAKE_SYSTEM_PROCESSOR", "CMAKE_Fortran_COMPILER_VERSION",
          "COMP_NAME", "MPILIB", "DEBUG"}
POST_PROCESS = MACROS / "post_process.cmake"


def legacy_layers(machine, compiler):
    names = ["universal", compiler, machine, f"{machine}_{compiler}"]
    return [MACROS / f"{n}.cmake" for n in names if (MACROS / f"{n}.cmake").is_file()]


def eval_legacy(machine, compiler, threaded, arch, version, component, mpilib, debug, tmp):
    out = Path(tmp) / "out.txt"
    script = Path(tmp) / "drv.cmake"
    # Same include order as the case's Macros.cmake: the layers, then post_process
    incs = "\n".join(f'include("{f}")' for f in legacy_layers(machine, compiler) + [POST_PROCESS])
    script.write_text(f"""
cmake_minimum_required(VERSION 3.18)
set(compile_threaded {"TRUE" if threaded else "FALSE"})
set(CMAKE_SYSTEM_PROCESSOR {arch})
set(CMAKE_Fortran_COMPILER_VERSION {version})
set(COMP_NAME {component})
set(MPILIB {mpilib})
set(DEBUG {"TRUE" if debug else "FALSE"})
get_cmake_property(before VARIABLES)
{incs}
get_cmake_property(after VARIABLES)
file(WRITE "{out}" "")
foreach(n IN LISTS after)
  if (NOT n IN_LIST before)
    file(APPEND "{out}" "${{n}}\\t${{${{n}}}}\\n")
  endif()
endforeach()
""")
    r = subprocess.run(["cmake", "-P", str(script)], capture_output=True, text=True,
                       env={**os.environ, "SEMS_PFUNIT_ROOT": "/pfunit"})
    if r.returncode != 0:
        raise RuntimeError(f"cmake -P failed:\n{r.stderr}")
    res = {}
    for line in out.read_text().splitlines():
        k, _, v = line.partition("\t")
        res[k] = v.strip()
    return res


def norm_bool(v):
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    return {"ON": "TRUE", "TRUE": "TRUE", "OFF": "FALSE", "FALSE": "FALSE"}.get(v.upper(), v)


# Kokkos settings from EKAT's machine files (externals/ekat at the commit pinned in
# E3SM when this was written: cmake/machine-files/<mach>.cmake, which includes
# kokkos/generic.cmake plus an arch and a backend file).
EKAT_MACH_FILE_KOKKOS = {
    "mappy": {"Kokkos_ARCH_ZEN2": "ON", "Kokkos_ENABLE_OPENMP": "ON",
              "Kokkos_ENABLE_AGGRESSIVE_VECTORIZATION": "ON",
              "Kokkos_ENABLE_DEPRECATED_CODE_4": "OFF",
              "Kokkos_ENABLE_EXPLICIT_INSTANTIATION": "OFF"},
}


def translate_kokkos_options(legacy, threaded, machine):
    opts = legacy.pop("KOKKOS_OPTIONS", "")
    if legacy.get("KOKKOS_USE_EKAT_MACH_FILE", "").upper() == "TRUE":
        # buildlib.ekat then ignores KOKKOS_OPTIONS and uses the ekat machine file
        legacy.update(EKAT_MACH_FILE_KOKKOS[machine])
        legacy["Kokkos_ENABLE_SERIAL"] = "On"  # -D from ekat_cmake_options
    else:
        for name, val in re.findall(r"-D(Kokkos_\w+)=(\w+)", opts):
            legacy[name] = val
    if not threaded:
        legacy["Kokkos_ENABLE_OPENMP"] = "Off"  # what buildlib.ekat does


def main():
    machine, compiler = (sys.argv[1:3] if len(sys.argv) >= 3 else ("mappy", "gnu"))
    os.environ["SEMS_PFUNIT_ROOT"] = "/pfunit"
    combos = list(itertools.product(
        (True, False),                              # threaded
        ("x86_64", "aarch64", "arm64"),             # arch
        ("9.4.0", "11.4.1"),                        # compiler version
        ("model", "gptl", "csm_share"),             # component
        ("openmpi", "mpi-serial"),                  # mpilib
        (True, False),                              # debug
    ))
    nfail = 0
    with tempfile.TemporaryDirectory() as tmp:
        for threaded, arch, ver, comp, mpilib, debug in combos:
            legacy = eval_legacy(machine, compiler, threaded, arch, ver, comp, mpilib, debug, tmp)
            translate_kokkos_options(legacy, threaded, machine)
            for k in list(legacy):
                # KOKKOS_USE_EKAT_MACH_FILE is intentionally not part of the yaml configs
                if k in PRESET or k in ("before", "after", "n", "KOKKOS_USE_EKAT_MACH_FILE") or k.startswith(
                        ("CMAKE_MATCH", "CMAKE_PARENT", "CMAKE_CURRENT")):
                    legacy.pop(k)
            values, _, _ = yc.resolve(machine, compiler, threaded, mpilib, comp, ver, arch, debug)
            new = {k: norm_bool(v) if t == "BOOL" else yc.expand_env(v) for k, (v, t) in values.items()}
            legacy = {k: norm_bool(v) if k.startswith(("Kokkos_", "KOKKOS_", "HAS_", "E3SM_")) else v
                      for k, v in legacy.items()}
            # whitespace runs are irrelevant (e.g. cmake appends " ${CPPDEFS_DEBUG}", which has a
            # leading space itself)
            legacy = {k: " ".join(v.split()) for k, v in legacy.items()}
            new = {k: " ".join(v.split()) for k, v in new.items()}
            label = f"threaded={threaded} arch={arch} ver={ver} comp={comp} mpilib={mpilib} debug={debug}"
            diffs = [(k, legacy.get(k), new.get(k)) for k in sorted(set(legacy) | set(new))
                     if legacy.get(k) != new.get(k)]
            if diffs:
                nfail += 1
                print(f"FAIL {label}")
                for k, o, n in diffs:
                    print(f"    {k}: legacy={o!r} yaml={n!r}")
    print(f"{len(combos) - nfail}/{len(combos)} contexts identical for {machine}/{compiler}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
