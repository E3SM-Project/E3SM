#!/usr/bin/env python3
"""Test actual BGC restart methods and monthly carbon routines with NetCDF.

Run in the case compiler/NetCDF environment: python3 test_bgc_restart.py.
FC and NF_CONFIG override gfortran and nf-config. State type declarations,
restart methods, monthly routines and c2t are extracted from production source.
Serial NetCDF, calendar and unity-scaling fixtures replace PIO/MPI dependencies.
The full case restart test separately checks production restUtil and driver I/O.
"""

import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def extract(source, name):
    match = re.search(rf"^  subroutine {name}\b.*?^  end subroutine {name}\s*$",
                      source, re.MULTILINE | re.DOTALL | re.IGNORECASE)
    if match is None:
        raise RuntimeError(f"Cannot extract {name}")
    return match.group()


def main():
    here = Path(__file__).resolve().parent
    src = here.parents[1] / "src"
    fixture = (here / "bgc_restart_test.F90").read_text()
    modules = []
    for level, prefix in (("Topounit", "top"), ("Gridcell", "grc")):
        source = (src / f"data_types/{level}DataType.F90").read_text()
        types, routines = [], []
        for element, letter in (("carbon", "c"), ("nitrogen", "n"), ("phosphorus", "p")):
            name = f"{level.lower()}_{element}_state"
            match = re.search(rf"  type, public :: {name}\b(.*?)  end type {name}",
                              source, re.DOTALL)
            if match is None:
                raise RuntimeError(f"Cannot extract {name}")
            declarations = match.group(1).split("  contains")[0]
            method = f"{prefix}_{letter}s_restart"
            if f"Restart => {method}" not in match.group(1):
                raise RuntimeError(f"Missing Restart binding for {name}")
            types.append(f"type :: {name}\n{declarations}\ncontains\n"
                         f"procedure :: Restart => {method}\nend type\n")
            routines.append(extract(source, method))
        modules.append(
            f"module {level}DataType\nuse test_support\nimplicit none\n"
            + "\n".join(types) + "\ncontains\n" + "\n".join(routines) + "\nend module\n"
        )
    budget = (src / "biogeochem/CNPBudgetMod.F90").read_text()
    routines = "\n".join(extract(budget, name) for name in (
        "CBudget_SetBeginningMonthlyStates", "CBudget_SetEndingMonthlyStates"))
    average = (src / "main/subgridAveMod.F90").read_text()
    fixture = fixture.replace("! INSERT_STATE_MODULES", "\n".join(modules))
    fixture = fixture.replace("! INSERT_C2T", extract(average, "c2t_1d"))
    fixture = fixture.replace("! INSERT_MONTHLY_ROUTINES", routines)
    # Check that all three driver phases include each persistent state.
    driver = (src / "main/restFileMod.F90").read_text()
    for phase in ("define", "write", "read"):
        for state in ("top_cs", "top_ns", "top_ps", "c13_top_cs", "c14_top_cs",
                      "grc_cs", "grc_ns", "grc_ps", "c13_grc_cs", "c14_grc_cs"):
            pattern = rf"call {state}%Restart\(bounds, ncid, flag='{phase}'"
            if not re.search(pattern, driver, re.IGNORECASE):
                raise RuntimeError(f"Driver missing {state} {phase}")
    config = shlex.split(os.environ.get("NF_CONFIG", "nf-config"))
    flags = lambda arg: shlex.split(subprocess.check_output(config + [arg], text=True))
    with tempfile.TemporaryDirectory(prefix="elm-bgc-restart-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all",
               "-ffpe-trap=invalid,zero,overflow", "-O0", "-g"]
            + flags("--fflags") + [str(here / "netcdf_test_support.F90"), "test.F90", "-o", "test"] + flags("--flibs"),
            cwd=path, check=True,
        )
        subprocess.run([str(path / "test")], cwd=path, check=True)
        for mode, message in (("legacy", "Missing required restart field TOP_SEEDC"),
                              ("branch", "Missing required BGC restart field TOP_SEEDC")):
            result = subprocess.run([str(path / "test"), mode], cwd=path,
                                    capture_output=True, text=True)
            if result.returncode == 0 or message not in result.stdout:
                raise RuntimeError(f"{mode} restart not rejected:\n{result.stdout}\n{result.stderr}")
        print("PASS: missing restart state rejected; all driver phases wired")


if __name__ == "__main__":
    main()
