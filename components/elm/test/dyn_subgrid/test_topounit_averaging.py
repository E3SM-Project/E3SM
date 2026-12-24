#!/usr/bin/env python3
"""Compile the complete production averaging module with small topology adapters.

Checks string and integer overloads on the CPU; this does not run a GPU kernel.
"""
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    root = here.parents[3]
    fixture = (here / "topounit_averaging_test.F90").read_text()
    adapters, program = fixture.split("! INSERT_PRODUCTION_AVERAGING_MODULE", 1)
    with tempfile.TemporaryDirectory(prefix="elm-topounit-averaging-") as tmp:
        path = Path(tmp)
        (path / "adapters.F90").write_text(adapters)
        (path / "test.F90").write_text(program)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all", "-O0", "-g",
               "-ffpe-trap=invalid,zero,overflow", "-I" + str(root / "share/include"),
               "adapters.F90", str(here.parents[1] / "src/main/subgridAveMod.F90"),
               "test.F90", "-o", "test"], cwd=path, check=True,
        )
        subprocess.run([str(path / "test")], cwd=path, check=True)


if __name__ == "__main__":
    main()
