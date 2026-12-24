#!/usr/bin/env python3
"""Test harvest layout using actual readers and synthetic NetCDF input.

Run with python3 test_harvest_input.py in an environment with gfortran and
nf-config (FC and NF_CONFIG can override them). Uses the repository's genf90.
The actual harvest initialization/update routines and complete dynVar modules
are compiled unchanged. A serial NetCDF adapter replaces distributed PIO;
time/decomposition dependencies are fixtures, not a full MPI/calendar test.
The public harvest_rates(category, topounit, gridcell) layout is checked.
"""

import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    root = here.parents[3]
    source_dir = root / "components/elm/src/dyn_subgrid"
    source = (source_dir / "dynHarvestMod.F90").read_text()
    routines = []
    for name in ("dynHarvest_init", "dynHarvest_interp_harvest_types"):
        match = re.search(
            rf"^  subroutine {name}\(.*?^  end subroutine {name}\s*$",
            source, re.MULTILINE | re.DOTALL | re.IGNORECASE,
        )
        if match is None:
            raise RuntimeError(f"Cannot extract source routine {name}")
        routines.append(match.group())
    # Keep the production declarations, without unrelated CN mortality dependencies.
    declarations = source[source.index("  integer, public, parameter :: num_harvest_vars"):
                          source.index("\ncontains")]
    harvest = """module harvest_under_test
#include "shr_assert.h"
  use shr_kind_mod, only : r8 => shr_kind_r8
  use shr_log_mod, only : errMsg => shr_log_errMsg
  use abortutils, only : endrun
  use decompMod, only : bounds_type, BOUNDS_LEVEL_PROC
  use dynFileMod, only : dyn_file_type
  use dynVarTimeUninterpMod, only : dyn_var_time_uninterp_type
  use topounit_varcon, only : max_topounits, has_topounit
  use elm_varcon, only : grlnd
  implicit none
  type(dyn_file_type), target :: dynHarvest_file
"""
    harvest += declarations + "\ncontains\n" + "\n".join(routines) + "\nend module\n"
    fixture = (here / "harvest_input_test.F90").read_text()
    marker = "! INSERT_HARVEST_MODULE"
    if fixture.count(marker) != 1:
        raise RuntimeError("Expected one harvest insertion point")
    nf_config = shlex.split(os.environ.get("NF_CONFIG", "nf-config"))

    def config(flag):
        return shlex.split(subprocess.check_output(nf_config + [flag], text=True))

    with tempfile.TemporaryDirectory(prefix="elm-harvest-input-") as tmp:
        path = Path(tmp)
        # Production assertions must remain active in the generated modules.
        assertions = root / "share/include"
        generated = []
        for module in ("dynVarMod", "dynVarTimeUninterpMod"):
            result = subprocess.check_output(
                ["perl", str(root / "cime/CIME/non_py/externals/genf90/genf90.pl"),
                 str(source_dir / f"{module}.F90.in")], text=True, cwd=path,
            )
            filename = path / f"{module}.F90"
            filename.write_text(result)
            generated.append(filename.name)
        before, after = fixture.split(marker)
        (path / "dependencies.F90").write_text(before)
        (path / "test.F90").write_text(harvest + after)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all",
               "-ffpe-trap=invalid,zero,overflow", "-O0", "-g",
               "-I" + str(assertions)]
            + config("--fflags")
            + ["dependencies.F90"] + generated + [str(here / "netcdf_test_support.F90"), "test.F90", "-o", "test"]
            + config("--flibs"), cwd=path, check=True,
        )
        for points, topounits in ((3, 1), (3, 12), (3, 3), (1, 12)):
            subprocess.run(
                [str(path / "test"), str(points), str(topounits)],
                cwd=path, check=True,
            )

        # The unchanged non-TGU compsets use gridcell/time files with no TGU axis.
        subprocess.run([str(path / "test"), "3", "1", "legacy"], cwd=path, check=True)


if __name__ == "__main__":
    main()
