#!/usr/bin/env python3
"""Compile and test the actual column redistribution routines without CIME.

Run with python3 test_column_redistribution.py; FC defaults to gfortran.
Only dependency types are stubbed. The normal public wrapper, optional-fraction
handling and private redistribution routine are extracted unchanged from source.
The Fortran fixture tests single- and multi-topounit layouts, conservation and
gridcell-area accounting. A full case build separately checks module interfaces.
"""

import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    elm = here.parents[1]
    source = (elm / "src/dyn_subgrid/dynColumnStateUpdaterMod.F90").read_text()
    names = (
        "update_column_state_no_special_handling",
        "update_column_state_with_optional_fractions",
        "update_column_state",
    )
    routines = []
    for name in names:
        pattern = rf"^  subroutine {name}\(.*?^  end subroutine {name}\s*$"
        match = re.search(pattern, source, re.MULTILINE | re.DOTALL | re.IGNORECASE)
        if match is None:
            raise RuntimeError(f"Cannot extract source routine {name}")
        routines.append(match.group())
    fixture = (here / "column_redistribution_test.F90").read_text()
    marker = "! INSERT_SOURCE_ROUTINES"
    if fixture.count(marker) != 1:
        raise RuntimeError("Expected one source insertion point")
    with tempfile.TemporaryDirectory(prefix="elm-column-redistribution-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture.replace(marker, "\n\n".join(routines)))
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all",
               "-ffpe-trap=invalid,zero,overflow", "-O0", "-g",
               "test.F90", "-o", "test"],
            cwd=path, check=True,
        )
        subprocess.run([str(path / "test")], cwd=path, check=True)


if __name__ == "__main__":
    main()
