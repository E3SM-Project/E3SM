#!/usr/bin/env python3
"""Test production column-template lookup with multiple topounits in one gridcell."""

from pathlib import Path
import re
import shlex
import subprocess
import tempfile
import os


def main():
    here = Path(__file__).resolve().parent
    source = (here.parents[1] / "src/dyn_subgrid/dynColumnTemplateMod.F90").read_text()
    names = ("template_col_from_landunit", "template_col_from_natveg_array")
    routines = []
    for name in names:
        pattern = rf"^  (?:function|subroutine) {name}\(.*?^  end (?:function|subroutine) {name}\s*$"
        match = re.search(pattern, source, re.MULTILINE | re.DOTALL | re.IGNORECASE)
        if match is None:
            raise RuntimeError(f"Cannot extract production routine {name}")
        routines.append(match.group())

    fixture = (here / "topounit_column_template_test.F90").read_text()
    marker = "! INSERT_SOURCE_ROUTINES"
    if fixture.count(marker) != 1:
        raise RuntimeError("Expected one source insertion point")
    with tempfile.TemporaryDirectory(prefix="elm-topounit-column-template-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture.replace(marker, "\n\n".join(routines)))
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-ffree-line-length-none", "-fcheck=all", "-O0", "-g",
               "test.F90", "-o", "test"],
            cwd=path, check=True,
        )
        subprocess.run([str(path / "test")], cwd=path, check=True)


if __name__ == "__main__":
    main()
