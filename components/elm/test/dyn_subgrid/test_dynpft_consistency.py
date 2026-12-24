#!/usr/bin/env python3
"""Exercise the actual transient-PFT consistency routine with serial NetCDF.

Run in the case compiler/NetCDF environment. FC and NF_CONFIG override gfortran
and nf-config. The PIO/decomposition and namelist dependencies are fixtures.
"""

import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    source = (here.parents[1] / "src/dyn_subgrid/dynpftFileMod.F90").read_text()
    match = re.search(r"^  subroutine dynpft_check_consistency\b.*?"
                      r"^  end subroutine dynpft_check_consistency\s*$",
                      source, re.MULTILINE | re.DOTALL | re.IGNORECASE)
    if match is None:
        raise RuntimeError("Cannot extract production consistency routine")
    fixture = (here / "dynpft_consistency_test.F90").read_text()
    fixture = fixture.replace("! INSERT_CHECK", match.group())
    config = shlex.split(os.environ.get("NF_CONFIG", "nf-config"))
    flags = lambda arg: shlex.split(subprocess.check_output(config + [arg], text=True))
    failures = {
        "slot1": ("mismatch between PCT_NAT_PFT", "slot=           1"),
        "slot2": ("mismatch between PCT_NAT_PFT", "slot=           2"),
        "slot12": ("mismatch between PCT_NAT_PFT", "slot=          12"),
        "other_grid": ("mismatch between PCT_NAT_PFT", "Gridcell=           9"),
        "outside_tolerance": ("mismatch between PCT_NAT_PFT",),
        "nan_dynamic": ("nonfinite PFT weights", "slot=           2"),
        "nan_surface": ("nonfinite PFT weights", "slot=           2"),
        "bad_count": ("invalid topounit count",),
        "zero_count": ("invalid topounit count",),
        "missing_variable": ("PCT_NAT_PFT NOT on landuse_timeseries",),
    }
    with tempfile.TemporaryDirectory(prefix="elm-dynpft-consistency-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all",
               "-ffpe-trap=invalid,zero,overflow", "-O0", "-g"]
            + flags("--fflags") + [str(here / "netcdf_test_support.F90"), "test.F90", "-o", "test"] + flags("--flibs"),
            cwd=path, check=True,
        )
        for mode in ("matching", "single", "within_tolerance", "disabled"):
            subprocess.run([str(path / "test"), mode], cwd=path, check=True)
        for mode, messages in failures.items():
            result = subprocess.run([str(path / "test"), mode], cwd=path,
                                    capture_output=True, text=True)
            output = result.stdout + result.stderr
            if result.returncode == 0 or any(message not in output for message in messages):
                raise RuntimeError(f"{mode} not rejected with indexed diagnostic:\n{output}")
            print(f"PASS: {mode} rejected with expected diagnostic")


if __name__ == "__main__":
    main()
