#!/usr/bin/env python3
"""Compile actual topounit surface initialization against serial NetCDF fixtures.

Run in the case compiler/NetCDF environment: python3 test_topounit_surface.py.
FC and NF_CONFIG override gfortran and nf-config. PIO/decomposition are replaced
by a serial adapter; the case DEBUG smoke test covers production PIO.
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
    fixture = (here / "topounit_surface_test.F90").read_text()
    fixture = fixture.replace("! INSERT_CONSTANTS", (src / "main/topounit_varcon.F90").read_text())
    for marker, filename, routine in (
        ("! INSERT_READER", "surfrdMod.F90", "surfrd_topounit_data"),
        ("! INSERT_ADD", "initSubgridMod.F90", "add_topounit"),
        ("! INSERT_SET", "initGridCellsMod.F90", "set_topounit"),
    ):
        fixture = fixture.replace(marker, extract((src / f"main/{filename}").read_text(), routine))
    # The reader must also run when the surface file has no topounit dimension.
    initialize = (src / "main/elm_initializeMod.F90").read_text()
    if not re.search(r"! Read topounit information from fsurdat\s+"
                     r"call surfrd_topounit_data\(begg, endg, fsurdat, ldomain%topo\)", initialize):
        raise RuntimeError("Topounit property reader is conditional or missing grid fallback")
    if "tgu_wtgcell(1:max_topounits, begg:endg)" not in (src / "data_types/GridcellType.F90").read_text():
        raise RuntimeError("Gridcell topounit weights must use the topounit dimension")

    io_methods = []
    for suffix, declaration, rank in (
        ("r1", "real(r8)", 1), ("r2", "real(r8)", 2),
        ("i1", "integer", 1), ("i2", "integer", 2),
    ):
        dimensions = ",".join(":" for _ in range(rank))
        io_methods.append(f"""
  subroutine io_{suffix}(ncid, varname, flag, data, dim1name, readvar)
    type(file_desc_t), intent(inout) :: ncid
    character(*), intent(in) :: varname, flag, dim1name
    {declaration}, pointer :: data({dimensions})
    logical, intent(out) :: readvar
    integer :: varid, status
    status=nf90_inq_varid(ncid%id,varname,varid)
    readvar=status==nf90_noerr
    if (.not. readvar) return
    call nc_check(nf90_get_var(ncid%id,varid,data))
  end subroutine
""")
    fixture = fixture.replace("! INSERT_IO", "\n".join(io_methods))
    config = shlex.split(os.environ.get("NF_CONFIG", "nf-config"))
    flags = lambda arg: shlex.split(subprocess.check_output(config + [arg], text=True))
    failures = {
        "topoPerGrid": "required topoPerGrid",
        "TopounitFracArea": "required field TopounitFracArea",
        "TopounitAveElv": "required field TopounitAveElv",
        "MaxTopounitElv": "required field MaxTopounitElv",
        "TOPO2": "required field TOPO2",
        "bad_count": "invalid topoPerGrid",
        "zero_count": "invalid topoPerGrid",
        "negative_weight": "invalid TopounitFracArea",
        "bad_sum": "invalid TopounitFracArea sum",
        "sum_outside_tolerance": "invalid TopounitFracArea sum",
        "fill_elevation": "invalid TopounitAveElv",
        "nan_elevation": "invalid TopounitAveElv",
        "nan_grid": "invalid grid elevation",
        "nan_max": "invalid MaxTopounitElv",
        "negative_slope": "invalid TopounitSlope",
        "nan_slope": "invalid TopounitSlope",
        "missing_slope": "invalid TopounitSlope",
        "bad_aspect": "invalid TopounitAspect",
    }
    with tempfile.TemporaryDirectory(prefix="elm-topounit-surface-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all",
               "-ffpe-trap=invalid,zero,overflow", "-finit-real=snan", "-O0", "-g"]
            + flags("--fflags") + [str(here / "netcdf_test_support.F90"), "test.F90", "-o", "test"] + flags("--flibs"),
            cwd=path, check=True,
        )
        for mode in ("full", "defaults", "slope_only", "aspect_only", "single", "grid",
                     "grid_fallback", "sum_roundoff", "max_count"):
            subprocess.run([str(path / "test"), mode], cwd=path, check=True)
        for mode, message in failures.items():
            result = subprocess.run([str(path / "test"), mode], cwd=path,
                                    capture_output=True, text=True)
            if result.returncode == 0 or message not in result.stdout + result.stderr:
                raise RuntimeError(f"{mode} not rejected:\n{result.stdout}\n{result.stderr}")
            print(f"PASS: {mode} rejected with named diagnostic")


if __name__ == "__main__":
    main()
