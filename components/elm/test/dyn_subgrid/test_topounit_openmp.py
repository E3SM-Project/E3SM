#!/usr/bin/env python3
"""Check initGridcells surface-slot data sharing with real OpenMP threads.

Run with python3 test_topounit_openmp.py; FC defaults to gfortran. Extracts the
production parallel data-sharing clause and all nine slot assignment/call sites.
Landunit builders are replaced by a surface-value recorder. Test-only critical
sections and barriers force every thread to assign its slot before any thread
uses it, exposing shared storage without relying on a probabilistic race.
The worksharing DO is replaced by one clump per thread in a PARALLEL region
so these test-only barriers are legal; the data-sharing clause is unchanged.
This tests data sharing, not full landunit construction or MPI initialization.
"""

import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    source = (here.parents[1] / "src/main/initGridCellsMod.F90").read_text()
    directive = re.search(r"^    !\$OMP PARALLEL DO.*$", source, re.MULTILINE)
    if directive is None:
        raise RuntimeError("Cannot find initGridcells parallel directive")
    start = source.index("       ! Determine naturally vegetated landunit")
    end = source.index("       ! Ensure that we have set the expected number")
    body = source[start:end]
    assignment = re.compile(r"^([ \t]*)topo_ind = top_pp%topo_grc_ind\(topounit\)$", re.MULTILINE)
    if len(assignment.findall(body)) != 9:
        raise RuntimeError("Expected nine surface-slot assignments")
    body = assignment.sub(
        r"\1!$omp critical\n\1topo_ind = top_pp%topo_grc_ind(topounit)\n"
        r"\1!$omp end critical\n\1!$omp barrier", body,
    )
    # Keep threads at the same call site before proceeding to the next assignment.
    call = re.compile(r"(call set_landunit_[\s\S]*?setdata=\.true\.(?:, &\n[^\n]*)?\))")
    body, count = call.subn(r"\1\n          !$omp barrier", body)
    if count != 9:
        raise RuntimeError("Expected nine landunit builder calls")
    fixture = (here / "topounit_openmp_test.F90").read_text()
    for marker, text in (("! INSERT_PARALLEL_DIRECTIVE", directive.group().replace("PARALLEL DO", "PARALLEL", 1)),
                         ("! INSERT_LANDUNIT_LOOPS", body)):
        if fixture.count(marker) != 1:
            raise RuntimeError(f"Expected one insertion point: {marker}")
        fixture = fixture.replace(marker, text)
    with tempfile.TemporaryDirectory(prefix="elm-topounit-openmp-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-fopenmp", "-ffree-line-length-none", "-fcheck=all", "-O0", "-g",
               "test.F90", "-o", "test"], cwd=path, check=True,
        )
        for threads in (1, 2, 4):
            env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                       OMP_THREAD_LIMIT=str(threads))
            subprocess.run([str(path / "test")], cwd=path, env=env, check=True, timeout=30)


if __name__ == "__main__":
    main()
