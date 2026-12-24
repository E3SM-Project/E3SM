#!/usr/bin/env python3
"""Test actual patch seeding and C/N/P/isotope bookkeeping without CIME.

Run with python3 test_seeding_bookkeeping.py; FC defaults to gfortran.
Extracts update_patch_state and the production seeding accumulation loop.
Dependency types are fixtures; no model formulas are replaced. Checks local
topounit units, gridcell aggregation, distinct elemental/isotope sources,
zero-area behavior, inactive/shrinking patches and optional isotope flags.
This is not a full transient land-use or restart test.
"""

import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


FIELDS = (
    ("cf", "dwt_seedc_to_leaf", "dwt_leafc_seed"),
    ("cf", "dwt_seedc_to_deadstem", "dwt_deadstemc_seed"),
    ("nf", "dwt_seedn_to_leaf", "dwt_leafn_seed"),
    ("nf", "dwt_seedn_to_deadstem", "dwt_deadstemn_seed"),
    ("nf", "dwt_seedn_to_npool", "dwt_npool_seed"),
    ("pf", "dwt_seedp_to_leaf", "dwt_leafp_seed"),
    ("pf", "dwt_seedp_to_deadstem", "dwt_deadstemp_seed"),
    ("pf", "dwt_seedp_to_ppool", "dwt_ppool_seed"),
    ("c13_cf", "dwt_seedc_to_leaf", "dwt_leafc13_seed"),
    ("c13_cf", "dwt_seedc_to_deadstem", "dwt_deadstemc13_seed"),
    ("c14_cf", "dwt_seedc_to_leaf", "dwt_leafc14_seed"),
    ("c14_cf", "dwt_seedc_to_deadstem", "dwt_deadstemc14_seed"),
)


def flux_name(level, family):
    if family.startswith("c1"):
        isotope, kind = family.split("_")
        return f"{isotope}_{level}_{kind}"
    return f"{level}_{family}"


def main():
    here = Path(__file__).resolve().parent
    src = here.parents[1] / "src/dyn_subgrid"
    source = (src / "dynConsBiogeochemMod.F90").read_text()
    start = re.search(r"^    ! calculate (?:column-level|patch-, gridcell- and topounit-level) seeding fluxes",
                      source, re.MULTILINE)
    if start is None:
        raise RuntimeError("Cannot locate seeding bookkeeping")
    stop = source.index("    ! calculate patch-to-column slash fluxes", start.end())
    block = source[start.start():stop]
    patch_source = (src / "dynPatchStateUpdaterMod.F90").read_text()
    routine = re.search(r"^  subroutine update_patch_state\(.*?^  end subroutine update_patch_state\s*$",
                        patch_source, re.MULTILINE | re.DOTALL)
    if routine is None:
        raise RuntimeError("Cannot extract actual patch updater")
    declarations, initialize, check = [], [], []
    for k, (family, field, seed) in enumerate(FIELDS, 1):
        declarations.append(f"real(r8) :: {seed}(npatches)")
        veg, grc, top = [flux_name(level, family) for level in ("veg", "grc", "top")]
        initialize += [
            f"{veg}%{field} = 0._r8", f"{grc}%{field} = 0._r8", f"{top}%{field} = 0._r8",
            f"{seed} = 0._r8",
            "do fp = 1, npatches",
            "p = filter_soilp_with_inactive(fp)",
            "state = 0._r8",
            f"call update_patch_state(updater, p, 1, state, seed={k}._r8, seed_addition={seed}(fp))",
            "end do",
        ]
        enabled = "use_c13" if family.startswith("c13") else "use_c14" if family.startswith("c14") else ".true."
        check += [
            f"if ({enabled}) then",
            f"call check_flux({veg}%{field}, {grc}%{field}, {top}%{field}, {seed}, '{family}:{field}')",
            "else",
            f"if (any({top}%{field} /= 0._r8) .or. any({grc}%{field} /= 0._r8)) &",
            "error stop 'Disabled isotope flux changed'",
            "end if",
        ]
    fixture = (here / "seeding_bookkeeping_test.F90").read_text()
    replacements = {
        "! INSERT_DECLARATIONS": "\n".join(declarations),
        "! INSERT_INITIALIZATION": "\n".join(initialize),
        "! INSERT_CHECKS": "\n".join(check),
        "! INSERT_PATCH_UPDATER": routine.group(),
        "! INSERT_SEEDING_LOOP": block,
    }
    for marker, text in replacements.items():
        if fixture.count(marker) != 1:
            raise RuntimeError(f"Expected one insertion point: {marker}")
        fixture = fixture.replace(marker, text)
    with tempfile.TemporaryDirectory(prefix="elm-seeding-bookkeeping-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all",
               "-ffpe-trap=invalid,zero,overflow", "-O0", "-g",
               "test.F90", "-o", "test"], cwd=path, check=True,
        )
        subprocess.run([str(path / "test")], cwd=path, check=True)
        for case in ("zero-area-seeding", "zero-area-isotope-seeding"):
            result = subprocess.run([str(path / "test"), case], cwd=path,
                                    capture_output=True, text=True)
            if result.returncode == 0 or "Nonzero dynamic seeding on a zero-area topounit" not in result.stdout:
                raise RuntimeError(f"Expected explicit zero-area error for {case}:\n{result.stdout}\n{result.stderr}")
            print(f"PASS: {case} rejected with explicit diagnostic")


if __name__ == "__main__":
    main()
