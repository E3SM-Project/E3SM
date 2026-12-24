#!/usr/bin/env python3
"""Test FNM/ERMM correction helpers, call sites and rain/snow partitioning.

Run in the case compiler environment: python3 test_fnm_precipitation.py.
FC overrides gfortran. Other atmospheric fields and MPI are not exercised.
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
    src = here.parents[1] / "src/cpl"
    active = (src / "lnd_downscale_atm_forcing.F90").read_text()
    legacy = (src / "lnd_disagg_forc.F90").read_text()
    modules = []
    for module, source, drivers in (
        ("active_under_test", active,
         ("downscale_atm_forcing_to_topounit", "downscale_atm_forcing_to_topounit_cpl_bypass")),
        ("legacy_under_test", legacy, ("downscale_grd_to_topounit",)),
    ):
        routines = [
            extract(source, "downscale_precip_to_topounit_FNM"),
            extract(source, "downscale_precip_to_topounit_ERMM"),
        ]
        if module == "active_under_test":
            routines.extend((
                extract(source, "conserve_fnm_precipitation"),
                extract(source, "conserve_ermm_precipitation"),
            ))
        for driver in drivers:
            routine = extract(source, driver)
            correction = re.search(
                r"       if \(precip_downscaling_method == 'FNM'\) then\n"
                r"          call conserve_fnm_precipitation[^\n]*\n"
                r".*?deallocate\(deltaRain\).*?       end if", routine, re.DOTALL)
            if correction is None or "call conserve_fnm_precipitation" not in correction.group():
                raise RuntimeError(f"{driver} does not use shared correction")
            if not re.search(
                    r"else\s*\n\s*call conserve_ermm_precipitation\(g, rain_g, snow_g\)\s*\n\s*end if",
                    routine):
                raise RuntimeError(f"{driver} does not conserve ERMM precipitation")
            if "sum_of_hrise" in routine:
                raise RuntimeError(f"{driver} retains arithmetic height-rise correction")
            partition = re.search(r"       do t = grc_pp%topi\(g\), grc_pp%topf\(g\)\n"
                                  r"            crnt_temp_t.*?       end do", routine, re.DOTALL)
            if partition is None:
                raise RuntimeError(f"Cannot extract {driver} partitioning")
            routines.append(f"""
  subroutine test_{driver}(g,mxElv,uovern_t,grdElv,rain_g,snow_g)
    integer, intent(in) :: g
    real(r8), intent(in) :: mxElv,uovern_t,grdElv,rain_g,snow_g
    integer :: t,t2,n,elv_flag
    real(r8), allocatable :: deltaRain(:),deltaSnow(:)
    real(r8) :: deltaR,deltaS,hrise,topoElv,crnt_temp_t,temp_r,temp_s,tmp_Snow_frc,old_mean_rain
    real(r8) :: elvrnge
    real(r8), parameter :: Ta_th1=273.65_r8,Ta_th2=275.15_r8,Ta_th3=275.65_r8
    n=grc_pp%topf(g)-grc_pp%topi(g)+1
    allocate(deltaRain(n),deltaSnow(n))
    deltaRain=0._r8
    deltaSnow=0._r8
    elv_flag=0
    elvrnge=maxval(top_pp%elevation(grc_pp%topi(g):grc_pp%topf(g))) - &
         minval(top_pp%elevation(grc_pp%topi(g):grc_pp%topf(g)))
    do t=grc_pp%topi(g),grc_pp%topf(g)
       t2=t-grc_pp%topi(g)+1
       topoElv=top_pp%elevation(t)
       if (mxElv==0._r8) then
          top_af%rain(t)=rain_g
          top_af%snow(t)=snow_g
       else if (precip_downscaling_method == 'FNM') then
          call downscale_precip_to_topounit_FNM(mxElv,uovern_t,grdElv,topoElv, &
               rain_g,snow_g,deltaR,deltaS,hrise)
          deltaRain(t2)=deltaR
          deltaSnow(t2)=deltaS
       else
          call downscale_precip_to_topounit_ERMM(t,mxElv,grdElv,topoElv, &
               rain_g,snow_g,elv_flag,elvrnge)
       end if
    end do
{correction.group()}
    call check_conservation(g,rain_g,snow_g,.true.)
    if (precip_downscaling_method == 'FNM'.and.n==2.and.mxElv>0._r8.and. &
         all(top_pp%wtgcell(grc_pp%topi(g):grc_pp%topf(g))==.5_r8)) then
       old_mean_rain=0._r8
       do t=grc_pp%topi(g),grc_pp%topf(g)
          topoElv=top_pp%elevation(t)
          call downscale_precip_to_topounit_FNM(mxElv,uovern_t,grdElv,topoElv, &
               rain_g,snow_g,deltaR,deltaS,hrise)
          old_mean_rain=old_mean_rain+deltaR/real(n,r8)
       end do
       do t=grc_pp%topi(g),grc_pp%topf(g)
          topoElv=top_pp%elevation(t)
          call downscale_precip_to_topounit_FNM(mxElv,uovern_t,grdElv,topoElv, &
               rain_g,snow_g,deltaR,deltaS,hrise)
          call check(abs(top_af%rain(t)-(rain_g+deltaR-old_mean_rain))<64*epsilon(1._r8)*(rain_g+snow_g), &
               'Equal-area legacy result changed')
       end do
    end if
{partition.group()}
    call check_conservation(g,rain_g,snow_g,.false.)
  end subroutine
""")
        imports = ("use active_under_test, only : conserve_fnm_precipitation, "
                   "conserve_ermm_precipitation\n"
                   if module == "legacy_under_test" else "")
        modules.append(f"module {module}\nuse test_support\n{imports}implicit none\ncontains\n"
                       + "\n".join(routines) + "\nend module\n")
    fixture = (here / "fnm_precipitation_test.F90").read_text()
    fixture = fixture.replace("! INSERT_MODULES", "\n".join(modules))
    failures = {
        "negative_weight": "negative topounit weight",
        "zero_weights": "topounit weights must sum to one",
        "bad_sum": "topounit weights must sum to one",
        "nan_weight": "nonfinite topounit weight",
        "nan_increment": "nonfinite FNM precipitation increment",
        "bad_size": "inconsistent topounit array sizes",
        "ermm_negative_weight": "negative topounit weight",
        "ermm_bad_sum": "topounit weights must sum to one",
        "ermm_nan_weight": "nonfinite topounit weight",
        "ermm_nan_flux": "nonfinite ERMM precipitation",
        "ermm_nan_grid": "nonfinite gridcell precipitation",
    }
    with tempfile.TemporaryDirectory(prefix="elm-fnm-precipitation-") as tmp:
        path = Path(tmp)
        (path / "test.F90").write_text(fixture)
        subprocess.run(
            shlex.split(os.environ.get("FC", "gfortran"))
            + ["-cpp", "-ffree-line-length-none", "-fcheck=all",
               "-ffpe-trap=invalid,zero,overflow", "-O0", "-g",
               "test.F90", "-o", "test"], cwd=path, check=True,
        )
        subprocess.run([str(path / "test")], cwd=path, check=True)
        for mode, message in failures.items():
            result = subprocess.run([str(path / "test"), mode], cwd=path,
                                    capture_output=True, text=True)
            if result.returncode == 0 or message not in result.stdout + result.stderr:
                raise RuntimeError(f"{mode} not rejected:\n{result.stdout}\n{result.stderr}")
            print(f"PASS: {mode} rejected with explicit diagnostic")


if __name__ == "__main__":
    main()
