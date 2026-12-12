#!/usr/bin/env python3
"""Compile focused irrigation regressions without a CIME case.

Run with FC=gfortran python3 test_irrigation_coupling.py. The harness compiles
the production allocation module and extracts the production clock expressions
and alignment checks. It does not replace a coupled smoke/budget/restart test on
a supported E3SM machine.
"""

import itertools
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[4]


def source(path):
    return (ROOT / path).read_text()


def phase_body(driver):
    text = source(f"{driver}/shr/seq_timemgr_mod.F90")
    start = text.index("    irrigation_land_offset =")
    end = text.index("\n\n", start)
    return text[start:end]


class IrrigationCouplingTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        compiler = shlex.split(os.environ.get("FC", "gfortran"))
        if not shutil.which(compiler[0]):
            raise unittest.SkipTest("Set FC to an available GNU Fortran compiler")
        cls.temp = tempfile.TemporaryDirectory(prefix="irrigation-regression-")
        cls.addClassCleanup(cls.temp.cleanup)
        cls.work = Path(cls.temp.name)
        (cls.work / "shr_kind_mod.F90").write_text(
            "module shr_kind_mod\n"
            "! !DESCRIPTION: Real kind stub for the standalone irrigation test.\n"
            "integer, parameter :: shr_kind_r8 = kind(1.d0)\n"
            "end module\n"
        )
        canopy = source("components/elm/src/biogeophys/CanopyHydrologyMod.F90")
        guards = canopy[canopy.index("    if (river_dt <= 0") : canopy.index("    begp = bounds%begp")]
        template = r"""
module harness
! !DESCRIPTION: Execute production clock and allocation code in isolation.
use shr_kind_mod, only: r8 => shr_kind_r8
use IrrigationAllocationMod
implicit none
integer, parameter :: SHR_KIND_R8=r8, seq_timemgr_nclock_lnd=1, seq_timemgr_nclock_rof=2
integer :: step_dt
logical :: rejected
contains
integer function get_step_size()
! !DESCRIPTION: Supply the configured land step to the production guards.
get_step_size=step_dt
end function
subroutine endrun(message)
! !DESCRIPTION: Record a rejected interval configuration without exiting.
character(*), intent(in) :: message ! production error message [-]
rejected=.true.
end subroutine
subroutine check_alignment(land_time,land_dt,river_dt,river_phase)
! !DESCRIPTION: Execute the production interval guards.
real(r8), intent(in) :: land_time ! land clock time since reference date [days]
integer, intent(in) :: land_dt ! land coupling interval [s]
integer, intent(in) :: river_dt ! river coupling interval [s]
integer, intent(in) :: river_phase ! river-run phase on the land clock [s]
@GUARDS@
end subroutine
subroutine phase_mct(irrigation_clock_time,lnd_cpl_dt,rof_cpl_dt,offset,seq_timemgr_irr_phase)
! !DESCRIPTION: Execute the MCT production phase calculation.
real(r8), intent(in) :: irrigation_clock_time ! initialization time since reference date [days]
integer, intent(in) :: lnd_cpl_dt, rof_cpl_dt ! land and river intervals [s]
integer, intent(in) :: offset(2) ! driver alarm offsets including driver step [s]
integer, intent(out) :: seq_timemgr_irr_phase ! river-run phase on the land clock [s]
integer :: irrigation_land_offset
@MCT@
end subroutine
subroutine phase_moab(irrigation_clock_time,lnd_cpl_dt,rof_cpl_dt,offset,seq_timemgr_irr_phase)
! !DESCRIPTION: Execute the MOAB production phase calculation.
real(r8), intent(in) :: irrigation_clock_time ! initialization time since reference date [days]
integer, intent(in) :: lnd_cpl_dt, rof_cpl_dt ! land and river intervals [s]
integer, intent(in) :: offset(2) ! driver alarm offsets including driver step [s]
integer, intent(out) :: seq_timemgr_irr_phase ! river-run phase on the land clock [s]
integer :: irrigation_land_offset
@MOAB@
end subroutine
subroutine allocate(request,weight,supply,deficit,extra_gw,surface,groundwater)
! !DESCRIPTION: Split one gridcell supply between two patches with the production routine.
real(r8), intent(in) :: request(2) ! lagged patch requests [mm/s per patch area]
real(r8), intent(in) :: weight(2) ! patch weights on the gridcell [-]
real(r8), intent(in) :: supply, deficit ! river supply and unmet request [mm/s per gridcell area]
logical, intent(in) :: extra_gw ! true to meet the deficit with extra groundwater
real(r8), intent(out) :: surface(2), groundwater(2) ! applied water [mm/s per patch area]
integer :: p
do p=1,2
  call IrrigationDemandFlux(request(p),sum(weight*request),supply,deficit,extra_gw,surface(p),groundwater(p))
enddo
end subroutine
end module
program test
use harness
implicit none
real(r8) :: start_seconds,land_time,request(2),weight(2),supply,deficit,surface(2),groundwater(2)
integer :: mode,ios,ld,rd,dd,lo,ro,phase,other,i,gw
integer :: closes(18),offset(2)
do
  read(*,*,iostat=ios) mode
  if (ios/=0) exit
  if (mode==1) then
    read(*,*) start_seconds,dd,ld,rd,lo,ro
    offset=[dd+lo,dd+ro]
    call phase_mct(start_seconds/86400._r8,ld,rd,offset,phase)
    call phase_moab(start_seconds/86400._r8,ld,rd,offset,other)
    if (phase/=other) error stop 'MCT and MOAB disagree'
    step_dt=ld
    rejected=.false.
    do i=1,18
      land_time=(start_seconds+real(i,r8)*ld)/86400._r8
      call check_alignment(land_time,ld,rd,phase)
      closes(i)=merge(1,0,IrrigationWindowCloses(land_time,rd,phase))
    enddo
    write(*,*) merge(1,0,rejected),closes
  else
    read(*,*) request,weight,supply,deficit,gw
    call allocate(request,weight,supply,deficit,gw==1,surface,groundwater)
    write(*,*) surface,groundwater
  endif
enddo
end program
"""
        for key, value in {
            "GUARDS": guards,
            "MCT": phase_body("driver-mct"),
            "MOAB": phase_body("driver-moab"),
        }.items():
            template = template.replace(f"@{key}@", value)
        (cls.work / "test.F90").write_text(template)
        subprocess.run(
            compiler + ["-ffree-line-length-none", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow",
                        "shr_kind_mod.F90", str(ROOT / "components/elm/src/biogeophys/IrrigationAllocationMod.F90"),
                        "test.F90", "-o", "test"],
            cwd=cls.work, check=True, capture_output=True, text=True,
        )

    def run_cases(self, cases):
        result = subprocess.run(
            [str(self.work / "test")], input="\n".join(cases) + "\n",
            capture_output=True, text=True, check=True,
        )
        return result.stdout.splitlines()

    def test_clock_matches_driver_alarm_schedule(self):
        cases, expected = [], []
        # Includes the reported 900/1800/10800 case, unequal user offsets,
        # rejected non-overlapping alarms, arbitrary restart seconds and long runs.
        for start, dd, ld, rd in itertools.product(
            (0, 1234, 370 * 365 * 86400 + 1234), (900, 1800), (1800, 3600), (1800, 10800)
        ):
            for lo, ro in itertools.product((-ld, -dd, 0, dd, ld), (-rd, 0, ld, rd)):
                def first_alarm(dt, offset):
                    alarm = offset + dd - dt
                    while alarm <= 0:
                        alarm += dt
                    return alarm
                first_land = first_alarm(ld, lo)
                first_river = first_alarm(rd, ro)
                rejected = rd % ld != 0 or (first_river - first_land) % ld != 0
                closes = [int((first_land + i * ld - first_river) % rd == 0) for i in range(18)]
                cases += ["1", f"{start} {dd} {ld} {rd} {lo} {ro}"]
                expected.append([int(rejected)] + closes)
        actual = [[int(x) for x in line.split()] for line in self.run_cases(cases)]
        self.assertEqual(actual, expected)

    def test_allocation_applies_all_supply_in_proportion_to_request(self):
        # A small patch with a large request next to a large patch with a small
        # one (the reported case), supply below, equal to and above the request.
        cases, inputs = [], []
        for (r1, r2), (w1, w2), ratio, gw in itertools.product(
            ((2e-4, 5e-5), (1e-4, 0.0), (0.0, 0.0)), ((0.001, 0.6), (0.3, 0.3)), (0.0, 0.4, 1.0, 1.3), (0, 1)
        ):
            grid = w1 * r1 + w2 * r2
            supply = ratio * grid if grid > 0 else 1e-6
            deficit = max(0.0, grid - supply)
            cases += ["2", f"{r1} {r2} {w1} {w2} {supply} {deficit} {gw}"]
            inputs.append((r1, r2, w1, w2, grid, supply, deficit, gw))
        actual = [[float(x) for x in line.split()] for line in self.run_cases(cases)]
        for (r1, r2, w1, w2, grid, supply, deficit, gw), (s1, s2, g1, g2) in zip(inputs, actual):
            if grid <= 0:
                # No request: nothing is applied here; the caller sends the supply to runoff.
                self.assertEqual((s1, s2, g1, g2), (0.0, 0.0, 0.0, 0.0))
                continue
            # All of the supply is applied, whatever its size relative to the request.
            self.assertAlmostEqual((w1 * s1 + w2 * s2) / grid, supply / grid, places=12)
            # Each patch gets the same fraction of its own request; no patch area enters.
            self.assertAlmostEqual(s1 * r2, s2 * r1, delta=1e-12 * max(s1 * r2, 1e-300))
            # Extra groundwater covers the unmet request and nothing more.
            extra = (w1 * g1 + w2 * g2) / grid
            self.assertAlmostEqual(extra, deficit / grid if gw else 0.0, places=12)


if __name__ == "__main__":
    unittest.main()
