"""Compile tracing declarations/calls in their original driver source order.

The wrapper tests cannot detect declarations misplaced in a coupled driver.
These reduced compile checks preserve trace declarations and calls, replacing
other calls with an executable marker. They catch declaration placement and
missing token declarations without requiring ESMF/MCT/MOAB build dependencies.
A full coupled build is still required to validate the complete driver.
"""

from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


COMPILER = sys.argv.pop(1)
ROOT = Path(__file__).resolve().parents[4]


def reduced_source(source):
    routines = []
    pattern = r"^  subroutine (cime_run(?:_\w+)?)[^\n]*\n(.*?)^  end subroutine \1[ \t]*$"
    for match in re.finditer(pattern, source, re.M | re.S):
        body = match.group(2)
        if "call driver_trace_phase_begin" not in body:
            continue
        statements = []
        for line in body.splitlines():
            if re.match(r"\s*integer\(c_int64_t\) :: trace_", line):
                statements.append(line)
            elif re.match(r"\s*call driver_trace_(phase_begin|end)\(", line):
                statements.append(line)
            elif re.match(r"\s*call\b", line, re.I):
                statements.append("    call other_work()")
        routines.append(f"  subroutine {match.group(1)}()\n" + "\n".join(statements) + "\n  end subroutine\n")
    if not routines:
        raise ValueError("no instrumented driver routines found")
    return """module driver_source_check
  use, intrinsic :: iso_c_binding, only: c_int64_t
  implicit none
  integer, parameter :: CPLID=1
contains
  subroutine other_work()
  end subroutine
  subroutine driver_trace_phase_begin(name, communicator, token)
    character(len=*), intent(in) :: name
    integer, intent(in) :: communicator
    integer(c_int64_t), intent(out) :: token
    token=0
  end subroutine
  subroutine driver_trace_end(token)
    integer(c_int64_t), intent(in) :: token
  end subroutine
""" + "".join(routines) + "end module\n"


class DriverSourceTests(unittest.TestCase):
    def test_trace_declaration_placement(self):
        for driver in ("driver-mct", "driver-moab"):
            with self.subTest(driver=driver), tempfile.TemporaryDirectory() as directory:
                source = (ROOT / driver / "main/cime_comp_mod.F90").read_text()
                path = Path(directory) / "driver_source_check.f90"
                path.write_text(reduced_source(source))
                result = subprocess.run([COMPILER, "-c", str(path)], cwd=directory,
                                        text=True, capture_output=True, timeout=60)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
