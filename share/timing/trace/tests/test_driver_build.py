"""Check feature detection against the selected library and installed modules."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

LIBRARY = Path(sys.argv.pop(1))
MODULES = Path(sys.argv.pop(1))
CC = sys.argv.pop(1)
FC = sys.argv.pop(1)
SERIAL_LIBRARY = sys.argv.pop(1) if len(sys.argv) > 1 else None
ROOT = Path(__file__).resolve().parents[4]


class DriverBuildTests(unittest.TestCase):
    def probe(self, library=True, modules=True):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            include = root / "prefix/include"
            lib = root / "prefix/lib"
            include.mkdir(parents=True)
            lib.mkdir()
            shutil.copy(ROOT / "share/timing/trace/trace.h", include)
            shutil.copy(ROOT / "share/timing/gptl.h", include)
            if modules:
                for name in ("trace_mod.mod", "trace_config_mod.mod"):
                    shutil.copy(MODULES / name, include)
            if SERIAL_LIBRARY:
                shutil.copy(Path(SERIAL_LIBRARY).parent / "mpi.mod", include)
            library_path = lib / "libgptl.a"
            if library:
                shutil.copy(LIBRARY, library_path)
            else:
                # A valid empty archive represents a library without trace symbols.
                library_path.write_bytes(b"!<arch>\n")
            mpi = (f'set(PIO_MPI_SERIAL_LIBRARY "{SERIAL_LIBRARY}")' if SERIAL_LIBRARY else
                   'find_package(MPI REQUIRED COMPONENTS C Fortran)')
            (root / "CMakeLists.txt").write_text(f'''cmake_minimum_required(VERSION 3.18)
project(DriverTraceProbe C Fortran)
{mpi}
include("{ROOT}/components/cmake/modules/ComponentTrace.cmake")
add_library(probe INTERFACE)
e3sm_configure_component_trace(probe "{library_path}")
get_target_property(definitions probe INTERFACE_COMPILE_DEFINITIONS)
file(WRITE "${{CMAKE_BINARY_DIR}}/definitions.txt" "${{definitions}}")
get_target_property(supported probe E3SM_COMPONENT_TRACE_SUPPORTED)
file(WRITE "${{CMAKE_BINARY_DIR}}/supported.txt" "${{supported}}")
file(WRITE "${{CMAKE_BINARY_DIR}}/dummy.c" "int main(void) {{return 0;}}")
add_executable(driver "${{CMAKE_BINARY_DIR}}/dummy.c")
e3sm_configure_trace_driver(driver probe)
get_target_property(driver_definitions driver COMPILE_DEFINITIONS)
file(WRITE "${{CMAKE_BINARY_DIR}}/driver_definitions.txt" "${{driver_definitions}}")
''')
            result = subprocess.run(["cmake", "-S", str(root), "-B", str(root / "build"),
                                     f"-DCMAKE_C_COMPILER={CC}", f"-DCMAKE_Fortran_COMPILER={FC}"],
                                    text=True, capture_output=True, timeout=60)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            definitions = (root / "build/definitions.txt").read_text()
            self.assertEqual("E3SM_HAVE_COMPONENT_TRACE" in definitions, library and modules,
                             result.stdout + result.stderr)
            self.assertEqual("E3SM_TRACE_SERIAL_MPI" in definitions, bool(SERIAL_LIBRARY and library and modules))
            self.assertEqual((root / "build/supported.txt").read_text() == "TRUE", library and modules)
            definitions = (root / "build/driver_definitions.txt").read_text()
            self.assertEqual("E3SM_HAVE_COMPONENT_TRACE" in definitions, library and modules)
            self.assertEqual("E3SM_TRACE_SERIAL_MPI" in definitions, bool(SERIAL_LIBRARY and library and modules))

    def test_selected_collector(self):
        self.probe()

    def test_selected_library_without_collector(self):
        self.probe(library=False)

    def test_missing_fortran_modules(self):
        self.probe(modules=False)


if __name__ == "__main__":
    unittest.main()
