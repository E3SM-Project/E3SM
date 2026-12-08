"""Check explicitly disabled, excluded, and unavailable GPU collection."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXECUTABLE = str(Path(sys.argv.pop(1)).resolve())


class GPUFallbackTests(unittest.TestCase):
    def test_backend_selection(self):
        for mode, status, errors in (("disabled", "disabled", 0), ("excluded", "excluded", 0),
                                     ("unavailable", "unavailable", 1)):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                run = subprocess.run([EXECUTABLE, directory, mode], capture_output=True, text=True, timeout=30)
                self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
                m = json.loads(next(Path(directory).glob("*.manifest.json")).read_text())
                self.assertEqual(m["backends"]["pti"], status)
                self.assertEqual(m["statistics"]["gpu_errors"], errors)
                self.assertEqual(m["statistics"]["gpu_event_bytes"], 0)
                self.assertEqual(m["statistics"]["gpu_records"], 0)
                self.assertEqual(m["complete"], not errors)


if __name__ == "__main__":
    unittest.main()
