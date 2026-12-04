"""Merge and export real output from the compiled shared driver test."""

import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from trace_merge import Capture
from trace_export import export

DRIVER = str(Path(sys.argv.pop(1)).resolve())


class DriverExportTests(unittest.TestCase):
    def test_runtime_callback_gptl_and_phase_captures(self):
        for mode in ("gptl", "phases", "context"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                trace = root / "trace"
                input_path = root / "drv_in"
                start, count = (1, 4) if mode == "context" else (2, 2)
                input_path.write_text(
                    "&prof_inparm profile_disable=.false. /\n"
                    "&trace_inparm trace_enable=.true.\n"
                    f"trace_output_dir='{trace}'\n"
                    f"trace_buffer_bytes=1048576\ntrace_step_start={start}\ntrace_step_count={count}\n"
                    "trace_detail_limit=-1\ntrace_capture_init=.true.\ntrace_capture_final=.true.\n"
                    "trace_clock_check_final=.true. /\n")
                environment = dict(os.environ, LID="export-runtime")
                result = subprocess.run([DRIVER, str(input_path), "1", mode], cwd=root,
                                        env=environment, text=True, capture_output=True, timeout=30)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                with Capture(trace) as capture:
                    self.assertEqual(capture.report(io.StringIO()), 0)
                    output = io.StringIO()
                    export(capture, output)
                    events = json.loads(output.getvalue())["traceEvents"]
                    spans = [r for r in events if r["ph"] == "X"]
                    self.assertGreater(len(spans), 0)
                    if mode == "gptl":
                        self.assertTrue(any(r["args"]["region_kind"] == "gptl" for r in spans))
                    if mode == "phases":
                        self.assertTrue(any(r["name"] == "CPL:test_mapping" for r in spans))


if __name__ == "__main__":
    unittest.main()
