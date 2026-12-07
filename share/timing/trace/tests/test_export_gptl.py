"""Export crossing intervals produced by the compiled GPTL adapter."""

from decimal import Decimal
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from trace_merge import Capture
from trace_export import export

EXECUTABLE = str(Path(sys.argv.pop(1)).resolve())


class GPTLExportTests(unittest.TestCase):
    def test_crossing_adapter_intervals_are_preserved_on_viewer_tracks(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary) / "capture"
            result = subprocess.run([EXECUTABLE, "overlap_export", str(directory), "-1"],
                                    text=True, capture_output=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with Capture(directory) as capture:
                self.assertEqual(capture.report(io.StringIO()), 0)
                normalized = {r["name"]: r for r in capture.events() if r["kind"] == "span"}
                output = io.StringIO()
                export(capture, output)
                viewer = json.loads(output.getvalue(), parse_float=Decimal)
                spans = {r["name"]: r for r in viewer["traceEvents"] if r["ph"] == "X"}
                self.assertNotEqual(spans["outer"]["tid"], spans["inner"]["tid"])
                self.assertEqual(spans["atm:run"]["tid"], normalized["atm:run"]["thread_id"])
                for name, event in spans.items():
                    self.assertEqual(event["args"], normalized[name])
                    self.assertEqual(event["ts"], Decimal(normalized[name]["timestamp_ns"]) / 1000)
                    self.assertEqual(event["dur"], Decimal(normalized[name]["duration_ns"]) / 1000)
                self.assertEqual(spans["inner"]["args"]["parent_id"], spans["outer"]["args"]["span_id"])


if __name__ == "__main__":
    unittest.main()
