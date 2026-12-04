"""Check calibration arithmetic and serialized clock metadata without MPI."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXECUTABLE = sys.argv.pop(1)


class ClockTests(unittest.TestCase):
    def capture(self, mode):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "trace"
            result = subprocess.run([EXECUTABLE, mode, str(output)], capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            paths = list(output.glob("*.manifest.json"))
            if not paths:
                self.assertFalse(output.exists())
                return None, []
            manifest = json.loads(paths[0].read_text())
            records = ([json.loads(line) for line in (output / manifest["shard"]).read_text().splitlines()]
                       if manifest["shard"] else [])
            return manifest, records

    def test_startup_and_optional_drift_endpoints(self):
        manifest, records = self.capture("paired")
        self.assertTrue(manifest["complete"])
        clock = manifest["clock"]
        self.assertTrue(clock["cross_rank_calibrated"])
        self.assertTrue(clock["drift_checked"])
        self.assertEqual(clock["reference_world_rank"], 3)
        self.assertEqual(clock["driver_size"], 2)
        self.assertEqual(clock["startup"]["offset_ns"], -890)
        self.assertEqual(clock["final"]["offset_ns"], -885)
        self.assertEqual(clock["startup"]["uncertainty_ns"], 12)
        self.assertEqual(clock["final"]["uncertainty_ns"], 17)
        self.assertEqual(clock["method"], "root-roundtrip-midpoint")
        # Calibration metadata does not rewrite local event timestamps.
        begins = [r for r in records if r["kind"] == "span_begin"]
        ends = [r for r in records if r["kind"] == "span_end"]
        self.assertEqual(len(begins), 1)
        self.assertEqual(begins[0]["span_id"], ends[0]["span_id"])
        self.assertLessEqual(begins[0]["timestamp_ns"], ends[0]["timestamp_ns"])

    def test_failures_preserve_model_work_and_capture_loss(self):
        for mode, startup in (("failed", False), ("final_failed", True)):
            with self.subTest(mode=mode):
                manifest, records = self.capture(mode)
                self.assertTrue(manifest["finished"])
                self.assertFalse(manifest["complete"])
                self.assertEqual(manifest["statistics"]["clock_errors"], 1)
                self.assertEqual(manifest["clock"]["cross_rank_calibrated"], startup)
                self.assertFalse(manifest["clock"]["drift_checked"])
                self.assertTrue(any(r["kind"] == "span_end" for r in records))
        manifest, _ = self.capture("missing_final")
        self.assertFalse(manifest["complete"])
        self.assertTrue(manifest["clock"]["final_check_requested"])
        self.assertIsNone(manifest["clock"]["final"])
        self.assertEqual(manifest["statistics"]["clock_errors"], 1)

    def test_excluded_rank_retains_calibration(self):
        manifest, records = self.capture("excluded")
        self.assertFalse(manifest["selected"])
        self.assertIsNone(manifest["shard"])
        self.assertEqual(records, [])
        self.assertTrue(manifest["clock"]["cross_rank_calibrated"])
        self.assertTrue(manifest["clock"]["drift_checked"])

    def test_disabled_and_invalid_controls(self):
        for mode in ("disabled", "invalid"):
            self.assertIsNone(self.capture(mode)[0])


if __name__ == "__main__":
    unittest.main()
