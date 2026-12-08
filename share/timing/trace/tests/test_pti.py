"""Compile against supplied PTI headers and exercise a deterministic provider."""

import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

COMPILER = sys.argv.pop(1)
HEADERS = sys.argv.pop(1)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from trace_merge import Capture
from trace_export import export


class PTIAdapterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        root = Path(cls.temp.name)
        cls.library = root / "libpti_view.so"
        cls.executable = root / "gpu_pti_test"
        flags = [COMPILER, "-std=c11", "-Wall", "-Wextra", "-Werror", "-pthread"]
        def compile(command):
            result = subprocess.run(command, capture_output=True, text=True)
            if result.returncode:
                raise RuntimeError(result.stdout + result.stderr)
        compile(flags + ["-shared", "-fPIC", "-I" + HEADERS, str(HERE / "fake_pti.c"),
                         "-o", str(cls.library)])
        compile(flags + ["-DE3SM_TRACE_PTI_GPU", "-DE3SM_GPU_TEST_PROVIDER",
                                '-DE3SM_TRACE_PTI_LIBRARY="' + str(cls.library) + '"',
                                "-I" + HEADERS, "-I" + str(HERE.parent), str(HERE / "gpu_test.c"),
                                *(str(HERE.parent / name) for name in ("trace.c", "trace_clock.c", "trace_cpu.c",
                                    "trace_cpu_sampler.c", "trace_gpu.c", "trace_pti.c", "trace_writer.c")),
                                "-ldl", "-o", str(cls.executable)])

    def run_capture(self, mode, environment=None):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        env = os.environ.copy()
        env.update(environment or {})
        run = subprocess.run([str(self.executable), temp.name, mode, str(self.library)], env=env,
                             capture_output=True, text=True, timeout=30)
        self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
        m = json.loads(next(Path(temp.name).glob("*.manifest.json")).read_text())
        rows = [] if not m["selected"] else [json.loads(line) for line in (Path(temp.name) / m["shard"]).read_text().splitlines()]
        return m, rows, temp.name

    def test_disabled_and_excluded_do_not_call_pti(self):
        for mode in ("disabled", "excluded"):
            m, rows, _ = self.run_capture(mode)
            self.assertEqual(m["backends"]["pti"], mode)
            self.assertEqual(m["statistics"]["gpu_event_bytes"], 0)
            self.assertEqual(m["gpu_collection"]["delivery_buffer_bytes"], 0)
            self.assertEqual(m["gpu_collection"]["launch_snapshot_bytes"], 0)

    def test_delayed_delivery_and_unregistered_worker_launch(self):
        for mode in ("normal", "worker"):
            m, rows, path = self.run_capture(mode)
            self.assertTrue(m["complete"])
            self.assertEqual(m["statistics"]["gpu_records"], 1)
            self.assertEqual(m["statistics"]["gpu_pending"], 0)
            r = next(r for r in rows if r["kind"] == "gpu_activity")
            end = next(r for r in rows if r["kind"] == "span_end")
            self.assertGreater(r["timestamp_ns"], end["timestamp_ns"])
            self.assertTrue(r["correlated"])
            if mode == "worker": self.assertTrue(r["flags"] & 64)
            with Capture(path) as capture:
                out = io.StringIO()
                export(capture, out)
                event = next(e for e in json.loads(out.getvalue())["traceEvents"] if e.get("cat", "").startswith("e3sm-gpu"))
                self.assertEqual(event["args"]["component"], "atm")
                self.assertEqual(capture.report(io.StringIO()), 0)

    def test_copy_fill_and_peer_copy(self):
        m, rows, path = self.run_capture("transfers")
        self.assertTrue(m["complete"])
        self.assertEqual(m["statistics"]["gpu_records"], 3)
        activities = [r for r in rows if r["kind"] == "gpu_activity"]
        self.assertEqual(sorted(r["activity"] for r in activities), ["copy", "copy", "fill"])
        self.assertTrue(all(r["correlated"] for r in activities))
        self.assertTrue(any(r["peer_uuid"] for r in activities))

    def test_long_name_truncation_preserves_utf8_and_reports_limit(self):
        m, rows, _ = self.run_capture("normal", {"E3SM_PTI_TEST_LONG_NAME": "1"})
        self.assertTrue(m["complete"])
        activity = next(r for r in rows if r["kind"] == "gpu_activity")
        self.assertTrue(activity["name_truncated"])
        self.assertEqual(activity["name"], "A" * 254)

    def test_outside_windows_not_retained_and_malformed_delivery_reported(self):
        m, rows, _ = self.run_capture("outside")
        self.assertTrue(m["complete"])
        self.assertEqual(m["statistics"]["gpu_records"], 0)
        m, rows, _ = self.run_capture("malformed")
        self.assertFalse(m["complete"])
        self.assertGreater(m["statistics"]["gpu_errors"], 0)
        self.assertEqual(m["statistics"]["gpu_records"], 0)

    def test_duplicate_and_mismatched_correlation_never_invent_ownership(self):
        for mode in ("duplicate", "mismatch"):
            m, rows, path = self.run_capture(mode)
            self.assertFalse(m["complete"])
            self.assertGreater(m["statistics"]["gpu_correlation_errors"], 0)
            with Capture(path) as capture:
                r = next(r for r in capture.events() if r["kind"] == "gpu_activity")
                self.assertEqual(r["attribution"], "unknown")
                self.assertEqual(r["component"], "unknown")

    def test_bounded_records_delivery_buffers_and_pending_table(self):
        for mode, field in (("overflow", "gpu_dropped_records"), ("buffers", "gpu_buffer_limit_hits"),
                            ("pending_limit", "gpu_buffer_limit_hits"), ("pending", "gpu_pending")):
            m, rows, _ = self.run_capture(mode)
            self.assertFalse(m["complete"])
            self.assertGreater(m["statistics"][field], 0)
            self.assertEqual(m["statistics"]["dropped_records"], 0)
            self.assertEqual(m["statistics"]["context_errors"], 0)

    def test_unknown_correlation_and_backend_failures(self):
        m, rows, _ = self.run_capture("unknown")
        r = next(r for r in rows if r["kind"] == "gpu_activity")
        self.assertFalse(r["correlated"])
        self.assertEqual(r["component_id"], 0)
        self.assertEqual(m["statistics"]["gpu_correlation_errors"], 1)
        for flag in ("E3SM_PTI_TEST_BAD_VERSION", "E3SM_PTI_TEST_FAIL_ENABLE", "E3SM_PTI_TEST_FAIL_FLUSH"):
            m, rows, _ = self.run_capture("unavailable", {flag: "1"})
            self.assertFalse(m["complete"])
            self.assertGreater(m["statistics"]["gpu_errors"], 0)
            self.assertEqual(m["statistics"]["context_errors"], 0)
            if flag == "E3SM_PTI_TEST_FAIL_ENABLE":
                self.assertEqual(m["gpu_collection"]["first_pti_result"], 50)
            if flag == "E3SM_PTI_TEST_BAD_VERSION":
                self.assertEqual(m["gpu_collection"]["loader_status"], "unsupported-runtime-version")


if __name__ == "__main__":
    unittest.main()
