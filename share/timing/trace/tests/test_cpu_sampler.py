"""Validate real Linux accounting, CPU coverage, loss, and offline outputs."""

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
from trace_cpu_analysis import write_summary

EXECUTABLE = str(Path(sys.argv.pop(1)).resolve())
FALLBACK = str(Path(sys.argv.pop(1)).resolve())


class CPUSamplerTests(unittest.TestCase):
    def run_capture(self, mode, executable=EXECUTABLE):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        directory = Path(temporary.name) / "capture"
        result = subprocess.run([executable, mode, str(directory)], capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        if mode == "trace_disabled":
            self.assertFalse(directory.exists())
            return
        m = json.loads(next(directory.glob("*.manifest.json")).read_text())
        rows = [json.loads(line) for line in (directory / m["shard"]).read_text().splitlines()] if m["shard"] else []
        tids = {int(line.split()[1]): int(line.split()[2]) for line in result.stdout.splitlines() if line.startswith("THREAD ")}
        return directory, m, rows, tids

    def test_disabled_excluded_and_unavailable(self):
        self.run_capture("trace_disabled")
        for mode in ("disabled", "excluded"):
            _, m, rows, _ = self.run_capture(mode)
            self.assertEqual(m["backends"]["cpu_sampler"], mode)
            self.assertEqual(m["statistics"]["cpu_event_bytes"], 0)
            self.assertFalse(any(r["kind"].startswith("cpu_") for r in rows))
            self.assertTrue(m["complete"])
        _, m, rows, _ = self.run_capture("sample", FALLBACK)
        self.assertEqual(m["backends"]["cpu_sampler"], "unavailable")
        self.assertEqual(m["statistics"]["cpu_errors"], 1)
        self.assertFalse(m["complete"])
        self.assertEqual(m["statistics"]["cpu_event_bytes"], 0)

    @unittest.skipUnless(sys.platform == "linux", "Linux scheduled accounting")
    def test_busy_sleeping_and_unregistered_workers(self):
        directory, m, rows, tids = self.run_capture("sample")
        self.assertTrue(m["complete"])
        self.assertEqual(m["backends"]["cpu_sampler"], "enabled")
        self.assertGreater(m["cpu_sampling"]["tick_hz"], 0)
        metadata = {r["sample_thread_id"]: r for r in rows if r["kind"] == "cpu_thread"}
        self.assertEqual(sum(r["sampler"] for r in metadata.values()), 1)
        for kind, tid in tids.items():
            thread = next(r for r in metadata.values() if r["os_thread_id"] == tid)
            self.assertEqual(thread["host_thread_id"] is not None, kind == 2)
            self.assertTrue(thread["not_seen_in_last_scan"])
        samples = [r for r in rows if r["kind"] == "cpu_sample"]
        self.assertEqual(len(samples), m["cpu_sampling"]["records"])
        self.assertEqual(len({r["sampling_window"] for r in samples}), 1)
        with Capture(directory) as capture:
            self.assertEqual(capture.report(io.StringIO()), 0)
            output = io.StringIO()
            write_summary(capture, output)
            summary = json.loads(output.getvalue())
            threads = {t["os_thread_id"]: t for t in summary["ranks"][0]["threads"]}
            total = lambda thread: sum(r["scheduled_cpu_ns"] for r in thread["metrics"])
            self.assertGreater(total(threads[tids[1]]), 100000000)
            self.assertLess(total(threads[tids[0]]), 30000000)
            self.assertTrue(all(r["attribution"] == "unknown" for r in threads[tids[1]]["metrics"]))
            self.assertGreater(sum(r["scheduled_cpu_ns"] for r in threads[tids[2]]["metrics"] if r["attribution"] == "component"), 30000000)
            viewer = io.StringIO()
            export(capture, viewer)
            events = json.loads(viewer.getvalue())["traceEvents"]
            self.assertTrue(any(r["ph"] == "C" for r in events))
            tracks = [r for r in events if r["name"] == "e3sm_cpu_track"]
            self.assertEqual(len(tracks), len(metadata))
            self.assertTrue(any(r["args"]["sampler"] for r in tracks))
            host_ids = {r["thread_id"] for r in rows if r["kind"] == "thread"}
            self.assertFalse(host_ids & {r["tid"] for r in tracks})

    @unittest.skipUnless(sys.platform == "linux", "Linux scheduled accounting")
    def test_overflow_and_separate_windows(self):
        directory, m, rows, _ = self.run_capture("overflow")
        self.assertFalse(m["complete"])
        self.assertGreater(m["statistics"]["cpu_dropped_records"], 0)
        self.assertEqual(m["statistics"]["dropped_records"], 0)
        self.assertLessEqual(m["statistics"]["cpu_event_bytes"], m["configuration"]["cpu_buffer_bytes"])
        self.assertEqual(m["cpu_sampling"]["records"], 1)
        self.assertGreater(len([r for r in rows if r["kind"] == "cpu_thread"]), 1)
        directory, m, rows, _ = self.run_capture("windows")
        samples = [r for r in rows if r["kind"] == "cpu_sample"]
        self.assertEqual(len({r["sampling_window"] for r in samples}), 2)
        with Capture(directory) as capture:
            output = io.StringIO()
            export(capture, output)
            events = json.loads(output.getvalue())["traceEvents"]
            intervals = [r["args"] for r in events if r["name"] == "CPU accounting interval"]
            self.assertTrue(intervals)
            self.assertTrue(all(r["duration_ns"] < 180000000 for r in intervals))


if __name__ == "__main__":
    unittest.main()
