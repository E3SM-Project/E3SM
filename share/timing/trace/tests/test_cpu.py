"""Check placement snapshots and their preservation in offline outputs."""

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


class CPUPlacementTests(unittest.TestCase):
    def test_thread_lifetimes_affinity_and_export(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary) / "capture"
            subprocess.run([EXECUTABLE, "capture", str(directory)], check=True, timeout=30)
            manifest = json.loads(next(directory.glob("*.manifest.json")).read_text())
            self.assertTrue(manifest["complete"])
            self.assertEqual(manifest["backends"]["cpu_sampler"], "unavailable")
            self.assertEqual(manifest["cpu_metadata"]["collection"], "thread-registration")
            rows = [json.loads(line) for line in next(directory.glob("*.jsonl")).read_text().splitlines()]
            threads = [r for r in rows if r["kind"] == "thread"]
            self.assertEqual(len({r["thread_id"] for r in threads}), len(threads))
            self.assertGreaterEqual(len(threads), 4)
            for thread in threads:
                p = thread["placement"]
                self.assertLessEqual(p["observation_start_ns"], p["observation_end_ns"])
                if sys.platform == "linux":
                    self.assertGreaterEqual(thread["os_thread_id"], 1)
                    self.assertGreaterEqual(p["logical_cpu"], 0)
                    self.assertEqual(p["affinity_status"], "available")
                    self.assertIn(p["logical_cpu"], p["affinity_cpus"])
            if sys.platform == "linux":
                allowed = threads[0]["placement"]["affinity_cpus"]
                for thread, target in zip(threads[1:4], (allowed[0], allowed[-1], allowed[0])):
                    self.assertEqual(thread["placement"]["affinity_cpus"], [target])
                    self.assertEqual(thread["placement"]["logical_cpu"], target)
                    # Workers inherit component ancestry without altering the parent snapshot.
                    begin = next(r for r in rows if r["kind"] == "span_begin"
                                 and r["thread_id"] == thread["thread_id"])
                    root = next(r for r in rows if r["kind"] == "span_begin" and r["thread_id"] == 1)
                    self.assertEqual(begin["parent_id"], root["span_id"])
            omp_workers = [r for r in threads if r["openmp"]["level"] == 1]
            if threads[0]["openmp"]["thread_id"] is not None:
                # The main thread's first-registration snapshot is outside the team.
                self.assertEqual(threads[0]["openmp"], dict(thread_id=0, team_size=1, level=0))
                self.assertEqual(len(omp_workers), 1)
                self.assertEqual(omp_workers[0]["openmp"], dict(thread_id=1, team_size=2, level=1))
            with Capture(directory) as capture:
                self.assertEqual(capture.report(io.StringIO()), 0)
                output = io.StringIO()
                capture.merge(output)
                merged = [json.loads(line) for line in output.getvalue().splitlines()]
                metadata = [r for r in merged if r["kind"] == "thread_metadata"]
                for original, result in zip(threads, metadata):
                    self.assertEqual(result["placement"], original["placement"])
                    self.assertEqual(result["openmp"], original["openmp"])
                viewer = io.StringIO()
                export(capture, viewer)
                events = json.loads(viewer.getvalue())["traceEvents"]
                observed = [r["args"] for r in events if r["name"] == "e3sm_thread_metadata"]
                self.assertEqual(observed, metadata)

    @unittest.skipUnless(sys.platform == "linux", "Linux sysfs fixture")
    def test_topology_available_missing_and_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            topology = root / "cpu7" / "topology"
            topology.mkdir(parents=True)
            core = topology / "core_id"
            socket = topology / "physical_package_id"
            core.write_text("3\n")
            socket.write_text("2\n")
            (root / "cpu7" / "node4").mkdir()
            def probe():
                result = subprocess.run([EXECUTABLE, "topology", str(root)], check=True,
                                        capture_output=True, text=True, timeout=30)
                return list(map(int, result.stdout.split()))
            self.assertEqual(probe(), [3, 2, 4])
            for value in ("-1\n", "oops\n", "2147483648\n", "3 trailing\n", "9" * 100 + "\n", ""):
                core.write_text(value)
                self.assertEqual(probe(), [-1, 2, 4])
            socket.unlink()
            (root / "cpu7" / "node4").rmdir()
            self.assertEqual(probe(), [-1, -1, -1])


if __name__ == "__main__":
    unittest.main()
