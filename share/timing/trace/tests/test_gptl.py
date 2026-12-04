"""Exercise real GPTL entry points and serialized collector output."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXECUTABLE = sys.argv.pop(1)


class GPTLTests(unittest.TestCase):
    def capture(self, mode="basic", depth=-1):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "trace"
            result = subprocess.run([EXECUTABLE, mode, str(output), str(depth)],
                                    capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            manifests = list(output.glob("*.manifest.json"))
            if not manifests:
                return None, [], result.stdout
            manifest = json.loads(manifests[0].read_text())
            records = [json.loads(line) for line in (output / manifest["shard"]).read_text().splitlines()]
            names = {r["name_id"]: r["value"] for r in records if r["kind"] == "name"}
            spans = [dict(r, name=names[r["name_id"]]) for r in records
                     if r["kind"] in ("span_begin", "span_end")]
            return manifest, spans, result.stdout

    def paired(self, spans):
        begins = {r["span_id"]: r for r in spans if r["kind"] == "span_begin"}
        ends = {r["span_id"]: r for r in spans if r["kind"] == "span_end"}
        self.assertEqual(begins.keys(), ends.keys())
        for token, begin in begins.items():
            end = ends[token]
            self.assertGreaterEqual(end["timestamp_ns"], begin["timestamp_ns"])
            for field in ("name_id", "thread_id", "component_id", "parent_id", "region_kind"):
                self.assertEqual(end[field], begin[field])
        return list(begins.values())

    def test_entry_points_prefix_recursion_and_aggregates(self):
        manifest, spans, stdout = self.capture()
        self.assertTrue(manifest["complete"])
        begins = self.paired(spans)
        parent = next(r for r in begins if r["name"] == "atm/parent")
        callback = next(r for r in begins if r["name"] == "atm:run")
        self.assertEqual(parent["parent_id"], callback["span_id"])
        for name in ("atm/child", "atm/prefixed_handle", "atm/fortran_handle", "1234"):
            child = next(r for r in begins if r["name"] == name)
            self.assertEqual(child["parent_id"], parent["span_id"])
            self.assertEqual(child["component_id"], callback["component_id"])
            self.assertEqual(child["region_kind"], "gptl")
        names = [r["name"] for r in begins]
        self.assertEqual(names.count("atm/parent"), 1)
        self.assertEqual(names.count("cached"), 2)
        self.assertIn("cached_f", names)
        self.assertIn("new/child", names)
        for absent in ("atm/aggregate", "atm/aggregate_f", "disabled", "before_capture", "after_capture"):
            self.assertNotIn(absent, names)
        self.assertEqual(manifest["statistics"]["aggregate_timers"], 3)
        self.assertIn("AGGREGATE 4 0 3.25", stdout)
        self.assertIn("PARENT 2 0", stdout)

    def test_opt_in_and_summary_accounting(self):
        enabled, _, enabled_stats = self.capture()
        disabled, spans, disabled_stats = self.capture(depth=0)
        self.assertEqual(enabled_stats, disabled_stats)
        self.assertEqual(len(self.paired(spans)), 1)
        self.assertEqual(disabled["backends"]["gptl_observer"], "disabled")
        self.assertEqual(enabled["backends"]["gptl_observer"], "enabled")
        self.assertIsNone(self.capture("disabled")[0])

    def test_detail_filter_preserves_driver_context(self):
        manifest, spans, _ = self.capture(depth=1)
        self.assertTrue(manifest["complete"])
        names = [r["name"] for r in self.paired(spans)]
        self.assertIn("atm/parent", names)
        self.assertNotIn("atm/child", names)
        self.assertIn("new/child", names)
        self.assertEqual(manifest["configuration"]["detail_limit"], 1)

    def test_registration_and_recursion_guard(self):
        self.assertIsNone(self.capture("registration")[0])
        self.assertIsNone(self.capture("conflict")[0])

    def test_gptl_depth_limits_available_detail(self):
        manifest, spans, _ = self.capture("gptl_depth")
        self.assertTrue(manifest["complete"])
        names = [r["name"] for r in self.paired(spans)]
        self.assertIn("atm/parent", names)
        self.assertNotIn("atm/child", names)

    def test_worker_attribution_and_nesting(self):
        manifest, spans, stdout = self.capture("threaded")
        if "THREADS_UNAVAILABLE" in stdout:
            self.skipTest("GPTL built without OpenMP")
        self.assertTrue(manifest["complete"])
        begins = self.paired(spans)
        callback = next(r for r in begins if r["name"] == "atm:run")
        workers = [r for r in begins if r["name"] == "worker"]
        self.assertEqual(len(workers), 2)
        self.assertEqual(len({r["thread_id"] for r in workers}), 2)
        self.assertEqual({r["gptl_thread_id"] for r in workers}, {0, 1})
        for worker in workers:
            self.assertEqual(worker["parent_id"], callback["span_id"])
            self.assertEqual(worker["component_id"], callback["component_id"])
            child = next(r for r in begins if r["name"] == "worker_child"
                         and r["thread_id"] == worker["thread_id"])
            self.assertEqual(child["parent_id"], worker["span_id"])

    def test_mismatch_and_lifecycle_loss_remain_visible(self):
        for mode in ("mismatch", "reset", "finalize"):
            with self.subTest(mode=mode):
                manifest, spans, _ = self.capture(mode)
                self.assertFalse(manifest["complete"])
                self.assertGreater(manifest["statistics"]["incomplete_spans"], 0)
                begins = [r for r in spans if r["kind"] == "span_begin"]
                recovered = next(r for r in begins if r["name"] == "recovered")
                callback = next(r for r in begins if r["name"] == "atm:run")
                self.assertEqual(recovered["parent_id"], callback["span_id"])

    def test_missing_and_already_stopped_timers(self):
        manifest, spans, _ = self.capture("stop_errors")
        self.assertFalse(manifest["complete"])
        self.assertEqual(manifest["statistics"]["context_errors"], 10)
        self.paired(spans)

    def test_deferred_job_and_filtered_context(self):
        manifest, spans, _ = self.capture("deferred")
        self.assertTrue(manifest["complete"])
        begins = self.paired(spans)
        parent = next(r for r in begins if r["name"] == "job_parent")
        child = next(r for r in begins if r["name"] == "job_child")
        self.assertEqual(child["parent_id"], parent["span_id"])
        self.assertEqual({r["step"] for r in begins}, {1})
        self.assertEqual({r["model_seconds"] for r in begins}, {0})
        manifest, spans, _ = self.capture("filtered_context", depth=1)
        self.assertTrue(manifest["complete"])
        begins = self.paired(spans)
        visible = next(r for r in begins if r["name"] == "visible")
        job = next(r for r in begins if r["flags"] & 4)
        self.assertEqual(job["parent_id"], visible["span_id"])
        self.assertEqual(job["component_id"], visible["component_id"])
        self.assertFalse(any(r["name"] == "filtered" for r in begins))
        manifest, spans, _ = self.capture("context_limit")
        self.assertFalse(manifest["complete"])
        self.assertGreater(manifest["statistics"]["context_errors"], 0)
        self.paired(spans)

    def test_window_admission_and_bounded_overflow(self):
        manifest, spans, _ = self.capture("window")
        self.assertTrue(manifest["complete"])
        begins = self.paired(spans)
        crossing = next(r for r in begins if r["name"] == "cross_window")
        child = next(r for r in begins if r["name"] == "window_child")
        self.assertTrue(crossing["flags"] & 1)
        self.assertEqual(child["parent_id"], crossing["span_id"])
        manifest, _, _ = self.capture("overflow")
        self.assertFalse(manifest["complete"])
        self.assertGreater(manifest["statistics"]["dropped_records"], 0)
        self.assertLessEqual(manifest["statistics"]["event_bytes"], 512)


if __name__ == "__main__":
    unittest.main()
