"""Exercise real GPTL entry points and serialized collector output."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXECUTABLE = sys.argv.pop(1)


class GPTLTests(unittest.TestCase):
    def capture(self, mode="basic", depth=-1, debug=None):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "trace"
            environment = dict(os.environ)
            environment.pop("E3SM_TRACE_DEBUG_CONTEXT", None)
            if debug is not None:
                environment["E3SM_TRACE_DEBUG_CONTEXT"] = debug
            result = subprocess.run([EXECUTABLE, mode, str(output), str(depth)],
                                    env=environment, capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.last_stderr = result.stderr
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

    def test_lifecycle_loss_remains_visible(self):
        for mode in ("reset", "finalize"):
            with self.subTest(mode=mode):
                manifest, spans, _ = self.capture(mode)
                self.assertFalse(manifest["complete"])
                self.assertGreater(manifest["statistics"]["incomplete_spans"], 0)
                begins = [r for r in spans if r["kind"] == "span_begin"]
                recovered = next(r for r in begins if r["name"] == "recovered")
                callback = next(r for r in begins if r["name"] == "atm:run")
                self.assertEqual(recovered["parent_id"], callback["span_id"])

    def test_overlapping_timers_preserve_endpoints_and_future_context(self):
        for mode in ("overlap", "overlap_scope"):
            manifest, spans, _ = self.capture(mode, debug="1")
            self.assertTrue(manifest["complete"])
            self.assertEqual(self.diagnostics(), [])
            begins = self.paired(spans)
            outer = next(r for r in begins if r["name"] == "outer")
            inner = next(r for r in begins if r["name"] == "inner")
            ends = {r["span_id"]: r for r in spans if r["kind"] == "span_end"}
            self.assertLessEqual(outer["timestamp_ns"], inner["timestamp_ns"])
            self.assertLessEqual(inner["timestamp_ns"], ends[outer["span_id"]]["timestamp_ns"])
            self.assertLessEqual(ends[outer["span_id"]]["timestamp_ns"], ends[inner["span_id"]]["timestamp_ns"])
            child = next(r for r in begins if r["name"] == "after_outer")
            self.assertEqual(child["parent_id"], inner["span_id"])
            callback = next(r for r in begins if r["name"] == "atm:run" and r["parent_id"] == 0)
            recovered = next(r for r in begins if r["name"] == "recovered")
            self.assertEqual(recovered["parent_id"], callback["span_id"])
            if mode == "overlap_scope":
                job = next(r for r in begins if r["name"] == "atm:run" and r["parent_id"] == outer["span_id"])
                self.assertEqual(inner["parent_id"], job["span_id"])
        _, _, stats = self.capture("overlap")
        _, _, no_detail_stats = self.capture("overlap", depth=0)
        self.assertEqual(stats, no_detail_stats)
        self.assertIn("OUTER 1 0", stats)
        self.assertIn("INNER 1 0", stats)
        filtered, spans, _ = self.capture("overlap", depth=1)
        self.assertTrue(filtered["complete"])
        self.paired(spans)
        self.assertFalse(any(r["name"] == "inner" for r in spans))

    def test_overlapping_timers_survive_window_selection(self):
        manifest, spans, _ = self.capture("overlap_window")
        self.assertTrue(manifest["complete"])
        begins = self.paired(spans)
        inner = next(r for r in begins if r["name"] == "inner")
        self.assertTrue(inner["flags"] & 1)
        self.assertFalse(any(r["name"] == "outer" for r in spans))
        self.assertEqual(next(r for r in begins if r["name"] == "after_outer")["parent_id"], inner["span_id"])
        manifest, spans, _ = self.capture("overlap_outside", debug="1")
        self.assertTrue(manifest["complete"])
        self.assertEqual(self.diagnostics(), [])
        self.paired(spans)
        self.assertFalse(any(r["name"] in ("outer", "inner") for r in spans))

    def test_missing_and_already_stopped_timers(self):
        manifest, spans, _ = self.capture("stop_errors")
        self.assertFalse(manifest["complete"])
        self.assertEqual(manifest["statistics"]["context_errors"], 10)
        self.paired(spans)

    def diagnostics(self):
        prefix = "E3SM_TRACE_CONTEXT "
        return [json.loads(line[len(prefix):]) for line in self.last_stderr.splitlines() if line.startswith(prefix)]

    def test_opt_in_diagnostics_identify_context_failures(self):
        quiet, _, _ = self.capture("diagnostic_limit")
        self.assertEqual(self.diagnostics(), [])
        self.assertNotIn("E3SM_TRACE_DEBUG_CONTEXT enabled", self.last_stderr)
        enabled, _, _ = self.capture("diagnostic_limit", debug="1")
        self.assertIn("E3SM_TRACE_DEBUG_CONTEXT enabled world_rank=0", self.last_stderr)
        self.assertEqual(enabled["statistics"], quiet["statistics"])
        diagnostic = self.diagnostics()[0]
        self.assertEqual(diagnostic["reason"], "span end nesting mismatch")
        self.assertEqual(diagnostic["expected_name"], "atm:run")
        self.assertEqual(diagnostic["world_rank"], 0)
        self.assertEqual(diagnostic["thread_id"], 1)
        self.assertEqual(diagnostic["stack"][-1]["name"], 'quoted"\\timer\n\x01')
        self.assertEqual(diagnostic["stack"][-1]["recorded"], 1)
        self.capture("context_limit", debug="1")
        diagnostic = self.diagnostics()[0]
        self.assertEqual(diagnostic["reason"], "context depth limit")
        self.assertEqual(len(diagnostic["stack"]), 8)
        self.assertEqual(diagnostic["omitted_frames"], 120)
        for mode, reason in (("reset", "GPTL reset with open timers"),
                             ("finalize", "GPTL finalize with open timers"),
                             ("stop_errors", "GPTL stop failure")):
            self.capture(mode, debug="1")
            self.assertEqual(self.diagnostics()[0]["reason"], reason)

    def test_diagnostics_cap_and_escape_without_changing_loss_counts(self):
        quiet, _, _ = self.capture("diagnostic_limit")
        self.assertEqual(self.diagnostics(), [])
        enabled, spans, _ = self.capture("diagnostic_limit", debug="1")
        self.assertEqual(quiet["statistics"], enabled["statistics"])
        self.assertEqual(enabled["statistics"]["context_errors"], 40)
        reports = self.diagnostics()
        self.assertEqual(len(reports), 16)
        self.assertEqual([r["report"] for r in reports], list(range(1, 17)))
        self.assertTrue(reports[-1]["limit_reached"])
        self.assertEqual(reports[0]["reason"], "span end nesting mismatch")
        self.assertEqual(reports[0]["stack"][-1]["name"], 'quoted"\\timer\n\x01')
        self.paired(spans)
        for value in ("0", "true", ""):
            self.capture("diagnostic_limit", debug=value)
            self.assertEqual(self.diagnostics(), [])
            self.assertNotIn("E3SM_TRACE_DEBUG_CONTEXT enabled", self.last_stderr)
        self.capture("disabled", debug="1")
        self.assertEqual(self.diagnostics(), [])
        self.assertNotIn("E3SM_TRACE_DEBUG_CONTEXT enabled", self.last_stderr)
        self.capture("basic", debug="1")
        self.assertEqual(self.diagnostics(), [])

    def test_diagnostic_limit_is_shared_across_producer_threads(self):
        manifest, spans, stdout = self.capture("diagnostic_threaded", debug="1")
        if "THREADS_UNAVAILABLE" in stdout:
            self.skipTest("GPTL built without OpenMP")
        self.assertEqual(manifest["statistics"]["context_errors"], 80)
        reports = self.diagnostics()
        self.assertEqual(len(reports), 16)
        self.assertEqual(sorted(r["report"] for r in reports), list(range(1, 17)))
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
