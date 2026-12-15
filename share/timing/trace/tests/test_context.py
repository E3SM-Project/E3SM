"""Validate callback context inheritance and explicit propagation with pthreads."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


EXECUTABLE = sys.argv.pop(1)


class ContextTests(unittest.TestCase):
    def capture(self, scenario, stem=None):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        output = Path(directory.name) / "trace"
        subprocess.run([EXECUTABLE, scenario, str(output)], check=True, timeout=30)
        if scenario == "disabled":
            self.assertFalse(output.exists())
            return None, []
        manifest = json.loads((output / f"{stem or scenario}.driver1.rank000000.manifest.json").read_text())
        records = [json.loads(line) for line in (output / manifest["shard"]).read_text().splitlines()]
        self.assertTrue(manifest["finished"])
        if manifest["complete"]:
            begins = {r["span_id"]: r for r in records if r["kind"] == "span_begin"}
            ends = {r["span_id"]: r for r in records if r["kind"] == "span_end"}
            self.assertEqual(begins.keys(), ends.keys())
            for span_id, begin in begins.items():
                end = ends[span_id]
                self.assertGreaterEqual(end["timestamp_ns"], begin["timestamp_ns"])
                for key in ("parent_id", "component_id", "component_instance", "communicator_id",
                            "thread_id", "step", "model_date", "model_seconds", "invocation"):
                    self.assertEqual(begin[key], end[key])
        return manifest, records

    def test_worker_inheritance_and_unknown_after_callback(self):
        manifest, records = self.capture("inherit")
        self.assertTrue(manifest["complete"])
        starts = [r for r in records if r["kind"] == "span_begin"]
        self.assertEqual(len(starts), 3)
        callback = next(r for r in starts if r["flags"] == 0)
        inherited = next(r for r in starts if r["flags"] & 64)
        unknown = next(r for r in starts if r["flags"] & 16)
        self.assertEqual(inherited["parent_id"], callback["span_id"])
        self.assertNotEqual(inherited["thread_id"], callback["thread_id"])
        self.assertEqual((inherited["component_id"], inherited["component_instance"],
                          inherited["communicator_id"], inherited["invocation"]), (2, 2, 7, 3))
        self.assertEqual((unknown["component_id"], unknown["parent_id"]), (0, 0))
        self.assertFalse(unknown["flags"] & 32)

    def test_concurrent_and_nested_callbacks_are_ambiguous_to_workers(self):
        for scenario in ("ambiguous", "nested"):
            with self.subTest(scenario=scenario):
                manifest, records = self.capture(scenario)
                self.assertTrue(manifest["complete"])
                starts = [r for r in records if r["kind"] == "span_begin"]
                self.assertEqual(len(starts), 4)
                ambiguous = next(r for r in starts if r["flags"] & 32)
                self.assertTrue(ambiguous["flags"] & 16)
                self.assertEqual((ambiguous["component_id"], ambiguous["parent_id"]), (0, 0))
                recovered = next(r for r in starts if r["flags"] & 64)
                self.assertEqual(recovered["component_id"], 2)
                self.assertFalse(recovered["flags"] & 16)
                self.assertIn(recovered["parent_id"], {r["span_id"] for r in starts})

    def test_explicit_snapshot_outlives_callback(self):
        manifest, records = self.capture("explicit")
        self.assertTrue(manifest["complete"])
        starts = [r for r in records if r["kind"] == "span_begin"]
        callback = next(r for r in starts if r["flags"] == 0)
        child = next(r for r in starts if r["flags"] & 128)
        end = next(r for r in records if r["kind"] == "span_end" and r["span_id"] == callback["span_id"])
        self.assertGreaterEqual(child["timestamp_ns"], end["timestamp_ns"])
        self.assertEqual(child["parent_id"], callback["span_id"])
        self.assertEqual((child["step"], child["model_seconds"], child["component_id"]), (1, 60, 2))
        self.assertTrue(any(r["component_id"] == 3 for r in starts))
        propagated = [r for r in starts if r["flags"] & 128]
        self.assertEqual(len(propagated), 2)
        self.assertEqual({r["step"] for r in propagated}, {1})
        self.assertEqual(propagated[1]["parent_id"], propagated[0]["span_id"])

    def test_filtered_context_does_not_create_wrong_component_spans(self):
        manifest, records = self.capture("filtered")
        self.assertTrue(manifest["complete"])
        self.assertFalse(any(r["kind"] == "span_begin" for r in records))

    def test_overflow_has_unavailable_parent_and_visible_loss(self):
        manifest, records = self.capture("overflow")
        self.assertFalse(manifest["complete"])
        self.assertGreater(manifest["statistics"]["dropped_records"], 0)
        child = next(r for r in records if r["kind"] == "span_begin")
        self.assertTrue(child["flags"] & 8)
        self.assertEqual(child["parent_id"], 0)
        self.assertEqual(child["component_id"], 2)

    def test_window_admission_refreshes_callback_parent(self):
        manifest, records = self.capture("boundary")
        self.assertTrue(manifest["complete"])
        starts = [r for r in records if r["kind"] == "span_begin"]
        callback = next(r for r in starts if r["flags"] & 1)
        child = next(r for r in starts if r["flags"] & 64)
        self.assertEqual(child["parent_id"], callback["span_id"])
        self.assertEqual(child["step"], 1)
        self.assertFalse(child["flags"] & 1)

    def test_unknown_context_is_not_selected_as_coupler_work(self):
        manifest, records = self.capture("unknown_filter")
        self.assertTrue(manifest["complete"])
        self.assertFalse(any(r["kind"] == "span_begin" for r in records))

    def test_explicit_component_identity_survives_unknown_filtered_parent(self):
        manifest, records = self.capture("legacy_parent")
        self.assertTrue(manifest["complete"])
        starts = [r for r in records if r["kind"] == "span_begin"]
        self.assertEqual(len(starts), 2)
        self.assertEqual({r["component_id"] for r in starts}, {2})
        self.assertFalse(any(r["flags"] & 16 for r in starts))
        self.assertTrue(starts[0]["flags"] & 4)
        self.assertEqual(starts[1]["parent_id"], starts[0]["span_id"])

    def test_disabled_and_reinitialized_context(self):
        self.capture("disabled")
        manifest, records = self.capture("stale", "stale_second")
        self.assertFalse(manifest["complete"])
        self.assertEqual(manifest["statistics"]["context_errors"], 1)
        self.assertFalse(any(r["kind"] == "span_begin" for r in records))


if __name__ == "__main__":
    unittest.main()
