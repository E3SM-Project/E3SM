import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


COLLECTOR = sys.argv.pop(1)
FORTRAN = sys.argv.pop(1)


class CollectorTests(unittest.TestCase):
    def run_capture(self, scenario):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        output = Path(temporary.name) / "trace"
        subprocess.run([COLLECTOR, scenario, str(output)], check=True)
        return output

    def read_capture(self, output, stem):
        manifest = json.loads((output / f"{stem}.manifest.json").read_text())
        records = []
        if manifest["shard"]:
            shard = output / manifest["shard"]
            self.assertTrue(shard.read_bytes().endswith(b"\n"))
            records = [json.loads(line) for line in shard.read_text().splitlines()]
        return manifest, records

    def test_disabled_and_invalid_configuration_write_nothing(self):
        for scenario in ("disabled", "invalid"):
            with self.subTest(scenario=scenario):
                self.assertFalse(self.run_capture(scenario).exists())

    def test_nested_spans_and_json_escaping(self):
        output = self.run_capture("basic")
        manifest, records = self.read_capture(output, "basic.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        self.assertTrue(manifest["finished"])
        self.assertEqual(manifest["version"], 1)
        self.assertFalse(manifest["clock"]["cross_rank_calibrated"])
        self.assertIn('quoted"name\\line\n', [record["value"] for record in records if record["kind"] == "name"])
        spans = [record for record in records if record["kind"].startswith("span_")]
        self.assertEqual(len(spans), 4)
        self.assertEqual(spans[1]["parent_id"], spans[0]["span_id"])
        self.assertEqual(spans[1]["span_id"], spans[2]["span_id"])
        self.assertEqual(spans[0]["span_id"], spans[3]["span_id"])
        self.assertEqual(spans[0]["model_date"], 20000101)
        self.assertEqual(spans[0]["communicator_id"], 7)
        self.assertEqual(sorted(record["timestamp_ns"] for record in spans),
                         [record["timestamp_ns"] for record in spans])

    def test_overflow_remains_visible(self):
        output = self.run_capture("overflow")
        manifest, records = self.read_capture(output, "overflow.driver1.rank000000")
        self.assertFalse(manifest["complete"])
        self.assertEqual(manifest["statistics"]["dropped_records"], 1)
        self.assertEqual(manifest["statistics"]["incomplete_spans"], 1)
        self.assertEqual(records[-1]["dropped_records"], 1)
        self.assertLessEqual(manifest["statistics"]["event_bytes"],
                             manifest["configuration"]["buffer_bytes"])

    def test_threaded_nesting_and_unique_span_ids(self):
        output = self.run_capture("threaded")
        manifest, records = self.read_capture(output, "threaded.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        begins = [record for record in records if record["kind"] == "span_begin"]
        self.assertEqual(len(begins), 320)
        self.assertEqual(len({record["span_id"] for record in begins}), 320)
        threads = [record for record in records if record["kind"] == "thread"]
        self.assertEqual(len(threads), 9)
        for thread in threads:
            spans = [record for record in records if record.get("thread_id") == thread["thread_id"]
                     and record["kind"].startswith("span_")]
            stack = []
            for record in spans:
                if record["kind"] == "span_begin":
                    self.assertEqual(record["parent_id"], stack[-1] if stack else 0)
                    stack.append(record["span_id"])
                else:
                    self.assertEqual(stack.pop(), record["span_id"])
            self.assertEqual(stack, [])

    def test_window_boundaries_are_flagged(self):
        output = self.run_capture("partial")
        manifest, records = self.read_capture(output, "partial.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        spans = [record for record in records if record["kind"].startswith("span_")]
        self.assertEqual(spans[0]["flags"], 1)
        self.assertEqual(spans[-1]["flags"], 2)
        self.assertEqual([record["step"] for record in records if record["kind"] == "step"], [1, 6])

    def test_span_covering_entire_window_is_preserved(self):
        output = self.run_capture("whole_window")
        manifest, records = self.read_capture(output, "whole_window.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        spans = [record for record in records if record["kind"].startswith("span_")]
        self.assertEqual(len(spans), 2)
        self.assertEqual(spans[0]["span_id"], spans[1]["span_id"])
        self.assertTrue(spans[0]["flags"] & 1)
        self.assertTrue(spans[1]["flags"] & 2)

    def test_unclosed_span_overlapping_window_is_incomplete(self):
        output = self.run_capture("open_window")
        manifest, records = self.read_capture(output, "open_window.driver1.rank000000")
        self.assertFalse(manifest["complete"])
        self.assertEqual(manifest["statistics"]["incomplete_spans"], 1)
        self.assertEqual(sum(record["kind"] == "span_begin" for record in records), 1)

    def test_missing_ends_and_mismatches_are_incomplete(self):
        for scenario in ("unclosed", "mismatch"):
            with self.subTest(scenario=scenario):
                output = self.run_capture(scenario)
                manifest, _ = self.read_capture(output, f"{scenario}.driver1.rank000000")
                self.assertFalse(manifest["complete"])
                self.assertGreater(manifest["statistics"]["incomplete_spans"] +
                                   manifest["statistics"]["context_errors"], 0)

    def test_excluded_rank_has_metadata_without_event_storage(self):
        output = self.run_capture("excluded")
        manifest, records = self.read_capture(output, "excluded.driver1.rank000000")
        self.assertFalse(manifest["selected"])
        self.assertIsNone(manifest["shard"])
        self.assertEqual(records, [])
        self.assertEqual(manifest["statistics"]["event_bytes"], 0)

    def test_component_filter(self):
        output = self.run_capture("filtered")
        manifest, records = self.read_capture(output, "filtered.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        self.assertFalse(any(record["kind"].startswith("span_") for record in records))

    def test_component_and_membership_metadata(self):
        for scenario in ("metadata", "metadata_excluded"):
            with self.subTest(scenario=scenario):
                output = self.run_capture(scenario)
                manifest, records = self.read_capture(output, f"{scenario}.driver1.rank000000")
                self.assertTrue(manifest["complete"])
                self.assertEqual(manifest["components"], [
                    {"component_id": 2, "slot": "atm", "implementation": "eamxx",
                     "component_instance": 1, "communicator_id": 7},
                    {"component_id": 2, "slot": "atm", "implementation": "eamxx",
                     "component_instance": 2, "communicator_id": 8},
                ])
                self.assertEqual(manifest["communicators"], [
                    {"communicator_id": 7, "local_rank": 0, "size": 2, "nthreads": 4},
                    {"communicator_id": 8, "local_rank": -1, "size": 1, "nthreads": 2},
                    {"communicator_id": 9, "local_rank": -1, "size": 0, "nthreads": 1},
                ])
                if scenario == "metadata_excluded":
                    self.assertIsNone(manifest["shard"])
                    self.assertEqual(manifest["statistics"]["event_bytes"], 0)
                    self.assertEqual(records, [])

    def test_metadata_capacity_loss_is_visible(self):
        output = self.run_capture("metadata_limit")
        manifest, _ = self.read_capture(output, "metadata_limit.driver1.rank000000")
        self.assertFalse(manifest["complete"])
        self.assertEqual(manifest["statistics"]["metadata_limit_hits"], 2)
        self.assertEqual(len(manifest["components"]), 4096)
        self.assertEqual(len(manifest["communicators"]), 4096)

    def test_filtered_parent_is_identified(self):
        output = self.run_capture("filtered_parent")
        manifest, records = self.read_capture(output, "filtered_parent.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        spans = [record for record in records if record["kind"].startswith("span_")]
        self.assertEqual(len(spans), 2)
        self.assertEqual(spans[0]["parent_id"], 0)
        self.assertTrue(spans[0]["flags"] & 4)

    def test_init_and_final_capture_without_run_steps(self):
        output = self.run_capture("init_final")
        manifest, records = self.read_capture(output, "init_final.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        self.assertEqual([record["phase"] for record in records if record["kind"] == "span_begin"], [1, 3])

    def test_metadata_and_context_limits_are_visible(self):
        for scenario, counter in (("thread_limit", "thread_limit_hits"),
                                  ("name_limit", "name_limit_hits"),
                                  ("context_limit", "context_errors")):
            with self.subTest(scenario=scenario):
                output = self.run_capture(scenario)
                manifest, _ = self.read_capture(output, f"{scenario}.driver1.rank000000")
                self.assertFalse(manifest["complete"])
                self.assertEqual(manifest["statistics"][counter], 1)

    def test_interruption_keeps_unfinished_manifest(self):
        output = self.run_capture("interrupted")
        manifest, records = self.read_capture(output, "interrupted.driver1.rank000000")
        self.assertFalse(manifest["finished"])
        self.assertFalse(manifest["complete"])
        self.assertEqual([record["kind"] for record in records], ["capture_start"])

    def test_output_error_does_not_enable_capture(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "not_a_directory"
            output.write_text("existing data")
            subprocess.run([COLLECTOR, "output_error", str(output)], check=True)
            self.assertEqual(output.read_text(), "existing data")

    def test_failed_initialization_can_retry_without_overwriting(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            (output / "retry.driver1.rank000000.jsonl").write_text("existing shard")
            subprocess.run([COLLECTOR, "retry", str(output)], check=True)
            manifest, records = self.read_capture(output, "retry.driver1.rank000000")
            self.assertTrue(manifest["complete"])
            self.assertEqual(records[-1]["kind"], "capture_end")

    def test_utf8_names_remain_valid_json(self):
        output = self.run_capture("utf8")
        manifest, records = self.read_capture(output, "utf8.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        self.assertIn("caf\u00e9", [record["value"] for record in records if record["kind"] == "name"])

    def test_reinitialization_resets_thread_context(self):
        output = self.run_capture("reinitialize")
        manifest, records = self.read_capture(output, "reinitialized.driver1.rank000000")
        self.assertTrue(manifest["complete"])
        spans = [record for record in records if record["kind"].startswith("span_")]
        self.assertEqual(len(spans), 2)
        self.assertEqual(spans[0]["parent_id"], 0)

    def test_fortran_binding_and_rank_identity(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        subprocess.run([FORTRAN, temporary.name], check=True)
        manifest, records = self.read_capture(Path(temporary.name), "fortran.driver2.rank000003")
        self.assertTrue(manifest["complete"])
        self.assertEqual(manifest["world_rank"], 3)
        self.assertEqual(manifest["driver_rank"], 1)
        self.assertIn("elm region", [record["value"] for record in records if record["kind"] == "name"])
        starts = [record for record in records if record["kind"] == "span_begin"]
        self.assertEqual(len(starts), 3)
        self.assertEqual(starts[1]["parent_id"], starts[0]["span_id"])
        self.assertTrue(starts[1]["flags"] & 128)
        self.assertEqual(starts[2]["parent_id"], starts[0]["span_id"])


if __name__ == "__main__":
    unittest.main()
