"""Deterministic CPU delta, attribution, gap, and precision checks."""

import copy
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from trace_merge import Capture, TraceError
from trace_export import export
from trace_cpu_analysis import write_summary
from test_export import manifest, records, record, step


def cpu_sample(time, scan, user, thread=1, window=3):
    return dict(kind="cpu_sample", sample_thread_id=thread, timestamp_ns=time + 10,
                read_start_ns=time, read_end_ns=time + 10, user_ticks=user, system_ticks=5,
                last_cpu=12, sampling_window=window, scan_id=scan)


class CPUAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)
        self.m = manifest(0)
        self.m["clock"]["driver_size"] = 1
        self.m["configuration"].update(cpu_sample_ms=20, cpu_buffer_bytes=8388608, components="*")
        self.m["statistics"].update(cpu_dropped_records=0, cpu_errors=0, cpu_thread_limit_hits=0, cpu_event_bytes=8388608)
        self.m["backends"]["cpu_sampler"] = "enabled"
        self.m["cpu_sampling"] = dict(tick_hz=100, records=2, scans=2, thread_capacity=4096, stack_bytes=262144)
        self.rows = records(0, 1000000000)
        self.rows[4]["os_start_ticks"] = 1001
        self.rows[5] = step(0, 2)
        self.rows[8] = step(1100000000, 4)
        self.rows[-1]["timestamp_ns"] = 1200000000
        self.rows[-1:-1] = [dict(kind="cpu_thread", sample_thread_id=1, os_thread_id=99, os_start_ticks=1001,
                               host_thread_id=1, sampler=False, not_seen_in_last_scan=False),
                              cpu_sample(200000000, 1, 10), cpu_sample(400000000, 2, 20)]

    def capture(self):
        self.m["statistics"]["records"] = sum(r["kind"] in ("span_begin", "span_end", "step") for r in self.rows)
        self.m["cpu_sampling"]["records"] = sum(r["kind"] == "cpu_sample" for r in self.rows)
        (self.path / self.m["shard"]).write_text("".join(json.dumps(r) + "\n" for r in self.rows))
        (self.path / "cpu.manifest.json").write_text(json.dumps(self.m))
        return Capture(self.path)

    def summary(self):
        with self.capture() as capture:
            output = io.StringIO()
            write_summary(capture, output)
            return json.loads(output.getvalue())

    def test_exact_delta_component_accounting_and_viewer_counter(self):
        summary = self.summary()
        metric = summary["ranks"][0]["component_totals"][0]
        self.assertEqual(metric["component"], "atm")
        self.assertEqual(metric["attribution"], "component")
        self.assertEqual(metric["scheduled_cpu_ticks"], 10)
        self.assertEqual(metric["scheduled_cpu_ns"], 100000000)
        self.assertEqual(metric["scheduled_cpu_seconds"], 0.1)
        self.assertEqual(metric["sampled_elapsed_ns"], 200000000)
        with self.capture() as capture:
            out = io.StringIO()
            export(capture, out)
            events = json.loads(out.getvalue())["traceEvents"]
            counter = next(r for r in events if r["ph"] == "C")
            self.assertEqual(counter["args"]["scheduled_percent"], 50)
            interval = next(r["args"] for r in events if r["name"] == "CPU accounting interval")
            self.assertEqual(interval["quantization_uncertainty_ns"], 20000000)
            self.assertEqual(interval["read_uncertainty_ns"], 20)
            # Origins near INT64_MAX are subtracted before viewer unit conversion.
            self.assertEqual(interval["timestamp_ns"], 200000010)

    def test_mixed_unknown_sampler_and_filtered_contexts(self):
        original = copy.deepcopy(self.rows)
        self.rows[-1:-1] = [dict(kind="name", name_id=4, value="ocn")]
        for kind, time in (("span_begin", 250000000), ("span_end", 350000000)):
            r = record(kind, time, span=2, name=3, parent=1)
            r["component_id"] = 4
            self.rows.insert(-1, r)
        self.assertEqual(self.summary()["ranks"][0]["component_totals"][0]["attribution"], "mixed")
        self.rows = original
        metadata = next(r for r in self.rows if r["kind"] == "cpu_thread")
        metadata["host_thread_id"] = None
        self.assertEqual(self.summary()["ranks"][0]["component_totals"][0]["attribution"], "unknown")
        metadata["sampler"] = True
        summary = self.summary()["ranks"][0]
        self.assertEqual(summary["component_totals"], [])
        self.assertEqual(summary["threads"][0]["metrics"][0]["scheduled_cpu_ns"], 100000000)
        metadata.update(host_thread_id=1, sampler=False)
        self.m["configuration"]["components"] = "atm"
        self.assertEqual(self.summary()["ranks"][0]["component_totals"][0]["attribution"], "unknown")

    def test_gap_boundary_and_loss_handling(self):
        last = next(r for r in self.rows if r["kind"] == "cpu_sample" and r["scan_id"] == 2)
        for patch in (dict(scan_id=3), dict(sampling_window=5)):
            saved = dict(last)
            last.update(patch)
            self.assertEqual(self.summary()["ranks"][0]["component_totals"], [])
            last.clear(); last.update(saved)
        first = next(r for r in self.rows if r["kind"] == "cpu_sample")
        saved = dict(first)
        first.update(timestamp_ns=0, read_start_ns=0, read_end_ns=0)
        self.rows[5] = step(100, 2)
        self.assertEqual(self.summary()["ranks"][0]["component_totals"], [])
        first.clear(); first.update(saved)
        self.rows[5] = step(0, 2)
        self.m["statistics"]["cpu_dropped_records"] = 1
        self.m["complete"] = False
        self.assertEqual(self.summary()["ranks"][0]["component_totals"][0]["attribution"], "unknown")

    def test_invalid_lifetime_and_decreasing_accounting(self):
        metadata = next(r for r in self.rows if r["kind"] == "cpu_thread")
        metadata["os_start_ticks"] = 1002
        with self.assertRaisesRegex(TraceError, "lifetime"):
            self.capture()
        metadata["os_start_ticks"] = 1001
        last = next(r for r in self.rows if r["kind"] == "cpu_sample" and r["scan_id"] == 2)
        last["user_ticks"] = 9
        with self.assertRaisesRegex(TraceError, "decreased"):
            self.summary()

    def test_gpu_loss_does_not_erase_cpu_component_context(self):
        self.m["statistics"]["gpu_errors"] = 1
        self.m["complete"] = False
        metric = self.summary()["ranks"][0]["component_totals"][0]
        self.assertEqual(metric["component"], "atm")
        self.assertEqual(metric["scheduled_cpu_ticks"], 10)

    def test_enclosing_driver_and_nested_coupler_contexts(self):
        for kind, time in (("span_begin", 0), ("span_end", 1100000000)):
            r = record(kind, time, span=2)
            r.update(component_id=0, component_instance=0)
            self.rows.insert(-1, r)
        self.assertEqual(self.summary()["ranks"][0]["component_totals"][0]["component"], "atm")
        for kind, time in (("span_begin", 250000000), ("span_end", 350000000)):
            r = record(kind, time, span=3, parent=1)
            r.update(component_id=0, component_instance=0)
            self.rows.insert(-1, r)
        self.assertEqual(self.summary()["ranks"][0]["component_totals"][0]["attribution"], "mixed")

    def test_unknown_gptl_ancestor_preserves_explicit_component(self):
        for kind, time in (("span_begin", 0), ("span_end", 1100000000)):
            r = record(kind, time, span=2, name=3, flags=24)
            r.update(component_id=0, component_instance=0)
            self.rows.insert(-1, r)
        for r in self.rows:
            if r.get("span_id") == 1:
                r["parent_id"] = 2
        metric = self.summary()["ranks"][0]["component_totals"][0]
        self.assertEqual(metric["component"], "atm")
        self.assertEqual(metric["scheduled_cpu_ticks"], 10)
        with self.capture() as capture:
            output = io.StringIO()
            export(capture, output)
            interval = next(r["args"] for r in json.loads(output.getvalue())["traceEvents"]
                            if r["name"] == "CPU accounting interval")
            self.assertEqual(interval["component"], "atm")

    def test_uncertain_nested_and_overlapping_contexts_remain_unknown(self):
        original = copy.deepcopy(self.rows)
        for flags in (8, 16, 24, 32):
            for start, stop in ((250000000, 350000000), (0, 350000000), (250000000, 1100000000)):
                with self.subTest(flags=flags, start=start, stop=stop):
                    self.rows = copy.deepcopy(original)
                    for kind, time in (("span_begin", start), ("span_end", stop)):
                        r = record(kind, time, span=2, name=3, flags=flags)
                        r.update(component_id=0, component_instance=0)
                        self.rows.insert(-1, r)
                    metric = self.summary()["ranks"][0]["component_totals"][0]
                    self.assertEqual(metric["attribution"], "unknown")
                    self.assertEqual(metric["scheduled_cpu_ticks"], 10)

    def test_unknown_scope_inside_component_cannot_hide_behind_child_timer(self):
        for span, component, flags, start, stop in ((2, 0, 24, 100000000, 500000000),
                                                   (3, 1, 0, 150000000, 450000000)):
            for kind, time in (("span_begin", start), ("span_end", stop)):
                r = record(kind, time, span=span, name=3, flags=flags, parent=span - 1)
                r.update(component_id=component, component_instance=1 if component else 0)
                self.rows.insert(-1, r)
        self.assertEqual(self.summary()["ranks"][0]["component_totals"][0]["attribution"], "unknown")


if __name__ == "__main__":
    unittest.main()
