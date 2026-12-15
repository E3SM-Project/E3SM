"""Exercise portable merge/export on controlled calibrated captures."""

import copy
from decimal import Decimal
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import tracemalloc
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from trace_merge import Capture, TraceError, output_file
from trace_export import export, microseconds, main as export_main
from trace_progress import Progress


class Terminal(io.StringIO):
    def isatty(self):
        return True


ORIGIN = 2**63 - 100000
REGION = 'ATM.run."quoted"\\timer\nwith tab\t'


def calibration(local, offset, uncertainty=0):
    return dict(status="ok", local_ns=local, reference_ns=local + offset,
                offset_ns=offset, uncertainty_ns=uncertainty, roundtrip_ns=0, samples=1)


def manifest(rank, origin=ORIGIN, offset=0, selected=True, run="test", instance=1):
    return dict(schema="e3sm-resource-trace", version=1, run_id=run, world_rank=rank,
                driver_rank=rank, driver_instance=instance, hostname="node", selected=selected,
                finished=True, complete=True, shard=f"{run}.driver{instance}.rank{rank:06d}.jsonl" if selected else None,
                clock=dict(domain="host-monotonic", units="ns", origin_ns=origin, resolution_ns=1,
                           cross_rank_calibrated=True, method="identity" if rank == 0 else "root-roundtrip-midpoint",
                           reference_world_rank=0, driver_size=2, exchanges_per_peer=5,
                           final_check_requested=False, drift_checked=False,
                           startup=calibration(origin, offset, 0 if rank == 0 else 10), final=None),
                configuration=dict(step_start=2, step_count=2, max_threads=2, capture_init=False,
                                   capture_final=False, clock_check_final=False),
                statistics=dict(records=0, dropped_records=0, context_errors=0, incomplete_spans=0,
                                thread_limit_hits=0, name_limit_hits=0, metadata_limit_hits=0, clock_errors=0),
                components=[], communicators=[], backends=dict(cpu_sampler="unavailable", cupti="unavailable",
                                                               rocprofiler="unavailable", gptl_observer="enabled"))


def record(kind, timestamp, span=1, name=2, parent=0, thread=1, flags=0, step=2):
    return dict(kind=kind, timestamp_ns=timestamp, span_id=span, parent_id=parent, thread_id=thread,
                name_id=name, component_id=1, component_instance=1, communicator_id=1, phase=2,
                invocation=1, region_kind="driver" if name == 2 else "gptl", gptl_thread_id=-1,
                step=step, model_date=20000101, model_seconds=0, flags=flags)


def step(timestamp, number):
    r = record("step", timestamp, span=0, name=0, step=number)
    r.update(parent_id=0, component_id=0, component_instance=0, communicator_id=0,
             phase=0, invocation=0)
    return r


def records(start=100, stop=300):
    return [dict(kind="capture_start", version=1, timestamp_ns=0),
            dict(kind="name", name_id=1, value="atm"),
            dict(kind="name", name_id=2, value=REGION),
            dict(kind="name", name_id=3, value="nested"),
            dict(kind="thread", thread_id=1, os_thread_id=99),
            step(100, 2), record("span_begin", start), record("span_end", stop), step(400, 4),
            dict(kind="capture_end", timestamp_ns=1000, dropped_records=0, incomplete_spans=0, context_errors=0)]


class ExportTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)

    def write(self, m, rows=None):
        if rows is not None:
            m["statistics"]["records"] = sum(r["kind"] in ("step", "span_begin", "span_end") for r in rows)
            (self.path / m["shard"]).write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")
        path = self.path / f"{m['run_id']}.driver{m['driver_instance']}.rank{m['world_rank']:06d}.manifest.json"
        path.write_text(json.dumps(m), encoding="utf-8")
        return path

    def pair(self):
        self.write(manifest(0), records())
        self.write(manifest(1, origin=ORIGIN-5000, offset=5000), records(200, 350))

    def test_placement_metadata_clock_mapping_and_capabilities(self):
        p = dict(observation_start_ns=10, observation_end_ns=20, logical_cpu=1025,
                 core_id=3, socket_id=2, numa_node=None, affinity_status="truncated",
                 affinity_cpus=list(range(1024)), affinity_total_cpus=1025)
        self.write(manifest(0), records())
        rows = records()
        rows[4].update(placement=p, openmp=dict(thread_id=1, team_size=2, level=1))
        # Rank 1 maps to a nonzero origin shift even after clock calibration.
        self.write(manifest(1, origin=ORIGIN-5000, offset=5100), rows)
        with Capture(self.path) as capture:
            output = io.StringIO()
            capture.merge(output)
            merged = [json.loads(line) for line in output.getvalue().splitlines()]
            metadata = [r for r in merged if r["kind"] == "thread_metadata"]
            mapped = metadata[1]["placement"]
            self.assertEqual(mapped["observation_start_ns"], 110)
            self.assertEqual(mapped["observation_end_ns"], 120)
            self.assertEqual(mapped["affinity_status"], "truncated")
            self.assertIsNone(mapped["numa_node"])
            self.assertEqual(mapped["affinity_cpus"], p["affinity_cpus"])
            viewer = io.StringIO()
            export(capture, viewer)
            actual = [e["args"] for e in json.loads(viewer.getvalue())["traceEvents"]
                      if e["name"] == "e3sm_thread_metadata"]
            self.assertEqual(actual, metadata)

    def test_unavailable_placement_and_rejection_of_invalid_metadata(self):
        p = dict(observation_start_ns=None, observation_end_ns=None, logical_cpu=None,
                 core_id=None, socket_id=None, numa_node=None, affinity_status="unavailable",
                 affinity_cpus=None, affinity_total_cpus=None)
        omp = dict(thread_id=None, team_size=None, level=None)
        self.write(manifest(1, selected=False))
        rows = records()
        rows[4].update(placement=p, openmp=omp)
        self.write(manifest(0), rows)
        with Capture(self.path) as capture:
            self.assertEqual(capture.report(io.StringIO()), 0)
        for patch in (dict(logical_cpu=True), dict(affinity_cpus=[]),
                      dict(observation_start_ns=20, observation_end_ns=10),
                      dict(affinity_status="available", affinity_cpus=[2, 1], affinity_total_cpus=2),
                      dict(affinity_status="truncated", affinity_cpus=[1], affinity_total_cpus=1)):
            with self.subTest(patch=patch):
                rows[4]["placement"] = dict(p, **patch)
                self.write(manifest(0), rows)
                with self.assertRaises(TraceError):
                    Capture(self.path)
        rows[4]["placement"] = p
        rows[4]["openmp"] = dict(thread_id=2, team_size=2, level=1)
        self.write(manifest(0), rows)
        with self.assertRaisesRegex(TraceError, "outside team"):
            Capture(self.path)

    def test_aligned_overlap_sorted_merge_and_exact_viewer_numbers(self):
        self.pair()
        with Capture(self.path) as capture:
            events = list(capture.events())
            spans = [r for r in events if r["kind"] == "span"]
            self.assertEqual([(r["timestamp_ns"], r["duration_ns"]) for r in spans], [(100, 200), (200, 150)])
            overlap = min(r["timestamp_ns"]+r["duration_ns"] for r in spans) - max(r["timestamp_ns"] for r in spans)
            self.assertEqual(overlap, 100)
            self.assertEqual(capture.report(io.StringIO()), 0)
            merged = io.StringIO()
            capture.merge(merged)
            rows = [json.loads(line) for line in merged.getvalue().splitlines()]
            times = [r["timestamp_ns"] for r in rows if "timestamp_ns" in r]
            self.assertEqual(times, sorted(times))
            self.assertEqual(rows[0]["reference_origin_ns"], ORIGIN)
            self.assertEqual(rows[-1]["quality_issues"], 0)
            output = io.StringIO()
            export(capture, output)
            viewer = json.loads(output.getvalue(), parse_float=Decimal)
            x = [r for r in viewer["traceEvents"] if r["ph"] == "X"]
            self.assertEqual(x[0]["ts"], Decimal("0.100"))
            self.assertEqual(x[0]["dur"], Decimal("0.200"))
            self.assertEqual(x[0]["name"], REGION)
            self.assertEqual({r["pid"] for r in x}, {1, 2})
            self.assertFalse(viewer["metadata"]["drift_interpolated"])

    def test_cross_window_clipping_nested_and_thread_identity(self):
        rows = records(20, 700)
        rows[6]["flags"] = 1
        rows[7]["flags"] = 2
        rows[6]["step"] = rows[7]["step"] = 1
        rows[-1:-1] = [dict(kind="thread", thread_id=2, os_thread_id=99),
                        record("span_begin", 250, span=2, parent=1, name=3, thread=2),
                        record("span_end", 275, span=2, parent=1, name=3, thread=2)]
        self.write(manifest(0), rows)
        self.write(manifest(1, selected=False))
        with Capture(self.path) as capture:
            spans = [r for r in capture.events() if r["kind"] == "span"]
            self.assertEqual(spans[0]["duration_ns"], 300)
            self.assertEqual(spans[0]["timestamp_ns"], 100)
            self.assertEqual(spans[0]["observed_begin_ns"], 20)
            self.assertEqual(spans[0]["observed_end_ns"], 700)
            self.assertEqual(spans[1]["parent_id"], 1)
            output = io.StringIO()
            export(capture, output)
            x = [r for r in json.loads(output.getvalue())["traceEvents"] if r["ph"] == "X"]
            self.assertEqual({r["tid"] for r in x}, {1, 2})
            table = io.StringIO()
            capture.summary(table)
            self.assertIn("\t300\n", table.getvalue())
            self.assertIn("\t25\n", table.getvalue())
            self.assertEqual(len(table.getvalue().splitlines()), 3)

    def test_crossing_timer_tracks_keep_normal_layout_and_exact_intervals(self):
        rows = records()[:6]
        rows += [dict(kind="name", name_id=4, value="leaf"),
                 dict(kind="name", name_id=5, value="ordinary")]
        outer = [record("span_begin", 100), record("span_end", 300)]
        for r in outer:
            r["region_kind"] = "gptl"
        rows += outer + [record("span_begin", 200, span=2, name=3, parent=1),
                         record("span_end", 350, span=2, name=3, parent=1),
                         record("span_begin", 220, span=3, name=4, parent=2),
                         record("span_end", 250, span=3, name=4, parent=2),
                         record("span_begin", 110, span=4, name=5, parent=1),
                         record("span_end", 120, span=4, name=5, parent=1)]
        # Another invocation of an affected timer keeps the same viewer track.
        second = [record("span_begin", 350, span=5), record("span_end", 370, span=5)]
        for r in second:
            r["region_kind"] = "gptl"
        rows += second + records()[8:]
        self.write(manifest(0), rows)
        self.write(manifest(1), rows)
        with Capture(self.path) as capture:
            before = list(capture.events())
            output = io.StringIO()
            export(capture, output)
            viewer = json.loads(output.getvalue(), parse_float=Decimal)
            spans = [r for r in viewer["traceEvents"] if r["ph"] == "X"]
            for rank in (0, 1):
                current = {r["args"]["span_id"]: r for r in spans if r["pid"] == rank + 1}
                self.assertNotEqual(current[1]["tid"], current[2]["tid"])
                self.assertGreater(current[1]["tid"], 1)
                self.assertEqual(current[1]["tid"], current[5]["tid"])
                self.assertEqual(current[3]["tid"], 1)
                self.assertEqual(current[4]["tid"], 1)
                for r in current.values():
                    self.assertEqual(r["args"]["thread_id"], 1)
                    self.assertEqual(r["ts"], Decimal(r["args"]["timestamp_ns"]) / 1000)
                    self.assertEqual(r["dur"], Decimal(r["args"]["duration_ns"]) / 1000)
                self.assertEqual(current[2]["args"]["parent_id"], 1)
                tracks = [r for r in viewer["traceEvents"] if r["name"] == "e3sm_gptl_track" and r["pid"] == rank + 1]
                self.assertEqual(len(tracks), 2)
                self.assertTrue(all(r["args"]["host_thread_id"] == 1 and r["args"]["os_thread_id"] == 99 for r in tracks))
            self.assertEqual(before, list(capture.events()))
            repeated = io.StringIO()
            export(capture, repeated)
            self.assertEqual(output.getvalue(), repeated.getvalue())

    def test_same_name_crossings_use_distinct_lanes_and_touching_spans_stay_on_host(self):
        rows = records()
        rows[6]["region_kind"] = rows[7]["region_kind"] = "gptl"
        extra = [record("span_begin", 200, span=2), record("span_end", 350, span=2)]
        for r in extra:
            r["region_kind"] = "gptl"
        rows[-1:-1] = extra
        self.write(manifest(0), rows)
        self.write(manifest(1, selected=False))
        with Capture(self.path) as capture:
            output = io.StringIO()
            export(capture, output)
            events = json.loads(output.getvalue())["traceEvents"]
            spans = [r for r in events if r["ph"] == "X"]
            self.assertEqual(len({r["tid"] for r in spans}), 2)
            self.assertEqual({r["args"]["lane"] for r in events if r["name"] == "e3sm_gptl_track"}, {1, 2})
        rows = records(100, 200)
        rows[6]["region_kind"] = rows[7]["region_kind"] = "gptl"
        rows[-1:-1] = [record("span_begin", 200, span=2, name=3), record("span_end", 300, span=2, name=3)]
        self.write(manifest(0), rows)
        with Capture(self.path) as capture:
            output = io.StringIO()
            export(capture, output)
            events = json.loads(output.getvalue())["traceEvents"]
            self.assertEqual({r["tid"] for r in events if r["ph"] == "X"}, {1})
            self.assertFalse(any(r["name"] == "e3sm_gptl_track" for r in events))

    def test_equal_start_nested_timers_keep_host_track_and_longer_interval_first(self):
        rows = records(100, 300)
        rows[6]["region_kind"] = rows[7]["region_kind"] = "gptl"
        rows[-1:-1] = [record("span_begin", 100, span=2, name=3, parent=1),
                       record("span_end", 200, span=2, name=3, parent=1)]
        self.write(manifest(0), rows)
        self.write(manifest(1, selected=False))
        with Capture(self.path) as capture:
            output = io.StringIO()
            export(capture, output)
            spans = [r for r in json.loads(output.getvalue())["traceEvents"] if r["ph"] == "X"]
            self.assertEqual([r["args"]["span_id"] for r in spans], [1, 2])
            self.assertEqual({r["tid"] for r in spans}, {1})

    def test_crossing_driver_and_timer_preserves_driver_track(self):
        rows = records()
        rows[-1:-1] = [record("span_begin", 200, span=2, name=3, parent=1),
                       record("span_end", 350, span=2, name=3, parent=1)]
        self.write(manifest(0), rows)
        self.write(manifest(1, selected=False))
        with Capture(self.path) as capture:
            output = io.StringIO()
            export(capture, output)
            spans = {r["args"]["span_id"]: r for r in json.loads(output.getvalue())["traceEvents"] if r["ph"] == "X"}
            self.assertEqual(spans[1]["tid"], 1)
            self.assertGreater(spans[2]["tid"], 1)

    def test_preserved_context_span_after_window_has_empty_intersection(self):
        rows = records(700, 800)
        rows[7]["flags"] = 2
        self.write(manifest(0), rows)
        self.write(manifest(1, selected=False))
        with Capture(self.path) as capture:
            r = next(r for r in capture.events() if r["kind"] == "span")
            self.assertEqual(r["duration_ns"], 0)
            self.assertEqual(r["timestamp_ns"], 400)
            self.assertEqual(r["observed_begin_ns"], 700)
            self.assertTrue(r["outside_window"])
            self.assertFalse(r["incomplete"])

    def test_loss_missing_endpoint_boundary_and_shard(self):
        for mode in ("end", "boundary", "shard", "manifest", "unfinished", "finish_clock"):
            with self.subTest(mode=mode):
                rows = records()
                m = manifest(0)
                if mode == "end":
                    del rows[7]
                    m["complete"] = False
                    m["statistics"]["incomplete_spans"] = rows[-1]["incomplete_spans"] = 1
                if mode == "boundary":
                    rows[6]["flags"] = 1
                    del rows[5]
                if mode == "unfinished":
                    m["finished"] = m["complete"] = False
                    rows.pop()
                if mode == "finish_clock":
                    m["complete"] = False
                    m["statistics"]["clock_errors"] = 1
                    rows[-1]["timestamp_ns"] = 0
                self.write(m, None if mode == "shard" else rows)
                other = self.write(manifest(1, selected=False))
                if mode == "manifest":
                    other.unlink()
                with Capture(self.path) as capture:
                    output = io.StringIO()
                    export(capture, output)
                    events = json.loads(output.getvalue())["traceEvents"]
                    self.assertTrue(any(r.get("cat") == "e3sm-quality" and r["name"] != "Clock calibration" for r in events))
                    self.assertGreater(capture.report(io.StringIO()), 0)
                    if mode in ("end", "boundary"):
                        self.assertFalse(any(r["ph"] == "X" for r in events))

    def test_excluded_reference_and_final_drift(self):
        self.write(manifest(0, selected=False))
        m = manifest(1, origin=ORIGIN-5000, offset=5000)
        m["configuration"]["clock_check_final"] = True
        m["clock"].update(final_check_requested=True, drift_checked=True,
                           final=calibration(ORIGIN-4000, 5007, 12))
        self.write(m, records())
        with Capture(self.path) as capture:
            clock = [r for r in capture.events() if r["kind"] == "clock" and r["world_rank"] == 1][0]
            self.assertEqual(clock["endpoint_drift_ns"], 7)
            self.assertEqual(clock["startup_uncertainty_ns"], 10)
            self.assertEqual([r for r in capture.events() if r["kind"] == "span"][0]["timestamp_ns"], 100)

    def test_reordered_reference_rank_and_failed_final_check(self):
        root = manifest(0, selected=False)
        root.update(world_rank=7)
        root["clock"]["reference_world_rank"] = 7
        peer = manifest(1)
        peer.update(world_rank=3, shard="peer.jsonl")
        peer["clock"].update(reference_world_rank=7, final_check_requested=True,
                             final=dict(status="failed", local_ns=0, reference_ns=0, offset_ns=0,
                                        uncertainty_ns=0, roundtrip_ns=0, samples=0))
        peer["configuration"]["clock_check_final"] = True
        peer["complete"] = False
        peer["statistics"]["clock_errors"] = 1
        self.write(root)
        self.write(peer, records())
        with Capture(self.path) as capture:
            self.assertEqual(capture.reference_rank, 7)
            self.assertGreater(capture.report(io.StringIO()), 0)
            self.assertEqual([r for r in capture.events() if r["kind"] == "span"][0]["world_rank"], 3)

    def test_invalid_manifests_and_records(self):
        mutations = [lambda m, r: m.update(version=2),
                     lambda m, r: m["clock"].update(units="us"),
                     lambda m, r: m["clock"].update(cross_rank_calibrated=False),
                     lambda m, r: m["clock"]["startup"].update(offset_ns=1),
                     lambda m, r: m.update(world_rank=True),
                     lambda m, r: r[6].update(timestamp_ns=1.5),
                     lambda m, r: r[6].update(kind="future_gpu_record"),
                     lambda m, r: r[7].update(thread_id=2),
                     lambda m, r: r[7].update(timestamp_ns=50),
                     lambda m, r: r[6].update(name_id=99),
                     lambda m, r: r.append(copy.deepcopy(r[6])),
                     lambda m, r: r.insert(7, copy.deepcopy(r[6]))]
        for mutation in mutations:
            m, rows = manifest(0), records()
            mutation(m, rows)
            self.write(m, rows)
            self.write(manifest(1, selected=False))
            with self.subTest(mutation=mutation), self.assertRaises((TraceError, ValueError)):
                with Capture(self.path):
                    pass

    def test_truncated_json_and_duplicate_keys(self):
        self.pair()
        shard = self.path / manifest(0)["shard"]
        original = shard.read_text()
        for text in (original.rstrip("\n"), original + '{"kind":',
                     original.replace('"timestamp_ns": 0', '"timestamp_ns": 0, "timestamp_ns": 0', 1)):
            shard.write_text(text)
            with self.assertRaises(TraceError):
                Capture(self.path)

    def test_multiple_captures_selection_and_atomic_output(self):
        self.pair()
        self.write(manifest(0, run="other", instance=2), records())
        with self.assertRaisesRegex(TraceError, "select one capture"):
            Capture(self.path)
        with Capture(self.path, "test", 1) as capture:
            destination = self.path / "output.jsonl"
            with output_file(destination) as stream:
                capture.merge(stream)
            before = destination.read_bytes()
            with self.assertRaises(TraceError):
                with output_file(destination):
                    pass
            self.assertEqual(destination.read_bytes(), before)
            failed = self.path / "failed.json"
            with self.assertRaises(RuntimeError):
                with output_file(failed) as stream:
                    stream.write("partial")
                    raise RuntimeError("serialization failed")
            self.assertFalse(failed.exists())

    def test_integer_conversion_and_summary_overflow(self):
        self.assertEqual(microseconds(2**63-1), "9223372036854775.807")
        self.assertEqual(microseconds(-1), "-0.001")
        self.write(manifest(0), records())
        self.write(manifest(1, selected=False))
        with Capture(self.path) as capture:
            capture.db.execute("DELETE FROM summary")
            for _ in range(2):
                capture.db.execute("INSERT INTO summary VALUES (0,'atm',1,'huge','driver',2,0,?)", (str(2**63-1),))
            table = io.StringIO()
            capture.summary(table)
            self.assertIn(str(2 * (2**63-1)), table.getvalue())

    def test_cli_commands(self):
        self.pair()
        root = Path(__file__).resolve().parents[1]
        commands = [("trace_merge.py", "merge"), ("trace_merge.py", "summary"), ("trace_export.py",)]
        for index, command in enumerate(commands):
            destination = self.path / f"cli{index}.json"
            args = [sys.executable, str(root / command[0]), *command[1:], str(self.path), "-o", str(destination)]
            result = subprocess.run(args, capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(destination.is_file())
            result = subprocess.run(args, capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 2)

    def test_progress_preserves_output_and_automatic_terminal_default(self):
        self.pair()
        root = Path(__file__).resolve().parents[1]
        outputs = []
        for index, flags in enumerate(([], ["--progress"], ["--no-progress"])):
            destination = self.path / f"progress{index}.json"
            result = subprocess.run([sys.executable, str(root / "trace_export.py"),
                                     str(self.path), "-o", str(destination), *flags],
                                    capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, "")
            outputs.append(destination.read_bytes())
            if flags == ["--progress"]:
                self.assertIn("Reading and normalizing rank shards", result.stderr)
                self.assertIn("2 manifests", result.stderr)
                self.assertIn("Writing timeline records", result.stderr)
                self.assertIn("100%", result.stderr)
                self.assertIn("Export complete", result.stderr)
            else:
                self.assertEqual(result.stderr, "")
        self.assertEqual(outputs[0], outputs[1])
        self.assertEqual(outputs[0], outputs[2])
        for index, flags in enumerate(([], ["--no-progress"])):
            terminal = Terminal()
            destination = self.path / f"terminal{index}.json"
            with mock.patch.object(sys, "stderr", terminal), mock.patch.object(
                    sys, "argv", ["trace_export.py", str(self.path), "-o", str(destination), *flags]):
                export_main()
            self.assertEqual(destination.read_bytes(), outputs[0])
            if flags:
                self.assertEqual(terminal.getvalue(), "")
            else:
                self.assertIn("\r", terminal.getvalue())
                self.assertIn("Export complete", terminal.getvalue())
                self.assertTrue(terminal.getvalue().endswith("\n"))

    def test_failed_export_does_not_report_success(self):
        self.pair()
        destination = self.path / "existing.json"
        destination.write_text("preserve this output")
        root = Path(__file__).resolve().parents[1]
        result = subprocess.run([sys.executable, str(root / "trace_export.py"),
                                 str(self.path), "-o", str(destination), "--progress"],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 2)
        self.assertIn("output already exists", result.stderr)
        self.assertNotIn("Export complete", result.stderr)
        self.assertEqual(destination.read_text(), "preserve this output")
        (self.path / manifest(0)["shard"]).write_text("invalid JSON\n")
        destination = self.path / "failed.json"
        result = subprocess.run([sys.executable, str(root / "trace_export.py"),
                                 str(self.path), "-o", str(destination), "--progress"],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Export complete", result.stderr)
        self.assertFalse(destination.exists())

    def test_no_progress_preserves_capture_warnings(self):
        m = manifest(0)
        m["complete"] = False
        m["statistics"]["dropped_records"] = 1
        rows = records()
        rows[-1]["dropped_records"] = 1
        self.write(m, rows)
        self.write(manifest(1, selected=False))
        root = Path(__file__).resolve().parents[1]
        destination = self.path / "warning.json"
        result = subprocess.run([sys.executable, str(root / "trace_export.py"),
                                 str(self.path), "-o", str(destination), "--no-progress"],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("WARNING rank 0: complete=false", result.stderr)
        self.assertIn("WARNING rank 0: dropped_records=1", result.stderr)
        self.assertNotIn("Export complete", result.stderr)
        self.assertNotIn("Reading manifests", result.stderr)

    def test_progress_throttles_updates_and_sqlite_heartbeat(self):
        stream = Terminal()
        with mock.patch("trace_progress.time.monotonic", return_value=10) as clock:
            progress = Progress(stream=stream)
            progress.start("Test records", total=10)
            initial = stream.getvalue()
            progress.advance(1)
            self.assertEqual(stream.getvalue(), initial)
            clock.return_value = 11
            self.assertEqual(progress.pulse(), 0)
            self.assertIn("1/10", stream.getvalue())
            progress.advance(10)
            progress.finish()
            self.assertIn("100%", stream.getvalue())
            self.assertTrue(stream.getvalue().endswith("\n"))
            clock.return_value = 20
            progress.start("Discovering capture", unit="manifests")
            clock.return_value = 30
            progress.advance(100)
            self.assertIn("100 manifests, 10.0/s", stream.getvalue())
            progress.finish("Export complete")
            final_line = stream.getvalue().split("\r")[-1]
            self.assertNotIn("manifests", final_line)

    def test_streaming_large_shard_uses_bounded_python_memory(self):
        m = manifest(0)
        m["statistics"]["records"] = 6002
        self.write(m)
        self.write(manifest(1, selected=False))
        shard = self.path / m["shard"]
        with shard.open("w") as stream:
            for r in records()[:6]:
                stream.write(json.dumps(r) + "\n")
            for identifier in range(1, 3001):
                for kind, timestamp in (("span_begin", 200), ("span_end", 300)):
                    stream.write(json.dumps(record(kind, timestamp, span=identifier)) + "\n")
            for r in records()[8:]:
                stream.write(json.dumps(r) + "\n")
        tracemalloc.start()
        try:
            with Capture(self.path) as capture:
                self.assertEqual(capture.db.execute("SELECT count(*) FROM summary").fetchone()[0], 3000)
                with (self.path / "large.json").open("w") as stream:
                    export(capture, stream)
                peak = tracemalloc.get_traced_memory()[1]
                self.assertLess(peak, 4 * 1024 * 1024)
        finally:
            tracemalloc.stop()


if __name__ == "__main__":
    unittest.main()
