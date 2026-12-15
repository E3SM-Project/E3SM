"""Exercise rank reduction of existing viewer exports without raw shards."""

import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import tracemalloc
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from trace_export import export
from trace_reduce import reduce_timeline, timeline_items
from test_export import manifest
import test_gpu_export


class ReduceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)
        self.source = self.path / "timeline.json"

    def write(self, events):
        self.source.write_text(json.dumps(dict(displayTimeUnit="ms", metadata=dict(
            schema="e3sm-resource-trace-merged", reference_world_rank=0), traceEvents=events)))

    def reduce(self, stride):
        output = io.StringIO()
        reduce_timeline(self.source, output, stride)
        return json.loads(output.getvalue())

    def test_hundred_ranks_and_rank_zero(self):
        events = []
        for rank in range(100):
            events.extend([
                dict(ph="M", name="e3sm_rank_metadata", pid=rank+1, args=dict(world_rank=rank)),
                dict(ph="M", name="thread_name", pid=rank+1, tid=1, args=dict(name="Host")),
                dict(ph="X", name="work", pid=rank+1, tid=1, ts=0.1, dur=0.2,
                     args=dict(world_rank=rank)),
            ])
        self.write(events)
        result = self.reduce(10)
        self.assertEqual(result["traceEvents"], [e for e in events if (e["pid"]-1) % 10 == 0])
        self.assertEqual(result["metadata"]["rank_reduction"]["retained_world_ranks"], list(range(0, 100, 10)))
        self.assertEqual(len(self.reduce(1000)["traceEvents"]), 3)
        self.assertEqual(self.reduce(1)["traceEvents"], events)

    def test_real_export_shared_gpu_tracks(self):
        fixture = test_gpu_export.GPUExportTests()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        fixture.m["clock"]["driver_size"] = 2
        other = json.loads(json.dumps(fixture.m))
        other.update(world_rank=1, driver_rank=1, shard="other.jsonl")
        other["clock"] = manifest(1)["clock"]
        fixture.write(other, fixture.rows)
        with fixture.capture() as capture, self.source.open("w") as stream:
            export(capture, stream)
        original = json.loads(self.source.read_text())
        result = self.reduce(2)
        actual = result["traceEvents"]
        self.assertFalse(any(e.get("args", {}).get("world_rank") == 1 for e in actual))
        self.assertFalse(any(e["pid"] == 2 for e in actual))
        tracks = [e for e in actual if e["name"] == "e3sm_gpu_track"]
        self.assertEqual(len(tracks), 1)
        self.assertEqual(tracks[0]["args"]["world_rank"], 0)
        gpu_pid = tracks[0]["pid"]
        gpu_tid = tracks[0]["tid"]
        self.assertTrue(any(e["name"] == "e3sm_gpu_device" for e in actual))
        self.assertTrue(all(e.get("tid", gpu_tid) == gpu_tid for e in actual if e["pid"] == gpu_pid))
        self.assertEqual(result["metadata"]["reference_origin_ns"], original["metadata"]["reference_origin_ns"])
        self.assertEqual([e for e in actual if e["ph"] == "X"],
                         [e for e in original["traceEvents"] if e["ph"] == "X" and e["args"]["world_rank"] == 0])

    def test_removed_gpu_device_and_metadata_after_events(self):
        self.write([
            dict(ph="M", name="e3sm_rank_metadata", pid=1, args=dict(world_rank=0)),
            dict(ph="M", name="e3sm_rank_metadata", pid=2, args=dict(world_rank=1)),
            dict(ph="M", name="e3sm_gpu_device", pid=3, args={}),
            dict(ph="M", name="process_name", pid=3, args=dict(name="GPU")),
            dict(ph="M", name="thread_name", pid=3, tid=1, args=dict(name="GPU queue")),
            dict(ph="M", name="e3sm_gpu_track", pid=3, tid=1, args=dict(world_rank=1)),
        ])
        document = json.loads(self.source.read_text())
        self.source.write_text(json.dumps(dict(traceEvents=document["traceEvents"], metadata=document["metadata"])))
        self.assertEqual(len(self.reduce(2)["traceEvents"]), 1)

    def test_exact_numbers_and_bounded_event_memory(self):
        prefix = '{"metadata":{"schema":"e3sm-resource-trace-merged"},"traceEvents":['
        event = '{"ph":"X","pid":1,"args":{"world_rank":0},"ts":9223372036854775.807,"dur":0.001}'
        with self.source.open("w") as stream:
            stream.write(prefix + '{"ph":"M","name":"e3sm_rank_metadata","pid":1,"args":{"world_rank":0}}')
            for _ in range(30000):
                stream.write("," + event)
            stream.write("]}")
        tracemalloc.start()
        try:
            with (self.path / "reduced.json").open("w") as stream:
                reduce_timeline(self.source, stream, 10)
            self.assertLess(tracemalloc.get_traced_memory()[1], 2 * 1024 * 1024)
        finally:
            tracemalloc.stop()
        self.assertIn(event, (self.path / "reduced.json").read_text())

    def test_cli_validation_and_no_overwrite(self):
        self.write([dict(ph="M", name="e3sm_rank_metadata", pid=1, args=dict(world_rank=0))])
        destination = self.path / "reduced.json"
        command = [sys.executable, str(Path(__file__).resolve().parents[1] / "trace_reduce.py"),
                   str(self.source), "-o", str(destination), "--rank-stride"]
        for stride in ("0", "-1", "abc"):
            result = subprocess.run([*command, stride], capture_output=True, text=True)
            self.assertEqual(result.returncode, 2)
            self.assertFalse(destination.exists())
        result = subprocess.run([*command, "10"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        before = destination.read_bytes()
        result = subprocess.run([*command, "10"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertEqual(destination.read_bytes(), before)
        destination.unlink()
        self.source.write_text(self.source.read_text()[:-3])
        result = subprocess.run([*command, "10"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertFalse(destination.exists())

    def test_reader_chunk_boundaries_and_invalid_json(self):
        text = json.dumps(dict(traceEvents=[dict(name="x" * 140000, ts=1)], metadata={}))
        items = list(timeline_items(io.StringIO(text)))
        self.assertEqual(next(v for k, v, _ in items if k == "event")["name"], "x" * 140000)
        for text in ('{"traceEvents":[{},]}', '{"traceEvents":[]}extra', '{"traceEvents":[],"traceEvents":[]}'):
            with self.subTest(text=text), self.assertRaises(ValueError):
                list(timeline_items(io.StringIO(text)))


if __name__ == "__main__":
    unittest.main()
