"""Validate asynchronous GPU spans, device sharing, queue lanes, and clock mapping."""

import copy
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from trace_merge import Capture, GPU_LOSS, TraceError
from trace_export import export
from test_export import manifest, records, ORIGIN


def gpu(timestamp=350, end=800, operation=2**64-1, queue=2**64-1, uuid="01"*16):
    return dict(kind="gpu_activity", backend="pti", activity="kernel", name='kernel "quoted"\n',
                operation_id=str(operation), correlation_id="5", queue_id=str(queue), os_thread_id=99,
                bytes="0", memory_type=0, timestamp_ns=timestamp, end_ns=end, append_ns=200,
                device_uuid=uuid, pci_address="0000:01:00.0", peer_uuid="", peer_pci_address="",
                correlated=True, parent_id=1, component_id=1, component_instance=1,
                communicator_id=1, phase=2, invocation=1, step=2, model_date=20000101,
                model_seconds=0, flags=0)


class GPUExportTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)
        self.m = manifest(0)
        self.m["clock"]["driver_size"] = 1
        self.m["configuration"].update(gpu_backend="pti", gpu_buffer_bytes=67108864)
        self.m["statistics"].update({key: 0 for key in GPU_LOSS})
        self.m["statistics"].update(gpu_records=1, gpu_event_bytes=67108864, gpu_metadata_bytes=0)
        self.m["gpu_collection"] = dict(clock_mapping="pti-host-timestamp-callback", device_clock_uncertainty_ns=None)
        self.m["backends"]["pti"] = "enabled"
        self.rows = records()
        self.rows.insert(-1, gpu())

    def write(self, m, rows):
        m["statistics"]["records"] = sum(r["kind"] in ("span_begin", "span_end", "step") for r in rows)
        (self.path / m["shard"]).write_text("".join(json.dumps(r) + "\n" for r in rows))
        (self.path / f"{m['world_rank']}.manifest.json").write_text(json.dumps(m))

    def capture(self):
        self.write(self.m, self.rows)
        return Capture(self.path)

    def test_gpu_outlives_host_callback_and_capture_window(self):
        with self.capture() as capture:
            r = next(r for r in capture.events() if r["kind"] == "gpu_activity")
            self.assertEqual((r["timestamp_ns"], r["duration_ns"]), (350, 450))
            self.assertEqual(r["component"], "atm")
            self.assertEqual(r["host_thread_id"], 1)
            self.assertIsNone(r["device_clock_uncertainty_ns"])
            output = io.StringIO()
            export(capture, output)
            events = json.loads(output.getvalue())["traceEvents"]
            interval = next(e for e in events if e.get("cat", "").startswith("e3sm-gpu"))
            self.assertEqual(interval["dur"], 0.45)
            self.assertEqual(interval["args"]["operation_id"], str(2**64-1))
            self.assertNotEqual(interval["pid"], 1)
            self.assertEqual(capture.report(io.StringIO()), 0)

    def test_shared_device_separate_rank_queues_and_overlapping_lanes(self):
        self.m["clock"]["driver_size"] = 2
        other = copy.deepcopy(self.m)
        other.update(world_rank=1, driver_rank=1, shard="test.driver1.rank000001.jsonl")
        other["clock"] = manifest(1, origin=ORIGIN-50, offset=50)["clock"]
        rows = copy.deepcopy(self.rows)
        next(r for r in rows if r["kind"] == "gpu_activity")["device_uuid"] = "02"*16
        self.write(other, rows)
        self.rows.insert(-1, gpu(400, 900, operation=3))
        self.m["statistics"]["gpu_records"] = 2
        with self.capture() as capture:
            output = io.StringIO()
            export(capture, output)
            events = json.loads(output.getvalue())["traceEvents"]
            devices = [e for e in events if e["name"] == "e3sm_gpu_device"]
            self.assertEqual(len(devices), 1)
            intervals = [e for e in events if e.get("cat", "").startswith("e3sm-gpu")]
            self.assertEqual(len({e["pid"] for e in intervals}), 1)
            self.assertEqual(len({e["tid"] for e in intervals}), 3)
            self.assertEqual(sorted(e["args"]["timestamp_ns"] for e in intervals), [350, 350, 400])

    def test_unknown_context_stays_unknown(self):
        r = next(r for r in self.rows if r["kind"] == "gpu_activity")
        r.update(correlated=False, component_id=0, component_instance=0, flags=16)
        with self.capture() as capture:
            r = next(r for r in capture.events() if r["kind"] == "gpu_activity")
            self.assertEqual(r["attribution"], "unknown")

    def test_invalid_gpu_records_and_count_mismatch(self):
        r = next(r for r in self.rows if r["kind"] == "gpu_activity")
        original = dict(r)
        for patch in (dict(end_ns=1), dict(queue_id="01"), dict(bytes=str(2**64)),
                      dict(device_uuid="bad"), dict(component_id=999), dict(backend="none")):
            with self.subTest(patch=patch):
                r.update(patch)
                with self.assertRaises(TraceError):
                    self.capture()
                r.clear(); r.update(original)
        self.m["statistics"]["gpu_records"] = 2
        with self.capture() as capture:
            messages = io.StringIO()
            self.assertEqual(capture.report(messages), 1)
            self.assertIn("GPU record count mismatch", messages.getvalue())

    def test_pci_unavailable_and_peer_device(self):
        r = next(r for r in self.rows if r["kind"] == "gpu_activity")
        r.update(activity="copy", pci_address="", peer_uuid="02"*16, bytes=str(2**64-1))
        with self.capture() as capture:
            self.assertEqual(capture.db.execute("SELECT count(*) FROM gpu_devices").fetchone()[0], 2)
            r = next(r for r in capture.events() if r["kind"] == "gpu_activity")
            self.assertIsNotNone(r["peer_device"])


if __name__ == "__main__":
    unittest.main()
