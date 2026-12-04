"""Exercise the shared driver wrapper without model inputs or a CIME case."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ENABLED = str(Path(sys.argv.pop(1)).resolve())
DISABLED = str(Path(sys.argv.pop(1)).resolve())
LAUNCHER = sys.argv.pop(1) if len(sys.argv) > 1 else None


class DriverTraceTests(unittest.TestCase):
    def capture(self, settings="", backend=ENABLED, lid="test-run", instance=1, ranks=1, mode="normal", metadata=""):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "drv_in"
            output = root / "capture"
            profile_disable = '.false.' if mode == 'gptl' else '.true.'
            path.write_text(f"&prof_inparm profile_disable={profile_disable} /\n&trace_inparm\n"
                            f"trace_output_dir='{output}'\ntrace_buffer_bytes=65536\n{settings}\n/\n{metadata}")
            if mode == 'output-file':
                output.write_text('existing output path is a file')
            environment = dict(os.environ)
            environment.pop("LID", None)
            if lid is not None:
                environment["LID"] = lid
            command = [backend, str(path), str(instance), mode]
            if ranks > 1:
                command = [LAUNCHER, "-n", str(ranks)] + command
            result = subprocess.run(command, cwd=root, env=environment,
                                    text=True, capture_output=True, timeout=30)
            manifests = [json.loads(p.read_text()) for p in sorted(output.glob("*.manifest.json"))]
            shards = {p.name: [json.loads(line) for line in p.read_text().splitlines()]
                      for p in output.glob("*.jsonl")}
            # Restrict checks to collector output, but surface launcher failures.
            self.assertEqual(sorted(p.name for p in root.iterdir()),
                             ["capture", "drv_in"] if output.exists() else ["drv_in"],
                             result.stdout + result.stderr)
            return result, manifests, shards

    def success(self, **kwargs):
        result, manifests, shards = self.capture(**kwargs)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(result.stdout.count("DRIVER_FINISHED"), kwargs.get("ranks", 1), result.stdout)
        for manifest in manifests:
            self.assertTrue(manifest["finished"])
        return manifests, shards

    def begins(self, manifest, shards):
        if not manifest["selected"]:
            self.assertIsNone(manifest["shard"])
            return []
        records = shards[manifest["shard"]]
        names = {r["name_id"]: r["value"] for r in records if r["kind"] == "name"}
        starts = [r for r in records if r["kind"] == "span_begin"]
        stops = [r for r in records if r["kind"] == "span_end"]
        self.assertEqual({r["span_id"] for r in starts}, {r["span_id"] for r in stops})
        for start in starts:
            end = next(r for r in stops if r["span_id"] == start["span_id"])
            self.assertGreaterEqual(end["timestamp_ns"], start["timestamp_ns"])
            for field in ("component_id", "component_instance", "communicator_id", "phase", "step", "invocation"):
                self.assertEqual(start[field], end[field])
            start["region_name"] = names[start["name_id"]]
            start["component_name"] = names[start["component_id"]] if start["component_id"] else "cpl"
        return starts

    def test_disabled(self):
        for backend in (ENABLED, DISABLED):
            with self.subTest(backend=backend):
                manifests, shards = self.success(backend=backend)
                self.assertEqual(manifests, [])
                self.assertEqual(shards, {})
                manifests, _ = self.success(backend=backend, settings="trace_step_start=-1\ntrace_detail_limit=-99\ntrace_clock_check_final=.true.")
                self.assertEqual(manifests, [])

    def check_clock(self, manifest, ranks=1, final=False, reference=0):
        clock = manifest["clock"]
        self.assertTrue(clock["cross_rank_calibrated"])
        self.assertEqual(clock["reference_world_rank"], reference)
        self.assertEqual(clock["driver_size"], ranks)
        self.assertEqual(clock["final_check_requested"], final)
        self.assertEqual(clock["drift_checked"], final)
        self.assertEqual(manifest["configuration"]["clock_check_final"], final)
        for sample in (clock["startup"], clock["final"]) if final else (clock["startup"],):
            self.assertEqual(sample["status"], "ok")
            self.assertGreaterEqual(sample["samples"], 1)
            self.assertEqual(sample["offset_ns"], sample["reference_ns"] - sample["local_ns"])
            self.assertGreaterEqual(sample["uncertainty_ns"], (sample["roundtrip_ns"] + 1) // 2)
            if manifest["driver_rank"] == 0:
                self.assertEqual(sample["offset_ns"], 0)
                self.assertEqual(sample["uncertainty_ns"], 0)
                self.assertEqual(sample["samples"], 1)
            else:
                self.assertEqual(sample["samples"], 5)
        if not final:
            self.assertIsNone(clock["final"])

    def test_clock_calibration_and_optional_final_check(self):
        for final in (False, True):
            settings = "trace_enable=.true.\ntrace_clock_check_final=" + (".true." if final else ".false.")
            manifests, shards = self.success(settings=settings)
            self.check_clock(manifests[0], final=final)
            self.assertTrue(manifests[0]["complete"])
            self.begins(manifests[0], shards)
        manifests, shards = self.success(settings="trace_enable=.true.\ntrace_ranks='1'")
        self.check_clock(manifests[0])
        self.assertFalse(manifests[0]["selected"])
        self.assertEqual(shards, {})

    def test_empty_and_null_group_metadata(self):
        manifests, shards = self.success(mode="groups", settings="trace_enable=.true.")
        manifest = manifests[0]
        self.assertTrue(manifest["complete"])
        groups = {c["communicator_id"]: c for c in manifest["communicators"]}
        self.assertEqual(groups[11], {"communicator_id": 11, "local_rank": 0, "size": 1, "nthreads": 1})
        self.assertEqual(groups[14], {"communicator_id": 14, "local_rank": -1, "size": 0, "nthreads": 3})
        self.assertEqual(groups[15], {"communicator_id": 15, "local_rank": -1, "size": 0, "nthreads": 4})
        self.begins(manifest, shards)
        for backend in (ENABLED, DISABLED):
            manifests, shards = self.success(mode="groups", backend=backend)
            self.assertEqual(manifests, [])
            self.assertEqual(shards, {})

    @unittest.skipUnless(LAUNCHER, "MPI launcher supplied for multi-rank clock tests")
    def test_multi_rank_clock_reference(self):
        for final in (False, True):
            for mode in ("normal", "reordered"):
                settings = "trace_enable=.true.\ntrace_clock_check_final=" + (".true." if final else ".false.")
                manifests, shards = self.success(settings=settings, ranks=2, mode=mode)
                self.assertEqual(len(manifests), 2)
                for manifest in manifests:
                    self.check_clock(manifest, ranks=2, final=final, reference=1 if mode == "reordered" else 0)
                    self.assertTrue(manifest["complete"])
                    self.begins(manifest, shards)
        # The calibration reference still participates when it has no event shard.
        manifests, _ = self.success(settings="trace_enable=.true.\ntrace_ranks='1'", ranks=2)
        for manifest in manifests:
            self.check_clock(manifest, ranks=2)
        self.assertFalse(manifests[0]["selected"])

    def test_host_callbacks(self):
        manifests, shards = self.success(settings="trace_enable=.true.\ntrace_step_start=2\ntrace_step_count=2")
        self.assertEqual(len(manifests), 1)
        manifest = manifests[0]
        self.assertTrue(manifest["complete"])
        self.assertEqual(manifest["run_id"], "LID_test-run")
        self.assertEqual(manifest["driver_instance"], 1)
        self.assertEqual({c["implementation"] for c in manifest["components"]}, {"unknown"})
        starts = self.begins(manifest, shards)
        self.assertEqual(len(starts), 6)
        self.assertEqual({s["phase"] for s in starts}, {2})
        self.assertEqual({s["step"] for s in starts}, {2, 3})
        for step in (2, 3):
            first = [s for s in starts if s["step"] == step and s["component_instance"] == 1]
            self.assertEqual([s["invocation"] for s in first], [1, 2])
            self.assertEqual([s["region_name"] for s in first], ["atm.run.phase0", "atm.run.phase1"])
            self.assertEqual({s["communicator_id"] for s in first}, {11})
            self.assertEqual({s["model_seconds"] for s in first}, {step*60})

    def test_coupler_phases(self):
        manifests, shards = self.success(mode="phases", settings="trace_enable=.true.\n"
                                        "trace_step_start=2\ntrace_step_count=2\n"
                                        "trace_capture_init=.true.\ntrace_capture_final=.true.\n"
                                        "trace_components='cpl'")
        self.assertTrue(manifests[0]["complete"])
        starts = self.begins(manifests[0], shards)
        self.assertEqual(len(starts), 6)
        self.assertEqual({s["component_name"] for s in starts}, {"cpl"})
        self.assertEqual({s["component_instance"] for s in starts}, {0})
        self.assertEqual({s["invocation"] for s in starts}, {0})
        self.assertEqual([(s["region_name"], s["phase"], s["step"]) for s in starts], [
            ("CPL:test_init", 1, 0),
            ("CPL:test_exchange", 2, 2), ("CPL:test_mapping", 2, 2),
            ("CPL:test_exchange", 2, 3), ("CPL:test_mapping", 2, 3),
            ("CPL:test_final", 3, 5),
        ])
        for mapping in (s for s in starts if s["region_name"] == "CPL:test_mapping"):
            exchange = next(s for s in starts if s["region_name"] == "CPL:test_exchange"
                            and s["step"] == mapping["step"])
            self.assertEqual(mapping["parent_id"], exchange["span_id"])
            self.assertEqual(mapping["communicator_id"], 8)

    def test_callback_context_publication(self):
        manifests, shards = self.success(mode="context", settings="trace_enable=.true.")
        self.assertTrue(manifests[0]["complete"])
        self.assertTrue(self.begins(manifests[0], shards))
        manifests, _ = self.success(mode="context")
        self.assertEqual(manifests, [])

    def test_fortran_gptl_wrappers_under_driver_callback(self):
        settings = "trace_enable=.true.\ntrace_detail_limit=-1"
        manifests, shards = self.success(mode="gptl", settings=settings)
        manifest = manifests[0]
        self.assertTrue(manifest["complete"])
        starts = self.begins(manifest, shards)
        for step in range(1, 5):
            parent = next(s for s in starts if s["region_name"] == "f/fortran_parent" and s["step"] == step)
            callback = next(s for s in starts if s["span_id"] == parent["parent_id"])
            self.assertEqual(callback["region_name"], "atm.run.phase0")
            for name in ("f/fortran_child", "f/fortran_handle"):
                child = next(s for s in starts if s["region_name"] == name and s["step"] == step)
                self.assertEqual(child["parent_id"], parent["span_id"])
                self.assertEqual(child["component_name"], "atm")
        self.assertFalse(any(s["region_name"] == "f/fortran_aggregate" for s in starts))
        self.assertEqual(manifest["statistics"]["aggregate_timers"], 4)
        manifests, shards = self.success(mode="gptl-disabled", settings=settings)
        self.assertFalse(any(s["region_kind"] == "gptl" for s in self.begins(manifests[0], shards)))

    def test_coupler_filter_and_disabled_path(self):
        manifests, shards = self.success(mode="phases", settings="trace_enable=.true.\n"
                                        "trace_components='atm'")
        starts = self.begins(manifests[0], shards)
        self.assertTrue(starts)
        self.assertEqual({s["component_name"] for s in starts}, {"atm"})
        self.assertFalse(any(s["region_name"].startswith("CPL:") for s in starts))
        for backend in (ENABLED, DISABLED):
            manifests, shards = self.success(mode="phases", backend=backend)
            self.assertEqual(manifests, [])
            self.assertEqual(shards, {})

    def test_init_final_and_instance_filter(self):
        manifests, shards = self.success(settings="trace_enable=.true.\ntrace_step_count=0\n"
                                        "trace_capture_init=.true.\ntrace_capture_final=.true.\n"
                                        "trace_components='atm:2'", instance=3)
        self.assertEqual(manifests[0]["driver_instance"], 3)
        starts = self.begins(manifests[0], shards)
        self.assertEqual([s["phase"] for s in starts], [1, 3])
        self.assertEqual({s["component_instance"] for s in starts}, {2})
        self.assertEqual({s["component_name"] for s in starts}, {"atm"})

    def test_rank_exclusion(self):
        manifests, shards = self.success(settings="trace_enable=.true.\ntrace_ranks='1'")
        self.assertFalse(manifests[0]["selected"])
        self.assertEqual(shards, {})
        self.assertEqual(len(manifests[0]["components"]), 3)
        self.assertEqual(len(manifests[0]["communicators"]), 3)

    def test_implementation_and_group_metadata(self):
        manifests, _ = self.success(settings="trace_enable=.true.",
                                    metadata="&trace_metadata trace_component_models(1)='eamxx', "
                                    "trace_component_models(4)='docn' /\n")
        manifest = manifests[0]
        self.assertTrue(manifest["complete"])
        self.assertEqual([(c["slot"], c["implementation"], c["component_instance"], c["communicator_id"])
                          for c in manifest["components"]],
                         [("atm", "eamxx", 1, 11), ("atm", "eamxx", 2, 12), ("ocn", "docn", 1, 13)])
        self.assertEqual(manifest["communicators"], [
            {"communicator_id": 11, "local_rank": 0, "size": 1, "nthreads": 1},
            {"communicator_id": 12, "local_rank": 0, "size": 1, "nthreads": 1},
            {"communicator_id": 13, "local_rank": 0, "size": 1, "nthreads": 2},
        ])

    def test_metadata_errors_only_when_enabled(self):
        malformed = "&trace_metadata unexpected_field='bad' /\n"
        manifests, _ = self.success(metadata=malformed)
        self.assertEqual(manifests, [])
        for kwargs in ({"metadata": malformed}, {"mode": "conflict"},
                       {"metadata": "&trace_metadata trace_component_models(1)='" + "x"*256 + "' /\n"}):
            with self.subTest(kwargs=kwargs):
                result, _, _ = self.capture(settings="trace_enable=.true.", **kwargs)
                self.assertNotIn("DRIVER_FINISHED", result.stdout)
                message = "conflicting communicator metadata" if "mode" in kwargs else "trace_metadata read failed"
                self.assertIn(message, result.stdout + result.stderr)

    def test_fallback_id_and_filename_encoding(self):
        manifests, _ = self.success(settings="trace_enable=.true.", lid=None)
        self.assertRegex(manifests[0]["run_id"], r"^direct_[0-9_]+$")
        manifests, _ = self.success(settings="trace_enable=.true.", lid="test._run")
        self.assertEqual(manifests[0]["run_id"], "LID_test_2E_5Frun")

    def test_enabled_preinstalled_fallback(self):
        result, manifests, _ = self.capture(backend=DISABLED, settings="trace_enable=.true.")
        self.assertNotIn("DRIVER_FINISHED", result.stdout)
        self.assertIn("requires repository-built shared GPTL", result.stdout + result.stderr)
        self.assertEqual(manifests, [])

    def test_repeated_initialization_and_long_lid(self):
        for kwargs in ({"mode": "repeat"}, {"lid": "x" * 256}):
            with self.subTest(kwargs=kwargs):
                result, _, _ = self.capture(settings="trace_enable=.true.", **kwargs)
                self.assertNotIn("DRIVER_FINISHED", result.stdout)
        result, manifests, _ = self.capture(settings="trace_enable=.true.", mode="collision")
        self.assertNotIn("DRIVER_FINISHED", result.stdout)
        self.assertTrue(manifests[0]["finished"])
        self.assertTrue(manifests[0]["complete"])
        result, _, _ = self.capture(settings="trace_enable=.true.", mode="output-file")
        self.assertNotIn("DRIVER_FINISHED", result.stdout)
        self.assertIn("unable to initialize requested capture", result.stdout + result.stderr)

    def test_overflow_is_nonfatal(self):
        manifests, _ = self.success(settings="trace_enable=.true.\ntrace_buffer_bytes=120")
        self.assertFalse(manifests[0]["complete"])
        self.assertGreater(manifests[0]["statistics"]["dropped_records"], 0)

    @unittest.skipUnless(LAUNCHER, "MPI launcher supplied for disjoint-rank tests")
    def test_disjoint_ranks(self):
        manifests, shards = self.success(settings="trace_enable=.true.", ranks=2,
                                        metadata="&trace_metadata trace_component_models(1)='eamxx' /\n")
        self.assertEqual(len(manifests), 2)
        self.assertEqual({m["run_id"] for m in manifests}, {"LID_test-run"})
        for manifest in manifests:
            starts = self.begins(manifest, shards)
            component = "atm" if manifest["world_rank"] == 0 else "ocn"
            self.assertEqual({s["component_name"] for s in starts}, {component})
            self.assertEqual(manifest["components"][0]["implementation"], "eamxx")
            groups = {c["communicator_id"]: c for c in manifest["communicators"]}
            self.assertEqual(groups[11]["local_rank"], 0 if manifest["world_rank"] == 0 else -1)
            self.assertEqual(groups[13]["local_rank"], 0 if manifest["world_rank"] == 1 else -1)
        manifests, shards = self.success(settings="trace_enable=.true.", ranks=2, mode="split")
        self.assertEqual({m["driver_rank"] for m in manifests}, {0})
        self.assertEqual({m["driver_instance"] for m in manifests}, {1, 2})
        self.assertEqual({m["world_rank"] for m in manifests}, {0, 1})


if __name__ == "__main__":
    unittest.main()
