"""Test startup configuration and its perf_mod integration without a model case."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXECUTABLE = str(Path(sys.argv.pop(1)).resolve())
LAUNCHER = sys.argv.pop(1) if len(sys.argv) > 1 else None


class TraceConfigTests(unittest.TestCase):
    def run_config(self, settings, mode="read", threads=4, ranks=1, rendered=None):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "drv_in"
            if rendered is not None:
                rendered.write_output_file(str(path), groups=["trace_inparm"])
            elif settings is not None:
                path.write_text(settings)
            command = [EXECUTABLE, str(path), mode, str(threads)]
            if ranks > 1:
                command = [LAUNCHER, "-n", str(ranks)] + command
            result = subprocess.run(command, cwd=directory, capture_output=True, text=True, timeout=30)
            # Startup parsing must never initialize the collector or create output.
            self.assertEqual(sorted(p.name for p in Path(directory).iterdir()),
                             ["drv_in"] if path.exists() else [], result.stdout + result.stderr)
            configs = [line.split("|")[1:] for line in result.stdout.splitlines()
                       if line.startswith("CONFIG|")]
            return result, configs

    def check(self, settings, expected, mode="read", threads=4, ranks=1, rendered=None):
        result, configs = self.run_config(settings, mode, threads, ranks, rendered)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(len(configs), ranks, result.stdout + result.stderr)
        keys = ("rank", "status", "enabled", "threads", "init", "final", "start", "count", "bytes",
                "detail", "clock_final", "cpu_ms", "cpu_bytes", "gpu_backend", "gpu_bytes", "output", "components", "ranks", "nodes", "message")
        for fields in configs:
            config = dict(zip(keys, fields))
            for key, value in expected.items():
                self.assertEqual(config[key], str(value), (key, config))
        return result, configs

    def test_defaults_and_missing_group_or_file(self):
        for settings in (None, "&prof_inparm profile_disable=.true. /\n", "&trace_inparm /\n"):
            with self.subTest(settings=settings):
                self.check(settings, {"status": 0, "enabled": 0, "start": 1, "count": 5,
                                      "bytes": 67108864, "clock_final": 0, "gpu_backend": 0, "gpu_bytes": 67108864, "output": "timing/trace"})

    def test_disabled_skips_trace_checks(self):
        self.check("&trace_inparm trace_step_start=-1, trace_step_count=-99, trace_buffer_bytes=-1, "
                   "trace_ranks='bad', trace_output_dir='' /\n", {"status": 0, "enabled": 0}, threads=-1)
        self.check("&trace_inparm trace_enable=.true. /\n",
                   {"status": 0, "enabled": 0, "start": 1, "count": 5}, mode="reset")

    def test_enabled_fields_and_int64(self):
        self.check("&trace_inparm trace_enable=.true., trace_gpu_backend='pti', trace_gpu_buffer_bytes=4294967296 /\n",
                   {"status": 0, "gpu_backend": 1, "gpu_bytes": 4294967296})
        self.check("&trace_inparm trace_enable=.true., trace_cpu_sample_ms=100, trace_cpu_buffer_bytes=4294967296 /\n",
                   {"status": 0, "cpu_ms": 100, "cpu_bytes": 4294967296})
        self.check("&trace_inparm trace_enable=.true., trace_step_count=2, trace_detail_limit=-1 /\n",
                   {"status": 0, "enabled": 1, "count": 2, "detail": -1}, mode="local")
        self.check("&TRACE_INPARM trace_enable=.true., trace_step_start=2147483648, trace_step_count=9, "
                   "trace_buffer_bytes=4294967296, trace_detail_limit=3, trace_clock_check_final=.true., trace_capture_init=.true., trace_capture_final=.true., "
                   "trace_output_dir='chosen output', trace_components='atm,ocn:2', "
                   "trace_ranks='0,4-7', trace_nodes='node*' /\n",
                   {"status": 0, "enabled": 1, "threads": 4, "init": 1, "final": 1,
                    "start": 2147483648, "count": 9, "bytes": 4294967296, "detail": 3, "clock_final": 1, "output": "chosen output",
                    "components": "atm,ocn:2", "ranks": "0,4-7", "nodes": "node*"})

    def test_invalid_enabled_settings(self):
        for field in ("trace_gpu_backend='invalid'", "trace_gpu_backend='pti', trace_gpu_buffer_bytes=1", "trace_detail_limit=-2", "trace_cpu_sample_ms=-1", "trace_cpu_sample_ms=100, trace_cpu_buffer_bytes=1",
                      "trace_step_start=0", "trace_step_count=-1", "trace_buffer_bytes=1",
                      "trace_ranks='4-2'", "trace_nodes=''", "trace_components='atm,'", "trace_output_dir=''",
                      "trace_step_start=9223372036854775807, trace_step_count=1"):
            with self.subTest(field=field):
                self.check("&trace_inparm trace_enable=.true., " + field + " /\n", {"status": -1})
        self.check("&trace_inparm trace_enable=.true. /\n", {"status": -1}, threads=0)

    def test_string_limits(self):
        for name, limit in (("trace_output_dir", 1023), ("trace_components", 511),
                            ("trace_ranks", 511), ("trace_nodes", 511)):
            # A rank list of spaces around * is valid at the string capacity.
            value = "*" + " " * (limit - 2) + "*" if name != "trace_ranks" else " " * (limit - 1) + "*"
            with self.subTest(name=name):
                self.check(f"&trace_inparm trace_enable=.true., {name}='{value}' /\n", {"status": 0})
                self.check(f"&trace_inparm trace_enable=.true., {name}='{'x' * (limit + 1)}' /\n",
                           {"status": -1})

    def test_malformed_group(self):
        _, configs = self.check("&trace_inparm trace_enable=.true., unknown_trace_option=1 /\n", {"status": -1})
        self.assertIn("namelist read failed", configs[0][-1])

    def test_perf_summary_independence(self):
        for disabled in (".true.", ".false."):
            with self.subTest(profile_disable=disabled):
                self.check(f"&prof_inparm profile_disable={disabled} /\n"
                           "&trace_inparm trace_enable=.true., trace_step_count=2, trace_detail_limit=-1 /\n",
                           {"status": 0, "enabled": 1, "count": 2, "detail": -1}, mode="perf")
        result, configs = self.run_config("&prof_inparm profile_disable=.true. /\n"
                                    "&trace_inparm trace_enable=.true., trace_step_start=0 /\n", mode="perf")
        # perf_utils passes error code zero to MPI_Abort; startup must terminate
        # even when that MPI implementation reports exit status zero.
        self.assertEqual(configs, [])
        self.assertIn("trace_inparm", result.stdout + result.stderr)

    def test_generated_driver_namelists(self):
        from test_namelist import TraceNamelistTests
        for driver in ("driver-mct", "driver-moab"):
            with self.subTest(driver=driver):
                generator = TraceNamelistTests().generate(driver, "trace_enable=.true.\n"
                                                         "timing_dir='my timing'\ntrace_step_count=2\n")
                self.check(None, {"status": 0, "enabled": 1, "output": "my timing/trace", "count": 2, "detail": 0},
                           rendered=generator)

    @unittest.skipUnless(LAUNCHER, "MPI launcher supplied for multi-rank configuration tests")
    def test_distribution(self):
        self.check("&trace_inparm trace_enable=.true., trace_cpu_sample_ms=100, trace_cpu_buffer_bytes=4294967296, "
                   "trace_gpu_backend='pti', trace_gpu_buffer_bytes=4294967296, "
                   "trace_step_start=2147483648, trace_step_count=7, "
                   "trace_buffer_bytes=4294967296, trace_detail_limit=3, trace_clock_check_final=.true., trace_capture_init=.true., trace_capture_final=.true., "
                   "trace_components='atm,ocn:2', trace_ranks='0,4-7', trace_nodes='host*', "
                   "trace_output_dir='chosen output' /\n",
                   {"status": 0, "enabled": 1, "start": 2147483648, "count": 7, "bytes": 4294967296, "detail": 3, "clock_final": 1,
                    "init": 1, "final": 1, "components": "atm,ocn:2", "ranks": "0,4-7", "nodes": "host*",
                    "cpu_ms": 100, "cpu_bytes": 4294967296, "gpu_backend": 1, "gpu_bytes": 4294967296, "output": "chosen output"}, ranks=2)
        self.check("&trace_inparm trace_step_start=-1 /\n", {"status": 0, "enabled": 0}, ranks=2)
        self.check("&trace_inparm unknown_trace_option=1 /\n", {"status": -1}, ranks=2)
        self.check("&prof_inparm profile_disable=.true. /\n"
                   "&trace_inparm trace_enable=.true., trace_step_count=7 /\n",
                   {"status": 0, "enabled": 1, "count": 7}, mode="perf", ranks=2)


if __name__ == "__main__":
    unittest.main()
