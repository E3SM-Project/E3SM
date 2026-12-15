#!/usr/bin/env python3
"""Merge calibrated E3SM captures or summarize inclusive host-span durations.

Uses only the Python standard library. Event sorting and endpoint pairing use
a temporary SQLite database, rather than holding the capture in Python memory.
"""

import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import sqlite3
import sys
import tempfile


SCHEMA = "e3sm-resource-trace"
INT64_MAX = 2**63 - 1
IDENTITY = (
    "span_id", "parent_id", "thread_id", "name_id", "component_id",
    "component_instance", "communicator_id", "phase", "invocation",
    "region_kind", "gptl_thread_id", "step", "model_date", "model_seconds",
)
LOSS = (
    "dropped_records", "context_errors", "incomplete_spans", "thread_limit_hits",
    "name_limit_hits", "metadata_limit_hits", "clock_errors",
)
CPU_LOSS = ("cpu_dropped_records", "cpu_errors", "cpu_thread_limit_hits")
GPU_LOSS = ("gpu_dropped_records", "gpu_errors", "gpu_correlation_errors", "gpu_pending", "gpu_buffer_limit_hits")


def uint64_string(record, key):
    value = string(record, key)
    require(len(value) <= 20 and all(c in "0123456789" for c in value) and value and
            str(int(value)) == value and int(value) <= 2**64 - 1,
            f"{key}: expected canonical unsigned 64-bit decimal string")
    return value


class TraceError(ValueError):
    """Invalid or unsupported input capture."""


def require(condition, message):
    if not condition:
        raise TraceError(message)


def integer(obj, key, minimum=0, maximum=INT64_MAX):
    value = obj.get(key)
    require(type(value) is int and minimum <= value <= maximum,
            f"{key}: expected integer in [{minimum}, {maximum}]")
    return value


def boolean(obj, key):
    require(type(obj.get(key)) is bool, f"{key}: expected boolean")
    return obj[key]


def string(obj, key):
    require(isinstance(obj.get(key), str), f"{key}: expected string")
    return obj[key]


def object_field(obj, key):
    require(isinstance(obj.get(key), dict), f"{key}: expected object")
    return obj[key]


def decode(text):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, f"duplicate JSON key {key}")
            result[key] = value
        return result

    def invalid(value):
        raise TraceError(f"invalid JSON constant {value}")

    value = json.loads(text, object_pairs_hook=unique, parse_constant=invalid)
    require(isinstance(value, dict), "expected JSON object")
    return value


def dump(value):
    return json.dumps(value, ensure_ascii=True, separators=(",", ":"), allow_nan=False)


def validate_thread_metadata(record, offset):
    """Validate optional registration observations and map their clock domain."""
    if record.get("os_start_ticks") is not None:
        integer(record, "os_start_ticks")
    if record.get("accounting_thread_id") is not None:
        integer(record, "accounting_thread_id", 1)
    if "placement" in record:
        p = object_field(record, "placement")
        for key in ("logical_cpu", "core_id", "socket_id", "numa_node",
                    "observation_start_ns", "observation_end_ns"):
            require(key in p, f"placement: missing {key}")
            if p[key] is not None:
                integer(p, key)
        start, end = p["observation_start_ns"], p["observation_end_ns"]
        require(start is None or end is None or start <= end, "placement: reversed observation bounds")
        status = p.get("affinity_status")
        require(status in ("available", "truncated", "unavailable"), "placement: invalid affinity status")
        cpus = p.get("affinity_cpus")
        if status == "unavailable":
            require(cpus is None and p.get("affinity_total_cpus") is None,
                    "placement: unavailable affinity must be null")
        else:
            require(isinstance(cpus, list) and len(cpus) <= 1024, "placement: invalid affinity list")
            require(all(type(cpu) is int and 0 <= cpu <= INT64_MAX for cpu in cpus),
                    "placement: invalid CPU ID")
            require(all(a < b for a, b in zip(cpus, cpus[1:])), "placement: affinity must be sorted and unique")
            total = integer(p, "affinity_total_cpus")
            require(total == len(cpus) if status == "available" else total > len(cpus),
                    "placement: inconsistent affinity count")
        for key in ("observation_start_ns", "observation_end_ns"):
            if p[key] is not None:
                p[key] += offset
    if "openmp" in record:
        omp = object_field(record, "openmp")
        for key in ("thread_id", "team_size", "level"):
            require(key in omp, f"openmp: missing {key}")
            if omp[key] is not None:
                integer(omp, key, 1 if key == "team_size" else 0)
        values = list(omp[key] for key in ("thread_id", "team_size", "level"))
        require(all(v is None for v in values) or all(v is not None for v in values),
                "openmp: partial identity")
        require(omp["thread_id"] is None or omp["thread_id"] < omp["team_size"],
                "openmp: thread outside team")


def sample(clock, key, allow_failed=False):
    value = object_field(clock, key)
    failed = allow_failed and value.get("status") == "failed"
    require(value.get("status") == "ok" or failed, f"{key}: successful calibration required")
    local = integer(value, "local_ns")
    reference = integer(value, "reference_ns")
    uncertainty = integer(value, "uncertainty_ns")
    rtt = integer(value, "roundtrip_ns")
    integer(value, "samples", 0 if failed else 1, 0 if failed else 5)
    require(integer(value, "offset_ns", -INT64_MAX) == reference - local,
            f"{key}: inconsistent clock offset")
    require(uncertainty >= (rtt + 1) // 2, f"{key}: uncertainty smaller than half round trip")
    return value


def validate_manifest(m):
    require(m.get("schema") == SCHEMA and type(m.get("version")) is int and m["version"] == 1,
            "unsupported manifest schema/version")
    string(m, "run_id")
    string(m, "hostname")
    for key in ("world_rank", "driver_rank", "driver_instance"):
        integer(m, key)
    for key in ("selected", "finished", "complete"):
        boolean(m, key)
    if m["selected"]:
        shard = string(m, "shard")
        require(shard and Path(shard).name == shard and shard not in (".", ".."),
                "shard must be a basename")
    else:
        require(m.get("shard") is None, "excluded rank must have null shard")
    clock = object_field(m, "clock")
    require(clock.get("domain") == "host-monotonic" and clock.get("units") == "ns",
            "expected host-monotonic nanosecond clock")
    require(boolean(clock, "cross_rank_calibrated"), "successful startup calibration required")
    integer(clock, "origin_ns")
    integer(clock, "resolution_ns")
    integer(clock, "reference_world_rank")
    require(integer(clock, "driver_size", 1) > m["driver_rank"], "driver rank outside communicator")
    require(integer(clock, "exchanges_per_peer", 5, 5) == 5, "unsupported calibration protocol")
    require(clock.get("method") == ("identity" if m["driver_rank"] == 0 else "root-roundtrip-midpoint"),
            "unexpected calibration method")
    startup = sample(clock, "startup")
    if m["driver_rank"] == 0:
        require(clock["reference_world_rank"] == m["world_rank"] and startup["offset_ns"] == 0
                and startup["uncertainty_ns"] == 0, "invalid reference clock identity")
    boolean(clock, "final_check_requested")
    if boolean(clock, "drift_checked"):
        require(clock["final_check_requested"], "drift checked without final check request")
        sample(clock, "final")
    elif clock.get("final") is not None:
        require(isinstance(clock["final"], dict) and clock["final"].get("status") == "failed",
                "inconsistent final calibration status")
        require(clock["final_check_requested"], "final calibration without final check request")
        sample(clock, "final", allow_failed=True)
    config = object_field(m, "configuration")
    start = integer(config, "step_start", 1)
    integer(config, "step_count", 0, INT64_MAX - start)
    integer(config, "max_threads", 1, 65536)
    for key in ("capture_init", "capture_final", "clock_check_final"):
        boolean(config, key)
    require(config["clock_check_final"] == clock["final_check_requested"], "final check setting mismatch")
    statistics = object_field(m, "statistics")
    for key in LOSS + ("records",):
        integer(statistics, key)
    if "cpu_sample_ms" in config:
        interval = integer(config, "cpu_sample_ms", 0, 2**31-1)
        integer(config, "cpu_buffer_bytes", 0 if interval else -(2**63))
        for key in CPU_LOSS + ("cpu_event_bytes",):
            integer(statistics, key)
        cpu = object_field(m, "cpu_sampling")
        integer(cpu, "records")
        integer(cpu, "thread_capacity", 1, 4096)
        integer(cpu, "tick_hz", 1 if interval and m["backends"]["cpu_sampler"] == "enabled" else 0)
    if "gpu_backend" in config:
        require(config["gpu_backend"] in ("none", "pti"), "unsupported GPU backend")
        integer(config, "gpu_buffer_bytes", 1 if config["gpu_backend"] != "none" else -(2**63))
        for key in GPU_LOSS + ("gpu_records", "gpu_event_bytes", "gpu_metadata_bytes"):
            integer(statistics, key)
        gpu = object_field(m, "gpu_collection")
        require(gpu.get("clock_mapping") == "pti-host-timestamp-callback", "unsupported GPU clock mapping")
        require(gpu.get("device_clock_uncertainty_ns") is None, "PTI device clock uncertainty is unavailable")


@contextmanager
def output_file(path):
    """Publish only complete output, and refuse to overwrite an existing file."""
    path = Path(path)
    require(not path.exists(), f"output already exists: {path}")
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix="." + path.name + ".", delete=False) as stream:
            temporary = Path(stream.name)
            yield stream
        os.link(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink()


class Capture:
    """Disk-backed normalized capture. No list of events or open spans in RAM."""

    def __init__(self, directory, run_id=None, driver_instance=None, temporary_directory=None,
                 progress=None):
        self.progress = progress if progress is not None and progress.enabled else None
        self.event_count = 0
        if self.progress:
            self.progress.start("Discovering capture", unit="manifests")
        self.temporary = tempfile.TemporaryDirectory(prefix="e3sm-trace-", dir=temporary_directory)
        self.db = sqlite3.connect(str(Path(self.temporary.name) / "capture.sqlite"))
        if self.progress:
            # Keep the display alive during disk-backed SQL sorts and sweeps.
            self.db.set_progress_handler(self.progress.pulse, 100000)
        self.db.executescript("""
            PRAGMA cache_size=-4096;
            PRAGMA temp_store=FILE;
            CREATE TABLE manifests(rank INTEGER PRIMARY KEY, driver_rank INTEGER UNIQUE, value TEXT, path TEXT);
            CREATE TABLE names(id INTEGER PRIMARY KEY, value TEXT);
            CREATE TABLE threads(id INTEGER PRIMARY KEY, os_id INTEGER, value TEXT);
            CREATE TABLE host_threads(rank INTEGER, id INTEGER, os_id INTEGER, value TEXT, PRIMARY KEY(rank,id));
            CREATE TABLE cpu_threads(rank INTEGER, id INTEGER, value TEXT, PRIMARY KEY(rank,id));
            CREATE TABLE cpu_raw(id INTEGER, scan INTEGER, value TEXT, PRIMARY KEY(id,scan));
            CREATE TABLE gpu_raw(value TEXT);
            CREATE TABLE gpu_devices(identity TEXT PRIMARY KEY, value TEXT);
            CREATE TABLE raw(span INTEGER, kind TEXT, value TEXT, PRIMARY KEY(span,kind));
            CREATE TABLE steps(step INTEGER PRIMARY KEY, timestamp INTEGER, value TEXT);
            CREATE TABLE events(sort_key TEXT, rank INTEGER, thread INTEGER, value TEXT);
            CREATE TABLE issues(rank INTEGER, message TEXT, resource TEXT);
            CREATE TABLE summary(rank INTEGER, component TEXT, instance INTEGER, name TEXT,
                                 region TEXT, phase INTEGER, incomplete INTEGER, duration TEXT);
        """)
        try:
            paths = Path(directory).glob("*.manifest.json")
            groups = set()
            # Discover identities first: selection must not mix clock domains.
            for index, path in enumerate(paths, 1):
                m = decode(path.read_text(encoding="utf-8"))
                groups.add((string(m, "run_id"), integer(m, "driver_instance")))
                if self.progress:
                    self.progress.advance(index)
            choices = sorted(group for group in groups if
                             (run_id is None or group[0] == run_id) and
                             (driver_instance is None or group[1] == driver_instance))
            require(len(choices) == 1, "select one capture with --run-id and --driver-instance; available: "
                    + ", ".join(f"{run}/driver{instance}" for run, instance in sorted(groups)))
            self.run_id, self.driver_instance = choices[0]
            if self.progress:
                self.progress.finish()
            self.load(directory)
        except Exception:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def close(self):
        if self.progress:
            self.db.set_progress_handler(None, 0)
        self.db.close()
        self.temporary.cleanup()

    def issue(self, rank, message, timestamp=0, thread=-1, resource="capture"):
        self.db.execute("INSERT INTO issues VALUES (?,?,?)", (rank, message, resource))
        self.event(rank, thread, {"kind": "quality", "timestamp_ns": timestamp, "message": message})

    def event(self, rank, thread, event):
        event.update(world_rank=rank, thread_id=thread)
        # Sort exact Python integers, including mapped timestamps outside int64.
        # All inputs are int64; their sums/differences fit comfortably here.
        key = f"{event['timestamp_ns'] + 10**30:031d}"
        self.db.execute("INSERT INTO events VALUES (?,?,?,?)", (key, rank, thread, dump(event)))
        if self.progress:
            self.event_count += 1

    def manifests(self):
        for (value,) in self.db.execute("SELECT value FROM manifests ORDER BY rank"):
            yield decode(value)

    def load(self, directory):
        if self.progress:
            self.progress.start("Reading manifests", unit="manifests")
        reference = None
        origin = None
        for index, path in enumerate(Path(directory).glob("*.manifest.json"), 1):
            try:
                m = decode(path.read_text(encoding="utf-8"))
                if self.progress:
                    self.progress.advance(index)
                if (m["run_id"], m["driver_instance"]) != (self.run_id, self.driver_instance):
                    continue
                validate_manifest(m)
                self.db.execute("INSERT INTO manifests VALUES (?,?,?,?)",
                                (m["world_rank"], m["driver_rank"], dump(m), str(path)))
                clock = m["clock"]
                identity = (clock["reference_world_rank"], clock["driver_size"])
                require(reference is None or reference == identity, "inconsistent reference communicator")
                reference = identity
                mapped_origin = clock["origin_ns"] + clock["startup"]["offset_ns"]
                origin = mapped_origin if origin is None else min(origin, mapped_origin)
            except (ValueError, sqlite3.IntegrityError) as error:
                raise TraceError(f"{path}: {error}") from error
        root = self.db.execute("SELECT value FROM manifests WHERE driver_rank=0").fetchone()
        require(root is not None, "reference rank manifest is required, even if excluded from capture")
        require(decode(root[0])["world_rank"] == reference[0], "reference rank mismatch")
        self.origin = origin
        self.reference_rank, self.driver_size = reference
        count = self.db.execute("SELECT count(*) FROM manifests").fetchone()[0]
        if self.progress:
            self.progress.finish()
        if count != self.driver_size:
            self.issue(self.reference_rank, f"missing rank manifests: {self.driver_size - count}")
        if self.progress:
            self.progress.start("Reading and normalizing rank shards", total=count)
        for index, (rank, value, path) in enumerate(
                self.db.execute("SELECT rank,value,path FROM manifests ORDER BY rank"), 1):
            if self.progress:
                self.progress.advance(index - 1, detail=f"rank {rank}")
            m = decode(value)
            gpu_loss = any(m["statistics"].get(key, 0) for key in GPU_LOSS)
            host_loss = any(m["statistics"].get(key, 0) for key in LOSS + CPU_LOSS)
            for key in ("finished", "complete"):
                if not m[key]:
                    self.issue(rank, f"{key}=false", resource="gpu" if key == "complete" and gpu_loss and not host_loss else "capture")
            for key in LOSS + CPU_LOSS + GPU_LOSS:
                if m["statistics"].get(key, 0):
                    self.issue(rank, f"{key}={m['statistics'][key]}", resource="gpu" if key in GPU_LOSS else "capture")
            clock = m["clock"]
            if clock["final_check_requested"] and not clock["drift_checked"]:
                self.issue(rank, "requested final calibration unavailable")
            self.event(rank, -1, {"kind": "clock", "timestamp_ns": 0,
                                "startup_uncertainty_ns": clock["startup"]["uncertainty_ns"],
                                "drift_checked": clock["drift_checked"],
                                "endpoint_drift_ns": (clock["final"]["offset_ns"] - clock["startup"]["offset_ns"]
                                                      if clock["drift_checked"] else None)})
            if m["selected"]:
                shard = Path(path).parent / m["shard"]
                if not shard.is_file():
                    self.issue(rank, f"missing shard: {m['shard']}")
                else:
                    self.read_shard(m, shard)
            self.db.commit()
            if self.progress:
                self.progress.advance(index)
        if self.progress:
            self.progress.finish()

    def read_shard(self, m, path):
        rank = m["world_rank"]
        offset = m["clock"]["origin_ns"] + m["clock"]["startup"]["offset_ns"] - self.origin
        for table in ("raw", "names", "threads", "steps", "cpu_raw", "gpu_raw"):
            self.db.execute(f"DELETE FROM {table}")
        ended = False
        finish = None
        record_count = 0
        line_number = 0
        with path.open(encoding="utf-8") as stream:
            for line_number, line in enumerate(stream, 1):
                if self.progress and line_number % 1024 == 0:
                    self.progress.pulse()
                try:
                    r = decode(line)
                    kind = string(r, "kind")
                    if line_number == 1:
                        require(kind == "capture_start" and integer(r, "version", 1, 1) == 1
                                and integer(r, "timestamp_ns") == 0, "expected version-1 capture_start")
                        require(line.endswith("\n"), "truncated final JSONL line (missing newline)")
                        r["timestamp_ns"] = offset
                        self.event(rank, -1, r)
                        continue
                    require(not ended, "record follows capture_end")
                    if kind == "name":
                        self.db.execute("INSERT INTO names VALUES (?,?)", (integer(r, "name_id", 1), string(r, "value")))
                    elif kind == "thread":
                        validate_thread_metadata(r, offset)
                        self.db.execute("INSERT INTO threads VALUES (?,?,?)",
                                        (integer(r, "thread_id", 1, m["configuration"]["max_threads"]),
                                         integer(r, "os_thread_id", -1), dump(r)))
                    elif kind == "cpu_thread":
                        require(m["configuration"].get("cpu_sample_ms", 0) > 0, "CPU thread without requested sampling")
                        identifier = integer(r, "sample_thread_id", 1, m["cpu_sampling"]["thread_capacity"])
                        integer(r, "os_thread_id", 1)
                        integer(r, "os_start_ticks")
                        if r.get("host_thread_id") is not None:
                            integer(r, "host_thread_id", 1, m["configuration"]["max_threads"])
                        boolean(r, "sampler")
                        boolean(r, "not_seen_in_last_scan")
                        self.db.execute("INSERT INTO cpu_threads VALUES (?,?,?)", (rank, identifier, dump(r)))
                    elif kind == "cpu_sample":
                        require(m["configuration"].get("cpu_sample_ms", 0) > 0 and
                                m["backends"]["cpu_sampler"] == "enabled", "CPU record without enabled sampling")
                        for key in ("timestamp_ns", "read_start_ns", "read_end_ns", "user_ticks", "system_ticks", "last_cpu"):
                            integer(r, key)
                        require(r["read_start_ns"] <= r["read_end_ns"] == r["timestamp_ns"], "invalid CPU read bounds")
                        window = integer(r, "sampling_window", 1)
                        require(window & 1, "CPU sample outside active window")
                        self.db.execute("INSERT INTO cpu_raw VALUES (?,?,?)",
                                        (integer(r, "sample_thread_id", 1), integer(r, "scan_id", 1), dump(r)))
                    elif kind == "gpu_activity":
                        self.validate_gpu(m, r)
                        self.db.execute("INSERT INTO gpu_raw VALUES (?)", (dump(r),))
                    elif kind == "capture_end":
                        finish = integer(r, "timestamp_ns")
                        for key in ("dropped_records", "incomplete_spans", "context_errors"):
                            require(integer(r, key) == m["statistics"][key] or not m["finished"],
                                    f"{key}: manifest/capture_end mismatch")
                        if finish == 0 and m["statistics"]["clock_errors"]:
                            finish = None
                            self.issue(rank, "capture_end clock timestamp unavailable")
                        else:
                            r["timestamp_ns"] += offset
                            self.event(rank, -1, r)
                        ended = True
                    elif kind in ("span_begin", "span_end", "step"):
                        self.validate_record(r)
                        record_count += 1
                        if kind == "step":
                            self.db.execute("INSERT INTO steps VALUES (?,?,?)", (r["step"], r["timestamp_ns"], dump(r)))
                        else:
                            self.db.execute("INSERT INTO raw VALUES (?,?,?)", (r["span_id"], kind, dump(r)))
                    else:
                        raise TraceError(f"unsupported record kind {kind!r}; update the reader before exporting")
                    require(line.endswith("\n"), "truncated final JSONL line (missing newline)")
                except (ValueError, sqlite3.IntegrityError) as error:
                    raise TraceError(f"{path}:{line_number}: {error}") from error
        require(line_number > 0, f"{path}: empty shard")
        if not ended:
            self.issue(rank, "missing capture_end")
        if m["finished"] and record_count != m["statistics"]["records"]:
            self.issue(rank, f"record count mismatch: shard={record_count}, manifest={m['statistics']['records']}")
        # All metadata has now been read; no event is resolved before this point.
        self.db.execute("INSERT INTO host_threads SELECT ?,id,os_id,value FROM threads", (rank,))
        if m["finished"] and self.db.execute("SELECT count(*) FROM gpu_raw").fetchone()[0] != m["statistics"].get("gpu_records", 0):
            self.issue(rank, "GPU record count mismatch", resource="gpu")
        for (value,) in self.db.execute("SELECT value FROM gpu_raw"):
            self.normalize_gpu(m, decode(value), offset, finish)
        if m["finished"] and self.db.execute("SELECT count(*) FROM cpu_raw").fetchone()[0] != m.get("cpu_sampling", {}).get("records", 0):
            self.issue(rank, "CPU record count mismatch")
        for identifier, value in self.db.execute("SELECT id,value FROM cpu_threads WHERE rank=?", (rank,)):
            metadata = decode(value)
            if metadata["host_thread_id"] is not None:
                host = self.db.execute("SELECT value FROM threads WHERE id=?", (metadata["host_thread_id"],)).fetchone()
                require(host is not None, "undefined CPU host thread")
                host = decode(host[0])
                require(host.get("accounting_thread_id", host["os_thread_id"]) == metadata["os_thread_id"] and
                        host.get("os_start_ticks") == metadata["os_start_ticks"], "CPU lifetime identity mismatch")
        for identifier, scan, value in self.db.execute("SELECT * FROM cpu_raw ORDER BY id,scan"):
            r = decode(value)
            require(self.db.execute("SELECT 1 FROM cpu_threads WHERE rank=? AND id=?", (rank, identifier)).fetchone(),
                    "undefined sampled CPU thread")
            require(finish is None or r["read_end_ns"] <= finish, "CPU sample exceeds capture_end")
            for key in ("timestamp_ns", "read_start_ns", "read_end_ns"):
                r[key] += offset
            self.event(rank, -1, r)
        for (value,) in self.db.execute("SELECT value FROM steps ORDER BY timestamp"):
            r = decode(value)
            self.require_thread(r["thread_id"])
            require(finish is None or r["timestamp_ns"] <= finish, "step exceeds capture_end")
            r["timestamp_ns"] += offset
            self.event(rank, r["thread_id"], r)
        for span, begin, end in self.db.execute("""
                SELECT a.span, b.value, e.value FROM (SELECT DISTINCT span FROM raw) a
                LEFT JOIN raw b ON b.span=a.span AND b.kind='span_begin'
                LEFT JOIN raw e ON e.span=a.span AND e.kind='span_end' ORDER BY a.span"""):
            self.normalize_span(m, span, decode(begin) if begin else None,
                                decode(end) if end else None, offset, finish)

    def validate_record(self, r):
        for key in ("timestamp_ns", "span_id", "parent_id", "thread_id", "name_id", "component_id",
                    "component_instance", "communicator_id", "invocation", "step", "model_date", "flags"):
            integer(r, key)
        integer(r, "gptl_thread_id", -1)
        integer(r, "model_seconds", 0, 86399)
        integer(r, "phase", 0 if r["kind"] == "step" else 1, 3)
        require(r.get("region_kind") in ("driver", "gptl"), "unsupported region_kind")
        if r["kind"] != "step":
            require(r["span_id"] > 0 and r["name_id"] > 0, "span/name IDs must be positive")

    def validate_gpu(self, m, r):
        require(m["configuration"].get("gpu_backend") == r.get("backend") == "pti",
                "GPU record without requested PTI backend")
        require(r.get("activity") in ("kernel", "copy", "fill"), "unsupported GPU activity")
        string(r, "name")
        if "name_truncated" in r:
            boolean(r, "name_truncated")
        for key in ("operation_id", "correlation_id", "queue_id", "bytes"):
            uint64_string(r, key)
        r.setdefault("queue_domain", "backend-handle" if r["queue_id"] != "0" else "unknown")
        require(r["queue_domain"] in ("backend-handle", "sycl", "unknown"), "unsupported GPU queue identity domain")
        for key in ("timestamp_ns", "end_ns", "os_thread_id", "memory_type", "parent_id", "component_id",
                    "component_instance", "communicator_id", "invocation", "step", "model_date", "flags"):
            integer(r, key)
        integer(r, "phase", 0, 3)
        integer(r, "model_seconds", 0, 86399)
        if r.get("append_ns") is not None:
            integer(r, "append_ns", -(2**63))
        require(r["timestamp_ns"] <= r["end_ns"], "reversed GPU activity timestamps")
        for key in ("device_uuid", "peer_uuid"):
            value = string(r, key)
            require(not value or len(value) == 32 and all(c in "0123456789abcdef" for c in value),
                    "invalid GPU UUID")
        for key in ("pci_address", "peer_pci_address"):
            require(len(string(r, key)) <= 16, "invalid GPU PCI address length")
        require(r["device_uuid"] or r["pci_address"], "GPU device identity unavailable")
        if not boolean(r, "correlated"):
            require(r["component_id"] == r["component_instance"] == 0 and r["flags"] & 16,
                    "uncorrelated GPU activity must have unknown context")

    def gpu_device(self, m, uuid, pci):
        scope = "pci-device" if pci else "reported-device"
        identity = dump({"hostname": m["hostname"], "vendor": "intel", "scope": scope, "id": pci or uuid})
        metadata = dict(identity=identity, hostname=m["hostname"], vendor="intel", identity_scope=scope,
                        pci_address=pci, device_uuid=uuid if not pci else None,
                        hierarchy="PTI-reported UUIDs retained on activity; physical/tile hierarchy unavailable")
        self.db.execute("INSERT OR IGNORE INTO gpu_devices VALUES (?,?)", (identity, dump(metadata)))
        return identity

    def normalize_gpu(self, m, r, offset, finish):
        r["gpu_device"] = self.gpu_device(m, r["device_uuid"], r["pci_address"])
        r["peer_device"] = self.gpu_device(m, r["peer_uuid"], r["peer_pci_address"]) if r["peer_uuid"] or r["peer_pci_address"] else None
        r["component"] = self.name(r["component_id"]) if r["correlated"] else "unknown"
        r["attribution"] = "component" if r["correlated"] and r["component_id"] and not r["flags"] & (16 | 32) else "unknown"
        r["device_clock_uncertainty_ns"] = None
        host = self.db.execute("SELECT id FROM threads WHERE os_id=?", (r["os_thread_id"],)).fetchall()
        r["host_thread_id"] = host[0][0] if len(host) == 1 else None
        if finish is not None and r["end_ns"] > finish:
            self.issue(m["world_rank"], "GPU timestamp exceeds capture_end; device clock mapping uncertainty unavailable", resource="gpu")
        r["duration_ns"] = r["end_ns"] - r["timestamp_ns"]
        for key in ("timestamp_ns", "end_ns", "append_ns"):
            if r[key] is not None:
                r[key] += offset
        # Do not clip asynchronous GPU execution to its host callback or window.
        self.event(m["world_rank"], -1, r)

    def require_thread(self, thread):
        require(self.db.execute("SELECT 1 FROM threads WHERE id=?", (thread,)).fetchone() is not None,
                f"undefined thread {thread}")

    def name(self, identifier):
        if identifier == 0:
            return "unknown"
        row = self.db.execute("SELECT value FROM names WHERE id=?", (identifier,)).fetchone()
        require(row is not None, f"undefined name {identifier}")
        return row[0]

    def boundary(self, step):
        row = self.db.execute("SELECT timestamp FROM steps WHERE step=?", (step,)).fetchone()
        return row[0] if row else None

    def normalize_span(self, m, span, begin, end, offset, finish):
        r = dict(begin or end)
        require(finish is None or all(endpoint is None or endpoint["timestamp_ns"] <= finish
                                     for endpoint in (begin, end)), f"span {span}: endpoint exceeds capture_end")
        self.require_thread(r["thread_id"])
        r.update(name=self.name(r["name_id"]), component=self.name(r["component_id"]))
        r["kind"] = "span"
        r["observed_begin_ns"] = begin["timestamp_ns"] + offset if begin else None
        r["observed_end_ns"] = end["timestamp_ns"] + offset if end else None
        r["timestamp_ns"] += offset
        r["duration_ns"] = None
        r["flags"] = (begin["flags"] if begin else 0) | (end["flags"] if end else 0)
        r["clipped_start"] = bool(r["flags"] & 1)
        r["clipped_end"] = bool(r["flags"] & 2)
        r["outside_window"] = False
        problem = None
        if begin is None or end is None:
            problem = f"span {span}: missing {'begin' if begin is None else 'end'}"
        else:
            require(all(begin[key] == end[key] for key in IDENTITY), f"span {span}: endpoint identity mismatch")
            start, stop = begin["timestamp_ns"], end["timestamp_ns"]
            require(start <= stop and (finish is None or stop <= finish), f"span {span}: invalid timestamps")
            if r["phase"] == 2:
                config = m["configuration"]
                lower = self.boundary(config["step_start"])
                upper = self.boundary(config["step_start"] + config["step_count"])
                if (r["clipped_start"] and lower is None) or (r["clipped_end"] and upper is None):
                    problem = f"span {span}: missing capture-window boundary"
                else:
                    require(lower is None or upper is None or lower <= upper,
                            f"span {span}: reversed capture-window boundaries")
                    r["outside_window"] = ((lower is not None and stop < lower) or
                                           (upper is not None and start > upper))
                    if lower is not None:
                        start = max(start, lower)
                        stop = max(stop, lower)
                    if upper is not None:
                        start = min(start, upper)
                        stop = min(stop, upper)
            elif r["clipped_start"] or r["clipped_end"]:
                problem = f"span {span}: phase boundary unavailable"
            if problem is None:
                r["timestamp_ns"] = start + offset
                r["duration_ns"] = stop - start
        r["incomplete"] = problem is not None
        if problem:
            self.issue(m["world_rank"], problem, r["timestamp_ns"], r["thread_id"])
        self.db.execute("INSERT INTO summary VALUES (?,?,?,?,?,?,?,?)",
                        (m["world_rank"], r["component"], r["component_instance"], r["name"],
                         r["region_kind"], r["phase"], int(r["incomplete"]),
                         str(r["duration_ns"]) if r["duration_ns"] is not None else None))
        self.event(m["world_rank"], r["thread_id"], r)

    def header(self):
        return {"kind": "merged_capture", "schema": "e3sm-resource-trace-merged", "version": 1,
                "run_id": self.run_id, "driver_instance": self.driver_instance, "units": "ns",
                "reference_world_rank": self.reference_rank, "reference_origin_ns": self.origin,
                "clock_mapping": "startup-offset", "drift_interpolated": False,
                "clock_limit": "Uncertainty applies at calibration; endpoint drift does not bound whole-run error."}

    def events(self):
        for (value,) in self.db.execute("SELECT value FROM events ORDER BY sort_key,rank,thread,rowid"):
            yield decode(value)

    def report(self, stream=sys.stderr):
        count = 0
        for rank, message in self.db.execute("SELECT rank,message FROM issues ORDER BY rank,rowid"):
            print(f"WARNING rank {rank}: {message}", file=stream)
            count += 1
        return count

    def merge(self, stream):
        print(dump(self.header()), file=stream)
        for m in self.manifests():
            print(dump({"kind": "rank_metadata", "manifest": m}), file=stream)
        for rank, value in self.db.execute("SELECT rank,value FROM host_threads ORDER BY rank,id"):
            metadata = decode(value)
            metadata.update(kind="thread_metadata", world_rank=rank)
            print(dump(metadata), file=stream)
        for rank, value in self.db.execute("SELECT rank,value FROM cpu_threads ORDER BY rank,id"):
            metadata = decode(value)
            metadata.update(world_rank=rank)
            print(dump(metadata), file=stream)
        for (value,) in self.db.execute("SELECT value FROM gpu_devices ORDER BY identity"):
            metadata = decode(value)
            metadata["kind"] = "gpu_device"
            print(dump(metadata), file=stream)
        for event in self.events():
            print(dump(event), file=stream)
        count = self.db.execute("SELECT count(*) FROM issues").fetchone()[0]
        print(dump({"kind": "merge_end", "quality_issues": count, "complete": count == 0}), file=stream)

    def summary(self, stream):
        print("world_rank\tcomponent\tinstance\tregion\tkind\tphase\tspans\tincomplete\tinclusive_ns", file=stream)
        # Sort groups on disk and sum with Python integers, avoiding int64 SUM overflow.
        query = """SELECT * FROM summary ORDER BY rank,component,instance,name,region,phase"""
        previous = None
        count = incomplete = total = 0

        def row():
            # JSON quoting keeps names containing tabs/newlines on one TSV row.
            print("\t".join(str(v) if not isinstance(v, str) else dump(v) for v in
                            (*previous, count, incomplete, total)), file=stream)

        for *fields, partial, duration in self.db.execute(query):
            key = tuple(fields)
            if previous is not None and key != previous:
                row()
                count = incomplete = total = 0
            previous = key
            count += 1
            incomplete += partial
            if duration is not None:
                total += int(duration)
        if previous is not None:
            row()


def arguments(description, export=False):
    parser = argparse.ArgumentParser(description=description)
    if not export:
        parser.add_argument("command", choices=("merge", "summary"))
    parser.add_argument("directory", type=Path, help="directory containing manifests and shards")
    parser.add_argument("--run-id", help="required if several runs are present")
    parser.add_argument("--driver-instance", type=int, help="required if several driver instances are present")
    parser.add_argument("--temp-dir", type=Path, help="scratch directory for disk-backed sorting and pairing")
    parser.add_argument("-o", "--output", type=Path, required=export, help="new output file (never overwritten)")
    if export:
        progress = parser.add_mutually_exclusive_group()
        progress.add_argument("--progress", action="store_true", default=None,
                              help="show progress on stderr, including when redirected")
        progress.add_argument("--no-progress", dest="progress", action="store_false",
                              help="disable progress (default: show it when stderr is a terminal)")
    return parser


def main():
    parser = arguments(__doc__)
    args = parser.parse_args()
    try:
        with Capture(args.directory, args.run_id, args.driver_instance, args.temp_dir) as capture:
            operation = capture.merge if args.command == "merge" else capture.summary
            if args.output:
                with output_file(args.output) as stream:
                    operation(stream)
            else:
                operation(sys.stdout)
            capture.report()
    except (OSError, ValueError, sqlite3.Error) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()
