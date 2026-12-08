"""Disk-backed pairing of scheduled CPU accounting and conservative attribution."""

from trace_merge import CPU_LOSS, GPU_LOSS, LOSS, decode, dump, require


def time_key(value):
    return f"{value + 10**30:031d}"


def add_metric(db, rank, thread, component, instance, attribution, ticks, elapsed, hz, read_uncertainty):
    key = (rank, thread, component, instance, attribution)
    row = db.execute("SELECT value FROM cpu_totals WHERE rank=? AND thread=? AND component=? AND instance=? AND attribution=?", key).fetchone()
    metric = decode(row[0]) if row else dict(scheduled_cpu_ticks=0, sampled_elapsed_ns=0, intervals=0, tick_hz=hz,
                                           quantization_uncertainty_ns=0, read_uncertainty_ns=0)
    metric["scheduled_cpu_ticks"] += ticks
    metric["sampled_elapsed_ns"] += elapsed
    metric["intervals"] += 1
    metric["quantization_uncertainty_ns"] += (2 * 10**9 + hz - 1) // hz
    metric["read_uncertainty_ns"] += read_uncertainty
    metric["attribution_is_estimate"] = attribution == "component"
    metric["scheduled_cpu_ns"] = metric["scheduled_cpu_ticks"] * 10**9 // hz
    metric["scheduled_cpu_seconds"] = metric["scheduled_cpu_ticks"] / hz
    db.execute("INSERT OR REPLACE INTO cpu_totals VALUES (?,?,?,?,?,?)", (*key, dump(metric)))


def prepare_cpu(capture):
    db = capture.db
    db.executescript("""
        DROP TABLE IF EXISTS cpu_previous;
        DROP TABLE IF EXISTS cpu_contexts;
        DROP TABLE IF EXISTS cpu_deltas;
        DROP TABLE IF EXISTS cpu_totals;
        DROP TABLE IF EXISTS cpu_coverage;
        CREATE TABLE cpu_previous(rank INTEGER, thread INTEGER, value TEXT, PRIMARY KEY(rank,thread));
        CREATE TABLE cpu_contexts(rank INTEGER, thread INTEGER, component TEXT, instance INTEGER,
            flags INTEGER, begin_key TEXT, end_key TEXT);
        CREATE TABLE cpu_deltas(event_id INTEGER PRIMARY KEY, value TEXT);
        CREATE TABLE cpu_totals(rank INTEGER, thread INTEGER, component TEXT, instance INTEGER,
            attribution TEXT, value TEXT, PRIMARY KEY(rank,thread,component,instance,attribution));
        CREATE TABLE cpu_coverage(rank INTEGER, thread INTEGER, retained INTEGER, paired INTEGER, PRIMARY KEY(rank,thread));
    """)
    if db.execute("SELECT 1 FROM cpu_threads LIMIT 1").fetchone() is None:
        return
    for (value,) in db.execute("SELECT value FROM events"):
        r = decode(value)
        if r["kind"] == "span" and r["duration_ns"] is not None and not r["outside_window"]:
            component = "cpl" if not r["component_id"] and not (r["flags"] & (16 | 32)) else r["component"]
            db.execute("INSERT INTO cpu_contexts VALUES (?,?,?,?,?,?,?)",
                       (r["world_rank"], r["thread_id"], component, r["component_instance"], r["flags"],
                        time_key(r["timestamp_ns"]), time_key(r["timestamp_ns"] + r["duration_ns"])))
    db.execute("CREATE INDEX cpu_context_lookup ON cpu_contexts(rank,thread,begin_key,end_key)")
    for m in capture.manifests():
        rank = m["world_rank"]
        hz = m.get("cpu_sampling", {}).get("tick_hz", 0)
        if not hz:
            continue
        gpu_loss = any(m["statistics"].get(key, 0) for key in GPU_LOSS)
        loss = any(m["statistics"].get(key, 0) for key in LOSS + CPU_LOSS) or (not m["complete"] and not gpu_loss)
        loss |= db.execute("SELECT 1 FROM issues WHERE rank=? AND resource!='gpu' LIMIT 1", (rank,)).fetchone() is not None
        # Sample endpoints cannot justify attribution across hidden component switches.
        filtered = m["configuration"].get("components", "*") != "*"
        bounds = {}
        wanted = {m["configuration"]["step_start"], m["configuration"]["step_start"] + m["configuration"]["step_count"]}
        for (value,) in db.execute("SELECT value FROM events WHERE rank=?", (rank,)):
            r = decode(value)
            if r["kind"] == "step" and r["step"] in wanted:
                bounds[r["step"]] = r["timestamp_ns"]
        lower = bounds.get(m["configuration"]["step_start"]) if not m["configuration"]["capture_init"] else None
        upper = bounds.get(m["configuration"]["step_start"] + m["configuration"]["step_count"]) if not m["configuration"]["capture_final"] else None
        for event_id, value in db.execute("SELECT rowid,value FROM events WHERE rank=? ORDER BY sort_key,rowid", (rank,)):
            r = decode(value)
            if r["kind"] != "cpu_sample":
                continue
            thread = r["sample_thread_id"]
            db.execute("INSERT OR IGNORE INTO cpu_coverage VALUES (?,?,0,0)", (rank, thread))
            db.execute("UPDATE cpu_coverage SET retained=retained+1 WHERE rank=? AND thread=?", (rank, thread))
            previous = db.execute("SELECT value FROM cpu_previous WHERE rank=? AND thread=?", (rank, thread)).fetchone()
            db.execute("INSERT OR REPLACE INTO cpu_previous VALUES (?,?,?)", (rank, thread, dump(r)))
            if previous is None:
                continue
            p = decode(previous[0])
            require(r["read_start_ns"] >= p["read_end_ns"], "CPU observations overlap or go backwards")
            require(r["user_ticks"] >= p["user_ticks"] and r["system_ticks"] >= p["system_ticks"],
                    "CPU accounting decreased within one thread lifetime")
            if r["sampling_window"] != p["sampling_window"] or r["scan_id"] != p["scan_id"] + 1:
                continue
            begin, end = p["read_start_ns"], r["read_end_ns"]
            if (lower is not None and begin < lower) or (upper is not None and end > upper):
                continue  # No interpolation or proportional clipping of accounting.
            elapsed = end - p["read_end_ns"]
            if elapsed <= 0:
                continue
            ticks = r["user_ticks"] + r["system_ticks"] - p["user_ticks"] - p["system_ticks"]
            metadata = decode(db.execute("SELECT value FROM cpu_threads WHERE rank=? AND id=?", (rank, thread)).fetchone()[0])
            host = metadata["host_thread_id"]
            attribution, component, instance = "unknown", "unknown", 0
            reason = "no containing component context"
            if metadata["sampler"]:
                reason = "sampler overhead"
            elif host is None:
                reason = "unregistered process thread"
            elif loss or filtered:
                reason = "capture loss" if loss else "filtered component coverage"
            else:
                labels = set()
                containing = set()
                cover_start, cover_end = None, None
                trusted_start, trusted_end = None, None
                coupler = False
                uncertain = False
                for name, number, flags, start, stop in db.execute("""
                        SELECT component,instance,flags,begin_key,end_key FROM cpu_contexts
                        WHERE rank=? AND thread=? AND begin_key<? AND end_key>?""",
                        (rank, host, time_key(end), time_key(begin))):
                    if name != "unknown":
                        uncertain |= bool(flags & (8 | 16 | 32))
                    if name == "cpl":
                        coupler |= start <= time_key(begin) and stop >= time_key(end)
                        continue
                    if name == "unknown":
                        continue  # An enclosing driver scope is not component ownership.
                    labels.add((name, number))
                    if start <= time_key(begin) and stop >= time_key(end):
                        containing.add((name, number))
                        cover_start = start if cover_start is None else max(cover_start, start)
                        cover_end = stop if cover_end is None else min(cover_end, stop)
                        if not flags & (8 | 16 | 32):
                            trusted_start = start if trusted_start is None else min(trusted_start, start)
                            trusted_end = stop if trusted_end is None else max(trusted_end, stop)
                # Unknown GPTL ancestors do not override a known component
                # scope. Require them to enclose the outermost trustworthy
                # containing scopes: a nested unknown scope must not be
                # dismissed merely because it encloses a child timer.
                for flags, start, stop in db.execute("""
                        SELECT flags,begin_key,end_key FROM cpu_contexts
                        WHERE rank=? AND thread=? AND component='unknown'
                        AND begin_key<? AND end_key>?""",
                        (rank, host, time_key(end), time_key(begin))):
                    if flags & (8 | 16 | 32) and (trusted_start is None or
                            start > trusted_start or stop < trusted_end):
                        uncertain = True
                if len(labels) > 1:
                    attribution, reason = "mixed", "multiple component contexts"
                elif len(containing) == 1 and not uncertain:
                    component, instance = next(iter(containing))
                    attribution, reason = "component", "fully contained observed context"
                    # An enclosing driver scope is ancestry, while a coupler
                    # scope nested inside this context changes ownership.
                    for start, stop in db.execute("""
                            SELECT begin_key,end_key FROM cpu_contexts WHERE rank=? AND thread=?
                            AND component='cpl' AND begin_key<? AND end_key>?""",
                            (rank, host, time_key(end), time_key(begin))):
                        if start > cover_start or stop < cover_end:
                            component, instance, attribution, reason = "unknown", 0, "mixed", "nested driver context"
                            break
                elif not labels and coupler and not uncertain:
                    component, attribution, reason = "cpl", "component", "fully contained driver context"
            delta = dict(kind="cpu_interval", world_rank=rank, sample_thread_id=thread,
                         host_thread_id=host, sampler=metadata["sampler"], component=component,
                         component_instance=instance, attribution=attribution, reason=reason,
                         timestamp_ns=p["read_end_ns"], duration_ns=elapsed,
                         read_guard_start_ns=begin, read_guard_end_ns=end,
                         scheduled_cpu_ticks=ticks, tick_hz=hz, scheduled_cpu_ns=ticks * 10**9 // hz,
                         quantization_uncertainty_ns=(2 * 10**9 + hz - 1) // hz,
                         read_uncertainty_ns=(p["read_end_ns"] - p["read_start_ns"]) + (r["read_end_ns"] - r["read_start_ns"]),
                         last_cpu=r["last_cpu"], sampling_window=r["sampling_window"], scan_id=r["scan_id"])
            delta["average_scheduled_percent"] = ticks * 10**11 / (hz * elapsed)
            db.execute("INSERT INTO cpu_deltas VALUES (?,?)", (event_id, dump(delta)))
            db.execute("UPDATE cpu_coverage SET paired=paired+1 WHERE rank=? AND thread=?", (rank, thread))
            add_metric(db, rank, thread, component, instance, attribution, ticks, elapsed, hz, delta["read_uncertainty_ns"])
            if not metadata["sampler"]:
                add_metric(db, rank, 0, component, instance, attribution, ticks, elapsed, hz, delta["read_uncertainty_ns"])


def metric_rows(db, rank, thread):
    for component, instance, attribution, value in db.execute("""
            SELECT component,instance,attribution,value FROM cpu_totals
            WHERE rank=? AND thread=? ORDER BY component,instance,attribution""", (rank, thread)):
        metric = decode(value)
        metric.update(component=component, component_instance=instance, attribution=attribution)
        yield metric


def write_summary(capture, stream):
    prepare_cpu(capture)
    header = dict(schema="e3sm-cpu-summary", version=1, capture=capture.header(),
                  metric="scheduled CPU time between consecutive retained observations",
                  limitations=["Unseen short-lived threads and lifetime/window tails are unmeasured.",
                               "Accounting ticks and read bounds limit time resolution.",
                               "Sparse placement samples do not establish continuous per-core execution.",
                               "Mixed, filtered, or missing contexts remain unattributed."])
    stream.write(dump(header)[:-1] + ',"ranks":[')
    first_rank = True
    for m in capture.manifests():
        if not first_rank:
            stream.write(",")
        first_rank = False
        rank = m["world_rank"]
        metadata = dict(world_rank=rank, hostname=m["hostname"], selected=m["selected"],
                        complete=m["complete"], backend=m["backends"]["cpu_sampler"],
                        interval_ms=m["configuration"].get("cpu_sample_ms", 0),
                        sampling=m.get("cpu_sampling"), losses={key: m["statistics"].get(key, 0) for key in CPU_LOSS},
                        component_totals=list(metric_rows(capture.db, rank, 0)))
        stream.write(dump(metadata)[:-1] + ',"threads":[')
        first_thread = True
        for identifier, value in capture.db.execute("SELECT id,value FROM cpu_threads WHERE rank=? ORDER BY id", (rank,)):
            if not first_thread:
                stream.write(",")
            first_thread = False
            thread = decode(value)
            thread.pop("kind")
            thread["metrics"] = list(metric_rows(capture.db, rank, identifier))
            coverage = capture.db.execute("SELECT retained,paired FROM cpu_coverage WHERE rank=? AND thread=?", (rank, identifier)).fetchone()
            retained, paired = coverage if coverage else (0, 0)
            thread["retained_samples"] = retained
            thread["paired_intervals"] = paired
            thread["baseline_or_gap_samples"] = retained - paired
            thread["lifetime_tail_unmeasured"] = True
            stream.write(dump(thread))
        stream.write("]}")
    stream.write("]}\n")
