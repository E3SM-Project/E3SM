#!/usr/bin/env python3
"""Export calibrated E3SM host timelines as Chrome Trace Event JSON."""

import sqlite3

from trace_merge import Capture, arguments, decode, dump, output_file
from trace_cpu_analysis import prepare_cpu
from trace_gpu_export import prepare_gpu_tracks, gpu_track_metadata
from trace_progress import Progress


def microseconds(nanoseconds):
    """Exact decimal JSON number: subtract origins before conversion to viewer units."""
    sign = "-" if nanoseconds < 0 else ""
    whole, fraction = divmod(abs(nanoseconds), 1000)
    return f"{sign}{whole}.{fraction:03d}"


def prepare_tracks(capture):
    """Find crossing intervals with an indexed, disk-backed sweep per thread.

    Only affected GPTL timer groups move. Their invocations use stable timer
    lanes; a second lane handles overlapping invocations with the same name.
    All identities in the normalized records remain unchanged.
    """
    db = capture.db
    progress = capture.progress
    if progress:
        progress.start("Indexing host intervals")
    db.executescript("""
        DROP TABLE IF EXISTS viewer_intervals;
        DROP TABLE IF EXISTS viewer_active;
        DROP TABLE IF EXISTS viewer_groups;
        DROP TABLE IF EXISTS viewer_tracks;
        DROP TABLE IF EXISTS viewer_assignments;
        CREATE TABLE viewer_intervals(event_id INTEGER PRIMARY KEY, rank INTEGER,
            thread INTEGER, name_id INTEGER, name TEXT, region TEXT, begin_key TEXT, end_key TEXT);
        CREATE TABLE viewer_active(event_id INTEGER PRIMARY KEY, name_id INTEGER,
            name TEXT, region TEXT, begin_key TEXT, end_key TEXT);
        CREATE INDEX viewer_active_end ON viewer_active(end_key);
        CREATE TABLE viewer_groups(rank INTEGER, thread INTEGER, name_id INTEGER,
            PRIMARY KEY(rank,thread,name_id));
        CREATE TABLE viewer_tracks(rank INTEGER, thread INTEGER, name_id INTEGER,
            lane INTEGER, tid INTEGER UNIQUE, name TEXT, end_key TEXT,
            PRIMARY KEY(rank,thread,name_id,lane));
        CREATE TABLE viewer_assignments(event_id INTEGER PRIMARY KEY, tid INTEGER, end_key TEXT);
    """)
    for event_id, begin_key, value in db.execute("SELECT rowid,sort_key,value FROM events"):
        r = decode(value)
        if r["kind"] == "span" and r["duration_ns"] is not None:
            # Match the exact integer ordering used by the normalized event spool.
            end_key = f"{r['timestamp_ns'] + r['duration_ns'] + 10**30:031d}"
            db.execute("INSERT INTO viewer_intervals VALUES (?,?,?,?,?,?,?,?)",
                       (event_id, r["world_rank"], r["thread_id"], r["name_id"], r["name"],
                        r["region_kind"], begin_key, end_key))
    db.execute("CREATE INDEX viewer_interval_order ON viewer_intervals(rank,thread,begin_key,end_key)")
    if progress:
        progress.start("Checking host interval crossings")
    current_thread = None
    for event_id, rank, thread, name_id, name, region, begin, end in db.execute(
            "SELECT * FROM viewer_intervals ORDER BY rank,thread,begin_key,end_key DESC,event_id"):
        if (rank, thread) != current_thread:
            db.execute("DELETE FROM viewer_active")
            current_thread = rank, thread
        db.execute("DELETE FROM viewer_active WHERE end_key<=?", (begin,))
        if end == begin:
            continue  # Empty intersections do not cross any interval.
        crossing = "begin_key<? AND end_key<?"
        if db.execute(f"SELECT 1 FROM viewer_active WHERE {crossing} LIMIT 1", (begin, end)).fetchone():
            if region == "gptl":
                db.execute("INSERT OR IGNORE INTO viewer_groups VALUES (?,?,?)", (rank, thread, name_id))
            db.execute(f"""INSERT OR IGNORE INTO viewer_groups
                           SELECT ?,?,name_id FROM viewer_active
                           WHERE {crossing} AND region='gptl'""", (rank, thread, begin, end))
        db.execute("INSERT INTO viewer_active VALUES (?,?,?,?,?,?)",
                   (event_id, name_id, name, region, begin, end))
    if progress:
        progress.start("Assigning host tracks")
    next_tid = db.execute("SELECT coalesce(max(id),0)+1 FROM host_threads").fetchone()[0]
    for event_id, rank, thread, name_id, name, region, begin, end in db.execute(
            "SELECT * FROM viewer_intervals ORDER BY rank,thread,begin_key,end_key DESC,event_id"):
        tid = thread
        if region == "gptl" and db.execute(
                "SELECT 1 FROM viewer_groups WHERE rank=? AND thread=? AND name_id=?",
                (rank, thread, name_id)).fetchone():
            group = (rank, thread, name_id)
            # Zero-duration intervals can share a busy lane without overlapping it.
            availability = "" if begin == end else " AND end_key<=?"
            parameters = group if begin == end else (*group, begin)
            track = db.execute("SELECT lane,tid FROM viewer_tracks WHERE rank=? AND thread=? AND name_id=?"
                               + availability + " ORDER BY lane LIMIT 1", parameters).fetchone()
            if track is None:
                lane = db.execute("SELECT count(*)+1 FROM viewer_tracks WHERE rank=? AND thread=? AND name_id=?",
                                  group).fetchone()[0]
                tid = next_tid
                next_tid += 1
                db.execute("INSERT INTO viewer_tracks VALUES (?,?,?,?,?,?,?)",
                           (*group, lane, tid, name, end))
            else:
                lane, tid = track
                if begin != end:
                    db.execute("UPDATE viewer_tracks SET end_key=? WHERE rank=? AND thread=? AND name_id=? AND lane=?",
                               (end, *group, lane))
        db.execute("INSERT INTO viewer_assignments VALUES (?,?,?)", (event_id, tid, end))


def export(capture, stream):
    progress = capture.progress
    prepare_tracks(capture)
    if progress:
        progress.start("Preparing CPU accounting")
    prepare_cpu(capture)
    if progress:
        progress.start("Assigning GPU tracks")
    prepare_gpu_tracks(capture)
    if progress:
        progress.start("Preparing CPU tracks")
    capture.db.executescript("DROP TABLE IF EXISTS viewer_cpu_tracks; CREATE TABLE viewer_cpu_tracks(rank INTEGER,id INTEGER,tid INTEGER,PRIMARY KEY(rank,id));")
    next_cpu_tid = max(capture.db.execute("SELECT coalesce(max(id),0) FROM host_threads").fetchone()[0],
                       capture.db.execute("SELECT coalesce(max(tid),0) FROM viewer_tracks").fetchone()[0]) + 1
    for rank, identifier in capture.db.execute("SELECT rank,id FROM cpu_threads ORDER BY rank,id"):
        capture.db.execute("INSERT INTO viewer_cpu_tracks VALUES (?,?,?)", (rank, identifier, next_cpu_tid))
        next_cpu_tid += 1
    if progress:
        progress.start("Writing track metadata")
    stream.write('{"displayTimeUnit":"ms","metadata":' + dump(capture.header()) + ',"traceEvents":[')
    first = True
    emitted = 0

    def emit(event, timestamp=None, duration=None):
        nonlocal first, emitted
        if not first:
            stream.write(",\n")
        first = False
        text = dump(event)
        if timestamp is not None:
            text = text[:-1] + ',"ts":' + microseconds(timestamp) + "}"
        if duration is not None:
            text = text[:-1] + ',"dur":' + microseconds(duration) + "}"
        stream.write(text)
        if progress:
            emitted += 1
            if emitted % 1024 == 0:
                progress.pulse()

    for m in capture.manifests():
        pid = m["world_rank"] + 1
        emit({"ph": "M", "name": "process_name", "pid": pid,
              "args": {"name": f"Rank {m['world_rank']} / {m['hostname']} / driver {m['driver_instance']}"}})
        emit({"ph": "M", "name": "thread_name", "pid": pid, "tid": 0,
              "args": {"name": "Capture quality and clock"}})
        emit({"ph": "M", "name": "e3sm_rank_metadata", "pid": pid, "args": m})
    # Host tracks preserve collector thread identity. No dependency on OS IDs
    # being unique across ranks, or GPTL IDs matching collector IDs.
    for rank, thread, os_id in capture.db.execute("SELECT rank,id,os_id FROM host_threads ORDER BY rank,id"):
        emit({"ph": "M", "name": "thread_name", "pid": rank + 1, "tid": thread,
              "args": {"name": f"Host thread {thread} (OS {os_id})"}})
    for rank, thread, value in capture.db.execute("SELECT rank,id,value FROM host_threads ORDER BY rank,id"):
        metadata = decode(value)
        metadata.update(kind="thread_metadata", world_rank=rank)
        emit({"ph": "M", "name": "e3sm_thread_metadata", "pid": rank + 1, "tid": thread,
              "args": metadata})
    for rank, thread, name_id, lane, tid, name, os_id in capture.db.execute("""
            SELECT t.rank,t.thread,t.name_id,t.lane,t.tid,t.name,h.os_id
            FROM viewer_tracks t JOIN host_threads h ON h.rank=t.rank AND h.id=t.thread ORDER BY t.tid"""):
        emit({"ph": "M", "name": "thread_name", "pid": rank + 1, "tid": tid,
              "args": {"name": f"Host thread {thread} / GPTL {name} / lane {lane}"}})
        emit({"ph": "M", "name": "e3sm_gptl_track", "pid": rank + 1, "tid": tid,
              "args": {"host_thread_id": thread, "os_thread_id": os_id, "name_id": name_id,
                       "name": name, "lane": lane, "track_kind": "gptl-timer",
                       "reason": "crossing intervals"}})
    for rank, identifier, tid, value in capture.db.execute("""
            SELECT t.rank,t.id,t.tid,c.value FROM viewer_cpu_tracks t
            JOIN cpu_threads c ON c.rank=t.rank AND c.id=t.id ORDER BY t.tid"""):
        metadata = decode(value)
        label = f"CPU accounting / OS {metadata['os_thread_id']} / lifetime {identifier}"
        if metadata["sampler"]:
            label += " / sampler overhead"
        emit({"ph": "M", "name": "thread_name", "pid": rank + 1, "tid": tid, "args": {"name": label}})
        emit({"ph": "M", "name": "e3sm_cpu_track", "pid": rank + 1, "tid": tid, "args": metadata})
    # Longer intervals with the same start time precede their contained spans.
    gpu_track_metadata(capture, emit)
    if progress:
        progress.start("Writing timeline records", total=capture.event_count)
    for index, (event_id, value, tid) in enumerate(capture.db.execute("""
            SELECT e.rowid,e.value,a.tid FROM events e LEFT JOIN viewer_assignments a ON a.event_id=e.rowid
            ORDER BY e.sort_key,e.rank,e.thread,a.end_key DESC,e.rowid"""), 1):
        if progress and index % 1024 == 0:
            progress.advance(index - 1)
        r = decode(value)
        kind = r["kind"]
        if kind == "gpu_activity":
            pid, gpu_tid = capture.db.execute("SELECT pid,tid FROM viewer_gpu_assignments WHERE event_id=?",
                                             (event_id,)).fetchone()
            emit(dict(ph="X", name=r["name"], cat=f"e3sm-gpu,{r['component']},{r['activity']}",
                      pid=pid, tid=gpu_tid, args=r), r["timestamp_ns"], r["duration_ns"])
            continue
        if kind == "cpu_sample":
            tid = capture.db.execute("SELECT tid FROM viewer_cpu_tracks WHERE rank=? AND id=?",
                                     (r["world_rank"], r["sample_thread_id"])).fetchone()[0]
            delta = capture.db.execute("SELECT value FROM cpu_deltas WHERE event_id=?", (event_id,)).fetchone()
            if delta:
                interval = decode(delta[0])
                emit({"ph": "C", "name": f"Scheduled CPU % / lifetime {r['sample_thread_id']}",
                      "pid": r["world_rank"] + 1, "tid": tid, "id": tid,
                      "args": {"scheduled_percent": interval["average_scheduled_percent"]}}, r["timestamp_ns"])
                emit({"ph": "i", "s": "t", "name": "CPU accounting interval", "cat": "e3sm-cpu",
                      "pid": r["world_rank"] + 1, "tid": tid, "args": interval}, r["timestamp_ns"])
            else:
                emit({"ph": "i", "s": "t", "name": "CPU baseline or accounting gap", "cat": "e3sm-cpu",
                      "pid": r["world_rank"] + 1, "tid": tid, "args": r}, r["timestamp_ns"])
            continue
        event = {"pid": r["world_rank"] + 1,
                 "tid": max(0, r["thread_id"]) if tid is None else tid, "args": r}
        if kind == "span" and r["duration_ns"] is not None:
            event.update(ph="X", name=r["name"], cat=f"{r['component']},{r['region_kind']}")
            emit(event, r["timestamp_ns"], r["duration_ns"])
        else:
            name = r.get("name") or r.get("message") or (
                f"Step {r['step']}" if kind == "step" else
                {"clock": "Clock calibration", "capture_start": "Capture start",
                 "capture_end": "Capture end"}[kind])
            event.update(ph="i", s="t", name=name, cat="e3sm-quality" if kind in ("quality", "clock") else "e3sm")
            emit(event, r["timestamp_ns"])
    stream.write("]}\n")
    if progress:
        progress.advance(capture.event_count)
        progress.finish()


def main():
    parser = arguments(__doc__, export=True)
    args = parser.parse_args()
    progress = Progress(args.progress)
    try:
        with Capture(args.directory, args.run_id, args.driver_instance, args.temp_dir,
                     progress=progress) as capture:
            with output_file(args.output) as stream:
                export(capture, stream)
                progress.start("Publishing timeline")
            progress.finish()
            # Keep quality warnings on their own lines.
            progress.close()
            capture.report()
        progress.finish("Export complete")
    except (OSError, ValueError, sqlite3.Error) as error:
        progress.close()
        parser.exit(2, f"error: {error}\n")
    finally:
        progress.close()


if __name__ == "__main__":
    main()
