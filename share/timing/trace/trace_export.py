#!/usr/bin/env python3
"""Export calibrated E3SM host timelines as Chrome Trace Event JSON."""

import sqlite3

from trace_merge import Capture, arguments, dump, output_file


def microseconds(nanoseconds):
    """Exact decimal JSON number: subtract origins before conversion to viewer units."""
    sign = "-" if nanoseconds < 0 else ""
    whole, fraction = divmod(abs(nanoseconds), 1000)
    return f"{sign}{whole}.{fraction:03d}"


def export(capture, stream):
    stream.write('{"displayTimeUnit":"ms","metadata":' + dump(capture.header()) + ',"traceEvents":[')
    first = True

    def emit(event, timestamp=None, duration=None):
        nonlocal first
        if not first:
            stream.write(",\n")
        first = False
        text = dump(event)
        if timestamp is not None:
            text = text[:-1] + ',"ts":' + microseconds(timestamp) + "}"
        if duration is not None:
            text = text[:-1] + ',"dur":' + microseconds(duration) + "}"
        stream.write(text)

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
    for r in capture.events():
        kind = r["kind"]
        event = {"pid": r["world_rank"] + 1, "tid": max(0, r["thread_id"]), "args": r}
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


def main():
    parser = arguments(__doc__, export=True)
    args = parser.parse_args()
    try:
        with Capture(args.directory, args.run_id, args.driver_instance, args.temp_dir) as capture:
            with output_file(args.output) as stream:
                export(capture, stream)
            capture.report()
    except (OSError, ValueError, sqlite3.Error) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()
