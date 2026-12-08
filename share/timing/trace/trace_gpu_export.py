"""Disk-backed viewer lanes for shared GPU devices and process-local queues."""

from trace_merge import decode
from trace_cpu_analysis import time_key


def prepare_gpu_tracks(capture):
    db = capture.db
    db.executescript("""
        DROP TABLE IF EXISTS viewer_gpu_devices;
        DROP TABLE IF EXISTS viewer_gpu_tracks;
        DROP TABLE IF EXISTS viewer_gpu_assignments;
        CREATE TABLE viewer_gpu_devices(identity TEXT PRIMARY KEY, pid INTEGER);
        CREATE TABLE viewer_gpu_tracks(device TEXT, rank INTEGER, uuid TEXT, queue TEXT,
            lane INTEGER, tid INTEGER, end_key TEXT, PRIMARY KEY(device,rank,uuid,queue,lane));
        CREATE TABLE viewer_gpu_assignments(event_id INTEGER PRIMARY KEY, pid INTEGER, tid INTEGER);
    """)
    if db.execute("SELECT 1 FROM gpu_devices LIMIT 1").fetchone() is None:
        return
    pid = db.execute("SELECT coalesce(max(rank),0)+2 FROM manifests").fetchone()[0]
    for (identity,) in db.execute("SELECT identity FROM gpu_devices ORDER BY identity"):
        db.execute("INSERT INTO viewer_gpu_devices VALUES (?,?)", (identity, pid))
        pid += 1
    next_tid = 1
    for event_id, value in db.execute("SELECT rowid,value FROM events ORDER BY sort_key,rank,rowid"):
        r = decode(value)
        if r["kind"] != "gpu_activity":
            continue
        group = (r["gpu_device"], r["world_rank"], r["device_uuid"], r["queue_domain"] + ":" + r["queue_id"])
        begin, end = time_key(r["timestamp_ns"]), time_key(r["end_ns"])
        row = db.execute("""SELECT lane,tid FROM viewer_gpu_tracks
                            WHERE device=? AND rank=? AND uuid=? AND queue=? AND end_key<=?
                            ORDER BY lane LIMIT 1""", (*group, begin)).fetchone()
        if row is None:
            lane = db.execute("SELECT count(*)+1 FROM viewer_gpu_tracks WHERE device=? AND rank=? AND uuid=? AND queue=?",
                              group).fetchone()[0]
            tid = next_tid
            next_tid += 1
            db.execute("INSERT INTO viewer_gpu_tracks VALUES (?,?,?,?,?,?,?)", (*group, lane, tid, end))
        else:
            lane, tid = row
            db.execute("UPDATE viewer_gpu_tracks SET end_key=? WHERE device=? AND rank=? AND uuid=? AND queue=? AND lane=?",
                       (end, *group, lane))
        pid = db.execute("SELECT pid FROM viewer_gpu_devices WHERE identity=?", (r["gpu_device"],)).fetchone()[0]
        db.execute("INSERT INTO viewer_gpu_assignments VALUES (?,?,?)", (event_id, pid, tid))


def gpu_track_metadata(capture, emit):
    for pid, value in capture.db.execute("""
            SELECT v.pid,d.value FROM viewer_gpu_devices v JOIN gpu_devices d ON d.identity=v.identity ORDER BY v.pid"""):
        metadata = decode(value)
        emit(dict(ph="M", name="process_name", pid=pid,
                  args=dict(name=f"Intel GPU / {metadata['hostname']} / {metadata['pci_address'] or metadata['device_uuid']}")))
        emit(dict(ph="M", name="e3sm_gpu_device", pid=pid, args=metadata))
    for device, rank, uuid, queue, lane, tid, pid in capture.db.execute("""
            SELECT t.device,t.rank,t.uuid,t.queue,t.lane,t.tid,d.pid
            FROM viewer_gpu_tracks t JOIN viewer_gpu_devices d ON d.identity=t.device ORDER BY d.pid,t.tid"""):
        emit(dict(ph="M", name="thread_name", pid=pid, tid=tid,
                  args=dict(name=f"Rank {rank} / device {uuid or 'unknown UUID'} / queue {queue} / lane {lane}")))
        emit(dict(ph="M", name="e3sm_gpu_track", pid=pid, tid=tid,
                  args=dict(device=device, world_rank=rank, reported_device_uuid=uuid, queue_id=queue.split(":", 1)[1],
                            queue_domain=queue.split(":", 1)[0],
                            lane=lane, track_kind="gpu-activity", queue_identity_scope="process-local")))
