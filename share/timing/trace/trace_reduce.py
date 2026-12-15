#!/usr/bin/env python3
"""Reduce an exported E3SM Chrome Trace Event timeline by world-rank stride."""

import argparse
import json
from pathlib import Path

from trace_merge import dump, integer, output_file, require


class JSONReader:
    """Read one JSON value at a time, retaining only a chunk or one event."""

    def __init__(self, stream):
        self.stream = stream
        self.buffer = ""
        self.position = 0
        self.eof = False
        self.decoder = json.JSONDecoder()

    def more(self):
        self.buffer = self.buffer[self.position:]
        self.position = 0
        chunk = self.stream.read(65536)
        self.buffer += chunk
        self.eof = not chunk

    def peek(self):
        while True:
            while self.position < len(self.buffer) and self.buffer[self.position] in " \t\r\n":
                self.position += 1
            if self.position < len(self.buffer):
                return self.buffer[self.position]
            if self.eof:
                return ""
            self.more()

    def token(self, expected):
        require(self.peek() == expected, f"expected {expected!r} in timeline JSON")
        self.position += 1

    def value(self):
        require(self.peek(), "unexpected end of timeline JSON")
        while True:
            try:
                value, end = self.decoder.raw_decode(self.buffer, self.position)
                # A number can continue in the next chunk.
                if end == len(self.buffer) and not self.eof:
                    self.more()
                    continue
                raw = self.buffer[self.position:end]
                self.position = end
                return value, raw
            except json.JSONDecodeError:
                if self.eof:
                    raise
                self.more()


def timeline_items(stream):
    """Yield top-level fields and individual events, preserving raw JSON numbers."""
    reader = JSONReader(stream)
    reader.token("{")
    keys = set()
    if reader.peek() != "}":
        while True:
            key, _ = reader.value()
            require(isinstance(key, str) and key not in keys, "invalid or duplicate timeline field")
            keys.add(key)
            reader.token(":")
            if key == "traceEvents":
                reader.token("[")
                yield "events_start", None, None
                if reader.peek() != "]":
                    while True:
                        event, raw = reader.value()
                        require(isinstance(event, dict), "traceEvents entries must be objects")
                        yield "event", event, raw
                        if reader.peek() != ",":
                            break
                        reader.token(",")
                reader.token("]")
                yield "events_end", None, None
            else:
                value, raw = reader.value()
                yield key, value, raw
            if reader.peek() != ",":
                break
            reader.token(",")
    reader.token("}")
    require(not reader.peek(), "unexpected data after timeline JSON")
    require("traceEvents" in keys, "expected an exported timeline with traceEvents")


def reduce_timeline(source, stream, stride):
    """Scan track identities, then copy retained events without rounding timestamps."""
    require(type(stride) is int and stride > 0, "rank stride must be a positive integer")
    hosts, tracks, devices = {}, {}, set()
    ranks = set()
    metadata = None
    with Path(source).open(encoding="utf-8") as input_stream:
        for key, value, _ in timeline_items(input_stream):
            if key == "metadata":
                metadata = value
            if key != "event" or value.get("ph") != "M":
                continue
            name = value.get("name")
            if name == "e3sm_rank_metadata":
                rank = integer(value["args"], "world_rank")
                hosts[value["pid"]] = rank
                ranks.add(rank)
            elif name == "e3sm_gpu_track":
                tracks[(value["pid"], value["tid"])] = integer(value["args"], "world_rank")
            elif name == "e3sm_gpu_device":
                devices.add(value["pid"])
    require(isinstance(metadata, dict) and metadata.get("schema") == "e3sm-resource-trace-merged",
            "expected a timeline produced by trace_export.py")
    require(ranks, "timeline has no E3SM rank metadata")
    kept = {rank for rank in ranks if rank == 0 or rank % stride == 0}
    kept_devices = {pid for (pid, _), rank in tracks.items() if rank in kept}

    def retain(event):
        args = event.get("args", {})
        rank = args.get("world_rank") if isinstance(args, dict) else None
        if rank is not None:
            return integer(args, "world_rank") in kept
        pid = event.get("pid")
        if pid in hosts:
            return hosts[pid] in kept
        track = (pid, event.get("tid"))
        if track in tracks:
            return tracks[track] in kept
        if pid in devices:
            return pid in kept_devices
        return True

    stream.write("{")
    first_field = True
    first_event = True
    with Path(source).open(encoding="utf-8") as input_stream:
        for key, value, raw in timeline_items(input_stream):
            if key == "event":
                if retain(value):
                    if not first_event:
                        stream.write(",\n")
                    stream.write(raw)
                    first_event = False
            elif key == "events_end":
                stream.write("]")
            else:
                if not first_field:
                    stream.write(",")
                first_field = False
                if key == "events_start":
                    stream.write('"traceEvents":[')
                else:
                    stream.write(dump(key) + ":")
                    if key == "metadata":
                        value["rank_reduction"] = dict(world_rank_stride=stride,
                                                       retained_world_ranks=sorted(kept),
                                                       source_world_ranks=len(ranks))
                        stream.write(dump(value))
                    else:
                        stream.write(raw)
    stream.write("}\n")


def positive_integer(value):
    try:
        result = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError("rank stride must be a positive integer")
    if result < 1:
        raise argparse.ArgumentTypeError("rank stride must be a positive integer")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="existing timeline JSON from trace_export.py")
    parser.add_argument("--rank-stride", type=positive_integer, required=True,
                        help="keep rank 0 and world ranks divisible by N (10 keeps 0,10,20,...)")
    parser.add_argument("-o", "--output", type=Path, required=True, help="new output file (never overwritten)")
    args = parser.parse_args()
    try:
        with output_file(args.output) as stream:
            reduce_timeline(args.input, stream, args.rank_stride)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()
