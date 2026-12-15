"""Throttled terminal progress for offline trace processing."""

import shutil
import sys
import time


class Progress:
    def __init__(self, enabled=None, stream=None):
        self.stream = sys.stderr if stream is None else stream
        self.terminal = self.stream.isatty()
        self.enabled = self.terminal if enabled is None else enabled
        self.active = False
        self.live_line = False
        self.width = shutil.get_terminal_size().columns if self.enabled and self.terminal else 80
        self.previous_width = 0

    def start(self, label, total=None, unit=None):
        if not self.enabled:
            return
        self.close()
        self.label, self.total, self.completed = label, total, 0
        self.unit = unit
        self.detail = ""
        self.status = "working"
        self.started = time.monotonic()
        self.last_update = self.started
        self.active = True
        self.pulse(force=True)

    def advance(self, completed, detail=None):
        if not self.enabled or not self.active:
            return
        changed = detail is not None and detail != self.detail
        self.completed = completed
        if detail is not None:
            self.detail = detail
        self.pulse(force=changed)

    def pulse(self, force=False):
        """Also usable as a SQLite progress handler: always continue the query."""
        if not self.enabled or not self.active:
            return 0
        now = time.monotonic()
        if not force and now - self.last_update < 1.0:
            return 0
        self.last_update = now
        if self.total is None:
            state = f"[{self.status}]"
            if self.unit is not None:
                rate = self.completed / max(0.001, now - self.started)
                state += f" {self.completed:,} {self.unit}, {rate:.1f}/s"
        else:
            percent = 100 if self.total == 0 else self.completed * 100 // self.total
            filled = min(20, percent // 5)
            state = f"[{'#' * filled}{'-' * (20 - filled)}] {percent:3d}% {self.completed}/{self.total}"
        detail = f" / {self.detail}" if self.detail else ""
        caption = self.label + detail
        suffix = f": {state} ({now - self.started:.0f}s)"
        if self.terminal:
            available = max(4, self.width - len(suffix) - 1)
            if len(caption) > available:
                caption = caption[:available - 3] + "..."
            line = (caption + suffix)[:max(1, self.width - 1)]
            self.stream.write("\r" + line + " " * max(0, self.previous_width - len(line)))
            self.previous_width = len(line)
            self.live_line = True
        else:
            self.stream.write(caption + suffix + "\n")
        self.stream.flush()
        return 0

    def finish(self, label=None):
        if not self.enabled:
            return
        if label is not None:
            self.close()
            self.label, self.total, self.completed = label, None, 0
            self.unit = None
            self.detail = ""
            self.started = time.monotonic()
            self.active = True
        if self.active:
            self.status = "done"
            self.pulse(force=True)
            self.close()

    def close(self):
        if self.live_line:
            self.stream.write("\n")
            self.stream.flush()
            self.live_line = False
            self.previous_width = 0
        self.active = False
