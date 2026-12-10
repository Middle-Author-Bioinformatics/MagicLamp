"""Live sample progress on stderr, including while an external tool is running."""
import math
import shutil
import sys
import threading
import time


def duration(seconds):
    seconds = max(0, int(seconds))
    hours, seconds = divmod(seconds, 3600)
    minutes, seconds = divmod(seconds, 60)
    return "{:02d}:{:02d}:{:02d}".format(hours, minutes, seconds)


class Progress:
    def __init__(self, name, total, enabled=True, stream=None, clock=None, interval=None):
        self.name, self.total, self.enabled = name, total, enabled
        self.stream = sys.stderr if stream is None else stream
        self.clock = time.monotonic if clock is None else clock
        self.terminal = bool(getattr(self.stream, "isatty", lambda: False)())
        self.interval = interval if interval is not None else (1 if self.terminal else 30)
        self.started = self.clock()
        self.completed = 0
        self.sample_started = None
        self.sample_seconds = 0
        self.sample_name = ""
        self.stage = "Preparing models"
        self.state = "running"
        self._width = 0
        self._lock = threading.Lock()
        self._stop = threading.Event()
        self._thread = None

    def start(self):
        self.render()
        if self.enabled:
            self._thread = threading.Thread(target=self._heartbeat, name="magiclamp-progress", daemon=True)
            self._thread.start()

    def _heartbeat(self):
        while not self._stop.wait(self.interval):
            self.render()

    def begin_sample(self, name):
        with self._lock:
            self.sample_name = "".join(c if c.isprintable() else "?" for c in name)
            self.sample_started = self.clock()
            self.stage = "Reading input"
        self.render()

    def set_stage(self, stage):
        with self._lock:
            self.stage = stage
        if self.terminal:
            self.render()

    def finish_sample(self):
        with self._lock:
            if self.sample_started is not None:
                self.sample_seconds += self.clock() - self.sample_started
                self.sample_started = None
            self.completed += 1
            self.stage = "Sample finished"
        self.render()

    def _line(self):
        now = self.clock()
        # 100% is reserved for a successfully saved result and run manifest.
        percent = 100 if self.state == "complete" else min(99.9, 100 * self.completed / self.total)
        if self.state == "complete":
            eta = "00:00:00"
        elif self.state == "failed":
            eta = "--"
        elif self.completed == self.total:
            eta = "finalizing"
        elif not self.completed:
            eta = "calculating"
        else:
            remaining = self.sample_seconds / self.completed * (self.total - self.completed)
            if self.sample_started is not None:
                remaining -= now - self.sample_started
            eta = "~" + duration(math.ceil(remaining)) if remaining > 0 else "re-estimating"
        return ("{} {:5.1f}% | {}/{} samples | elapsed {} | ETA {} | {}{}".format(
            self.name, percent, self.completed, self.total, duration(now - self.started), eta,
            self.stage, " | " + self.sample_name if self.sample_name else ""))

    def render(self, final=False):
        if not self.enabled:
            return
        with self._lock:
            line = self._line()
            try:
                if self.terminal:
                    width = max(1, shutil.get_terminal_size(fallback=(140, 24)).columns - 1)
                    if len(line) > width:
                        line = line[:max(0, width - 3)] + "." * min(3, width)
                    self._width = min(self._width, width)
                    self.stream.write("\r" + line + " " * max(0, self._width - len(line)) + ("\n" if final else ""))
                    self._width = len(line)
                else:
                    self.stream.write(line + "\n")
                self.stream.flush()
            except (OSError, UnicodeError):
                # An unavailable progress stream must not fail a scientific run.
                self.enabled = False

    def close(self, success):
        self._stop.set()
        if self._thread is not None:
            self._thread.join()
        with self._lock:
            self.state = "complete" if success else "failed"
            self.stage = "Complete" if success else "Failed during " + self.stage
        self.render(final=True)
