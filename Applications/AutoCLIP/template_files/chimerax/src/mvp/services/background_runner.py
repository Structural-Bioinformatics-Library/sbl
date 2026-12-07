"""Run blocking work (SBL executables, post-analysis) outside the ChimeraX GUI thread."""

from __future__ import annotations
import threading
from typing import Any, Callable

from Qt import QtCore

QObject = QtCore.QObject
Signal = QtCore.Signal


class BackgroundRunner(QObject):
    """Runs one job at a time in a daemon thread and reports back in the GUI thread.

    ``finished`` is emitted with ``(tag, result, error)``: the job's return value, or the
    exception it raised. The signal is queued to the thread of this object (the GUI thread),
    so slots connected to it may update widgets and the ChimeraX session.
    """

    finished = Signal(object, object, object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._thread: threading.Thread | None = None

    @property
    def busy(self) -> bool:
        return self._thread is not None and self._thread.is_alive()

    def start(self, tag: Any, job: Callable[[], Any]) -> bool:
        """Start job() unless a job is already running; returns whether it started."""
        if self.busy:
            return False

        def work():
            try:
                result, error = job(), None
            except Exception as e:  # reported to the GUI thread
                result, error = None, e
            self.finished.emit(tag, result, error)

        self._thread = threading.Thread(target=work, name='sbl-plugin-run', daemon=True)
        self._thread.start()
        return True

    def wait(self, timeout: float | None = None) -> None:
        """Wait for the running job (used by tests and when the tool closes)."""
        if self._thread is not None:
            self._thread.join(timeout)
