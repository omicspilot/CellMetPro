"""Progress reporting protocol for long-running library operations.

The library announces progress as :class:`ProgressEvent` objects passed to a
callback; it never decides where progress goes. Callers plug in what they
need: the CLI shows ``rich`` bars (:class:`RichProgress`), the app writes to
its database, tests collect events in a list::

    events = []
    CompassScorer(model, expression, progress=events.append).score()

Contract
--------
- Events of one step have ``done`` increasing from 1 to ``total``; a step can
  run again later (e.g. ``"max_fluxes"`` for reactions, then for exchanges),
  in which case ``done`` restarts.
- Callbacks run in the calling process only (never in worker processes), so
  they need not be picklable or process-safe.
- Exceptions raised by a callback propagate and stop the operation. The
  built-in adapters catch and log their own errors instead, so a broken
  display never aborts a long run.
- The library does not throttle: consumers that write somewhere expensive
  (a database) should rate-limit themselves.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from rich.progress import Progress, TaskID

logger = logging.getLogger(__name__)

#: Step names emitted by COMPASS (stable: consumers may store or map them).
STEP_MAX_FLUXES = "max_fluxes"
STEP_CELLS = "cells"
STEP_EXCHANGE = "exchange"

STEP_LABELS = {
    STEP_MAX_FLUXES: "Computing max fluxes",
    STEP_CELLS: "Scoring reactions",
    STEP_EXCHANGE: "Scoring uptake / secretion",
}


@dataclass(frozen=True)
class ProgressEvent:
    """One progress update.

    Attributes
    ----------
    step : str
        Stable machine name of the operation (see ``STEP_*`` constants).
    done : int
        Units completed so far in this step (1..total).
    total : int
        Units in this step.
    """

    step: str
    done: int
    total: int

    @property
    def fraction(self) -> float:
        """Completed fraction in [0, 1] (1 for an empty step)."""
        return self.done / self.total if self.total else 1.0


ProgressCallback = Callable[[ProgressEvent], None]


def null_progress(event: ProgressEvent) -> None:
    """Ignore progress (default when no display is wanted)."""


class RichProgress:
    """Show one transient ``rich`` progress bar per step in the terminal.

    A bar starts when a step begins (new step name, or ``done`` going back
    down) and stops when ``done == total``. Call :meth:`close` when the
    operation ends, so an interrupted run does not leave the display open.
    """

    def __init__(self) -> None:
        self._progress: Progress | None = None
        self._task: TaskID | None = None
        self._step: str | None = None
        self._done = 0

    def __call__(self, event: ProgressEvent) -> None:
        try:
            self._update(event)
        except Exception as exc:  # a display error must not abort a long run
            logger.debug(f"Progress display failed: {exc}")

    def _update(self, event: ProgressEvent) -> None:
        if event.step != self._step or event.done < self._done:
            self.close()
            self._start(event)
        assert self._progress is not None and self._task is not None
        self._progress.update(self._task, completed=event.done)
        self._done = event.done
        if event.done >= event.total:
            self.close()

    def _start(self, event: ProgressEvent) -> None:
        from rich.progress import (
            BarColumn,
            Progress,
            SpinnerColumn,
            TaskProgressColumn,
            TextColumn,
        )

        self._progress = Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            BarColumn(),
            TaskProgressColumn(),
            transient=True,
        )
        label = STEP_LABELS.get(event.step, event.step)
        self._task = self._progress.add_task(f"{label}...", total=event.total)
        self._step = event.step
        self._done = 0
        self._progress.start()

    def close(self) -> None:
        """Stop the current bar, if any. Safe to call repeatedly."""
        progress, self._progress = self._progress, None
        self._task, self._step, self._done = None, None, 0
        if progress is not None:
            try:
                progress.stop()
            except Exception as exc:
                logger.debug(f"Progress display failed to stop: {exc}")


def close_progress(callback: Any) -> None:
    """Call ``callback.close()`` when the callback has one (e.g. RichProgress)."""
    close = getattr(callback, "close", None)
    if callable(close):
        close()
