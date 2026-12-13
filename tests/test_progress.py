"""Tests for the library progress protocol (cellmetpro.core.progress)."""

from __future__ import annotations

import dataclasses
from collections import defaultdict

import pandas as pd
import pytest

from cellmetpro.core.compass import CompassConfig, CompassScorer, run_compass
from cellmetpro.core.progress import (
    STEP_CELLS,
    STEP_EXCHANGE,
    STEP_MAX_FLUXES,
    ProgressEvent,
    RichProgress,
    null_progress,
)


@pytest.fixture
def expr():
    return pd.DataFrame(
        {"c1": [3.0, 7.0, 1.0, 15.0], "c2": [0.0, 31.0, 31.0, 0.0], "c3": [1.0] * 4},
        index=["GENE1", "GENE2", "GENE3", "GENE4"],
    )


def by_step(events: list[ProgressEvent]) -> dict[str, list[ProgressEvent]]:
    grouped: dict[str, list[ProgressEvent]] = defaultdict(list)
    for event in events:
        grouped[event.step].append(event)
    return grouped


def assert_complete_runs(events: list[ProgressEvent]) -> None:
    """Each run of a step increases strictly and ends at done == total."""
    runs: list[list[ProgressEvent]] = []
    for event in events:
        if not runs or event.step != runs[-1][-1].step or event.done == 1:
            runs.append([])
        runs[-1].append(event)
    for run in runs:
        dones = [e.done for e in run]
        assert dones == sorted(set(dones)), dones
        assert run[-1].done == run[-1].total


class TestProgressEvent:
    def test_frozen(self):
        event = ProgressEvent("cells", 1, 2)
        with pytest.raises(dataclasses.FrozenInstanceError):
            event.done = 2  # type: ignore[misc]

    def test_fraction(self):
        assert ProgressEvent("cells", 1, 4).fraction == 0.25
        assert ProgressEvent("cells", 0, 0).fraction == 1.0


class TestCompassEmitsProgress:
    def test_sequential_steps_and_order(self, simple_model, expr):
        events: list[ProgressEvent] = []
        CompassScorer(
            simple_model, expr, CompassConfig(), progress=events.append
        ).optimize_reactions()

        steps = by_step(events)
        assert set(steps) == {STEP_MAX_FLUXES, STEP_CELLS}
        assert [e.done for e in steps[STEP_CELLS]] == [1, 2, 3]
        assert events[-1] == ProgressEvent(STEP_CELLS, 3, 3)
        # max fluxes come first: they are needed before any cell is scored
        assert events[0].step == STEP_MAX_FLUXES
        assert_complete_runs(events)

    def test_parallel_reports_in_parent(self, simple_model, expr):
        events: list[ProgressEvent] = []
        CompassScorer(
            simple_model,
            expr,
            CompassConfig(n_processes=2),
            progress=events.append,  # a bound method of a local list: not
        ).optimize_reactions()  # usable in workers, so it must stay here
        cells = by_step(events)[STEP_CELLS]
        assert cells[-1] == ProgressEvent(STEP_CELLS, 3, 3)
        assert_complete_runs(events)

    def test_exchange_is_its_own_step(self, simple_model, expr):
        events: list[ProgressEvent] = []
        run_compass(simple_model, expr, compute_exchange=True, progress=events.append)
        steps = by_step(events)
        assert STEP_EXCHANGE in steps
        assert steps[STEP_EXCHANGE][-1].done == 3
        assert_complete_runs(events)

    def test_callback_errors_propagate(self, simple_model, expr):
        def broken(event: ProgressEvent) -> None:
            raise RuntimeError("stop")

        scorer = CompassScorer(simple_model, expr, progress=broken)
        with pytest.raises(RuntimeError, match="stop"):
            scorer.optimize_reactions()

    def test_default_without_display_is_silent(self, simple_model, expr):
        scorer = CompassScorer(simple_model, expr, CompassConfig(show_progress=False))
        assert scorer._progress is null_progress
        scorer.optimize_reactions()

    def test_show_progress_uses_rich_and_closes_it(self, simple_model, expr):
        scorer = CompassScorer(simple_model, expr, CompassConfig(show_progress=True))
        assert isinstance(scorer._progress, RichProgress)
        scorer.optimize_reactions()
        assert scorer._progress._progress is None  # display stopped

    def test_caller_callback_is_not_closed(self, simple_model, expr):
        class Recorder:
            closed = False

            def __call__(self, event: ProgressEvent) -> None:
                pass

            def close(self) -> None:
                self.closed = True

        recorder = Recorder()
        CompassScorer(simple_model, expr, progress=recorder).optimize_reactions()
        assert not recorder.closed


class TestRichProgress:
    def test_restarts_on_new_run_and_closes(self):
        bar = RichProgress()
        bar(ProgressEvent("max_fluxes", 1, 2))
        assert bar._step == "max_fluxes"
        bar(ProgressEvent("max_fluxes", 2, 2))
        assert bar._progress is None  # finished step closes its bar
        bar(ProgressEvent("cells", 1, 3))
        bar(ProgressEvent("cells", 1, 3))  # done going back down: new run
        assert bar._done == 1
        bar.close()
        bar.close()  # idempotent
        assert bar._progress is None

    def test_display_errors_are_swallowed(self, monkeypatch):
        bar = RichProgress()

        def fail(event: ProgressEvent) -> None:
            raise RuntimeError("terminal gone")

        monkeypatch.setattr(bar, "_update", fail)
        bar(ProgressEvent("cells", 1, 1))  # no exception
