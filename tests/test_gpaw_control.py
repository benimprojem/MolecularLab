"""Unit tests for GPAW safe-point cancellation primitives."""
from threading import Event

import pytest

from molecular_lab.calculations.gpaw_control import (
    GPAWCalculationCancelled,
    GPAWSafeStopController,
)


class FakeCalculator:
    def write(self, path, mode):
        assert mode == "all"
        with open(path, "w", encoding="utf-8") as stream:
            stream.write("restart checkpoint")


def test_safe_stop_does_nothing_without_cancel_request(tmp_path):
    event = Event()
    controller = GPAWSafeStopController(event, tmp_path / "restart.gpw")
    controller.check(FakeCalculator(), stage="post-scf")
    assert not (tmp_path / "restart.gpw").exists()


def test_safe_stop_checkpoints_before_raising(tmp_path):
    event = Event()
    event.set()
    path = tmp_path / "restart.gpw"
    controller = GPAWSafeStopController(event, path)

    with pytest.raises(GPAWCalculationCancelled, match="post-scf"):
        controller.check(FakeCalculator(), stage="post-scf")

    assert path.read_text(encoding="utf-8") == "restart checkpoint"


def test_checkpoint_failure_is_not_reported_as_safe_cancellation(tmp_path):
    event = Event()
    event.set()
    controller = GPAWSafeStopController(event, tmp_path / "restart.gpw")

    with pytest.raises(RuntimeError, match="does not expose write"):
        controller.check(object(), stage="optimizer-step")
