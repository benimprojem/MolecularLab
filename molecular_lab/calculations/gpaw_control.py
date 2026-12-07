"""Safe-point cancellation helpers for GPAW/ASE execution.

GPAW calculation calls are in-process and must not be force-killed. This module
provides the small, backend-independent control primitive used at explicit
safe points (after an SCF call or from an ASE optimizer observer).
"""
from __future__ import annotations

from pathlib import Path
from threading import Event
from typing import Any


class GPAWCalculationCancelled(RuntimeError):
    """Raised only at a caller-selected safe point after checkpointing."""


class GPAWSafeStopController:
    """Check cancellation and write a GPAW restart checkpoint before stopping.

    The controller deliberately does not interrupt a GPAW SCF iterator. Call
    :meth:`check` only when the calculator is outside an active GPAW operation,
    such as after `get_potential_energy` returns or from an optimizer observer
    between ionic steps.
    """

    def __init__(
        self,
        cancel_event: Event | None,
        checkpoint_path: str | Path,
    ) -> None:
        self.cancel_event = cancel_event
        self.checkpoint_path = Path(checkpoint_path)

    @property
    def requested(self) -> bool:
        return self.cancel_event is not None and self.cancel_event.is_set()

    def checkpoint(self, calculator: Any) -> Path:
        """Write a complete GPAW restart file and return its resolved path."""
        path = self.checkpoint_path.expanduser().resolve()
        path.parent.mkdir(parents=True, exist_ok=True)
        writer = getattr(calculator, "write", None)
        if not callable(writer):
            raise RuntimeError("GPAW calculator does not expose write() for checkpointing")
        writer(str(path), mode="all")
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"GPAW checkpoint was not created: {path}")
        return path

    def check(self, calculator: Any, *, stage: str) -> None:
        """Checkpoint and raise when cancellation was requested at a safe point."""
        if not self.requested:
            return
        path = self.checkpoint(calculator)
        raise GPAWCalculationCancelled(
            f"Cancellation requested at safe point '{stage}'; "
            f"restart checkpoint saved to {path}."
        )
