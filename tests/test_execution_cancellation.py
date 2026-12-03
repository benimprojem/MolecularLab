"""Cancellation behavior for external QE solver processes."""
import sys
import threading

from molecular_lab.calculations.execution import _run_solver_process


def test_solver_process_tree_stops_when_cancel_event_is_set(tmp_path):
    cancel = threading.Event()
    timer = threading.Timer(0.25, cancel.set)
    timer.start()
    try:
        completed, was_cancelled = _run_solver_process(
            [sys.executable, "-c", "import time; time.sleep(30)"],
            cwd=tmp_path,
            input_text="",
            timeout_seconds=10,
            cancel_event=cancel,
        )
    finally:
        timer.cancel()

    assert was_cancelled is True
    assert completed.returncode != 0
