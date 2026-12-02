"""Tests for read-only persisted results display."""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
pytest.importorskip("PySide6")
from PySide6.QtWidgets import QApplication
from molecular_lab_ui.widgets.results_panel import ResultsPanel


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_results_panel_displays_units_and_provenance(tmp_path, app):
    summary_path = tmp_path / "execution-summary.json"
    summary_path.write_text(json.dumps({
        "format": "molecular-lab-execution-summary/v1",
        "job_id": "j1", "task": "scf", "backend": "qe",
        "backend_version": "7.x", "status": "succeeded", "converged": True,
        "total_energy": {"value": -3.5, "unit": "eV"},
        "forces": {"values": [[0, 0, 0]], "unit": "eV/angstrom"},
        "stress": {"values": None, "unit": "GPa"},
        "optimized_structure_file": None, "log_file": "calc.log",
        "settings_snapshot": {"exchange_correlation": "PBE",
                              "energy_cutoff": {"value": 400, "unit": "Ry"},
                              "kpoint_mesh": {"mesh": [2, 2, 2]},
                              "pseudopotentials": {"C": {}}},
        "input_structure_file": "structures/c.json",
        "message": "test fixture"
    }), encoding="utf-8")
    job = SimpleNamespace(
        name="SCF test", job_id="j1", task="scf", backend="qe",
        status=SimpleNamespace(value="succeeded"),
        output_files=(str(summary_path),), log_file="calc.log"
    )
    panel = ResultsPanel()
    assert panel.show_job(job)
    text = panel.details.toPlainText()
    assert "Total energy: -3.5 eV" in text
    assert "eV/angstrom" in text
    assert "Exchange-correlation: PBE" in text
    assert "does not independently validate scientific convergence" in text


def test_results_panel_rejects_unknown_summary_format(tmp_path, app):
    summary_path = tmp_path / "execution-summary.json"
    summary_path.write_text(json.dumps({"format": "unknown/v9"}), encoding="utf-8")
    job = SimpleNamespace(
        name="bad", job_id="j2", task="scf", backend="qe",
        status=SimpleNamespace(value="failed"),
        output_files=(str(summary_path),), log_file=""
    )
    panel = ResultsPanel()
    assert not panel.show_job(job)
    assert "Unsupported result-summary format" in panel.heading.text()
