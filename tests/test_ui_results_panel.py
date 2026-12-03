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


def test_results_panel_renders_persisted_dos_artifact(tmp_path, app):
    from molecular_lab.calculations.result_artifacts import write_electronic_structure_artifact
    from molecular_lab.materials.electronic_structure import (
        DensityOfStatesChannel, DensityOfStatesData,
    )
    summary_path = tmp_path / "execution-summary.json"
    summary_path.write_text(json.dumps({
        "format": "molecular-lab-execution-summary/v1",
        "task": "dos", "backend": "qe", "status": "succeeded",
        "total_energy": {"value": None, "unit": "eV"},
        "forces": {"values": [], "unit": "eV/angstrom"},
        "stress": {"values": None, "unit": "GPa"},
        "settings_snapshot": {}, "input_structure_file": "input.json",
        "converged": True,
    }), encoding="utf-8")
    artifact = tmp_path / "dos.electronic-structure.json"
    write_electronic_structure_artifact(
        artifact,
        DensityOfStatesData(
            (-1.0, 0.0, 1.0),
            (DensityOfStatesChannel("total", (0.1, 0.3, 0.1)),),
            fermi_level_ev=0.0,
        ),
    )
    job = SimpleNamespace(
        name="DOS fixture", job_id="j3", task="dos", backend="qe",
        status=SimpleNamespace(value="succeeded"),
        output_files=(str(summary_path), str(artifact)), log_file="",
    )
    panel = ResultsPanel()
    assert panel.show_job(job, tmp_path)
    assert "DOS ·" in panel.plot_status.text()
    assert panel.tabs.currentIndex() == 1


def test_results_panel_compares_persisted_jobs_and_only_deltas_matching_setup(tmp_path, app):
    summaries=[]
    jobs=[]
    settings={
        "exchange_correlation":"PBE",
        "energy_cutoff":{"value":40,"unit":"Ry"},
        "kpoint_mesh":{"mesh":[4,4,4]},
    }
    for index,energy in enumerate((-10.0,-9.9),1):
        path=tmp_path/f"job-{index}"/"execution-summary.json"
        path.parent.mkdir()
        path.write_text(json.dumps({
            "format":"molecular-lab-execution-summary/v1",
            "job_id":f"j{index}","task":"scf","backend":"qe",
            "status":"succeeded","converged":True,
            "total_energy":{"value":energy,"unit":"eV"},
            "settings_snapshot":settings,
            "input_structure_file":"structures/si.json",
            "optimized_structure_file":None,
        }),encoding="utf-8")
        summaries.append(path)
        jobs.append(SimpleNamespace(
            name=f"Si SCF {index}",job_id=f"j{index}",task="scf",backend="qe",
            status=SimpleNamespace(value="succeeded"),output_files=(str(path),),
        ))
    panel=ResultsPanel()
    assert panel.compare_jobs(jobs,tmp_path)
    report=panel.comparison.toPlainText()
    assert "Si SCF 1" in report and "Si SCF 2" in report
    assert "Energy range within matching recorded setup: 0.1 eV" in report
    assert panel.tabs.currentIndex()==2



def test_results_plot_supports_zoom_pan_and_reset(app):
    panel = ResultsPanel()
    svg = b'<svg xmlns="http://www.w3.org/2000/svg" width="400" height="200"><rect x="10" y="10" width="380" height="180" fill="none" stroke="black"/></svg>'
    assert panel.plot.load(svg)
    initial_scale = panel.plot.transform().m11()
    panel.plot.zoom_in()
    assert panel.plot.transform().m11() > initial_scale
    panel.plot.zoom_out()
    assert panel.plot.transform().m11() == pytest.approx(initial_scale)
    panel.plot.reset_view()
    assert panel.plot.dragMode().name == "ScrollHandDrag"
    assert panel.zoom_in_button.text() == "Zoom In"
    assert panel.zoom_out_button.text() == "Zoom Out"
    assert panel.reset_plot_button.text() == "Reset View"
    panel.plot.load(b"")
    assert panel.plot.scene().items() == []
