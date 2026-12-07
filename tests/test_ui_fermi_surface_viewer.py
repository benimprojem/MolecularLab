"""Qt Fermi-surface viewer input and OpenGL widget smoke tests."""
import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
pytest.importorskip("PySide6")

from PySide6.QtWidgets import QApplication
from molecular_lab_ui.widgets.fermi_surface_viewer import FermiSurfaceView, FermiSurfacePanel


def test_fermi_mesh_load_and_widget_frame(tmp_path):
    app = QApplication.instance() or QApplication([])
    mesh = {
        "format": "molecular-lab-fermi-surface-mesh/v1",
        "reciprocal_lattice_vectors_inv_angstrom": [[1,0,0],[0,1,0],[0,0,1]],
        "bands": [{"band_index": 2, "triangles": [
            [[0,0,0],[1,0,0],[0,1,0]],
            [[0,0,0],[0,1,0],[0,0,1]],
        ]}],
    }
    path = tmp_path / "surface.json"
    path.write_text(json.dumps(mesh), encoding="utf-8")
    view = FermiSurfaceView()
    view.resize(480, 360)
    assert view.load_mesh(path) == 2
    view.show()
    app.processEvents()
    assert view.isValid(), "Fermi surface widget did not create an OpenGL context"
    assert not view.grab().isNull(), "Fermi surface widget did not paint a frame"
    view.clear_mesh()
    assert view.triangle_count == 0
    view.close()


def test_fermi_mesh_rejects_wrong_schema(tmp_path):
    app = QApplication.instance() or QApplication([])
    path = tmp_path / "bad.json"
    path.write_text(json.dumps({"format": "wrong"}), encoding="utf-8")
    view = FermiSurfaceView()
    with pytest.raises(ValueError, match="Unsupported"):
        view.load_mesh(path)
    panel = FermiSurfacePanel()
    assert panel.view.triangle_count == 0
    panel.close()
    view.close()
