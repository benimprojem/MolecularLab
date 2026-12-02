"""Headless Qt/OpenGL integration smoke test; skipped in core-only environments."""
from pathlib import Path
import sys
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
pytest.importorskip("PySide6")
pytest.importorskip("fastmolwidget")

from PySide6.QtWidgets import QApplication
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure
from molecular_lab_ui.widgets.structure_viewer import StructureViewer

def test_qt_structure_viewer_creates_and_renders_3d_widget():
    app = QApplication.instance() or QApplication([])
    structure = CrystalStructure(
        "ui-smoke",
        ((4.0,0.0,0.0),(0.0,4.0,0.0),(0.0,0.0,4.0)),
        (
            CrystalSite("C0","C",(0.0,0.0,0.0)),
            CrystalSite("C1","C",(0.0,0.5,0.5)),
            CrystalSite("C2","C",(0.5,0.0,0.5)),
            CrystalSite("C3","C",(0.5,0.5,0.0)),
        ),
    )
    viewer = StructureViewer()
    viewer.resize(800, 600)
    viewer.set_structure(structure)
    viewer.show()
    app.processEvents()
    assert viewer._render_widget is not None
    assert viewer.table.rowCount() == 4
    assert viewer._render_widget.isValid(), "OpenGL widget did not create a valid context"
    assert not viewer._render_widget.grab().isNull(), "3D widget did not produce a frame"
    viewer.close()
