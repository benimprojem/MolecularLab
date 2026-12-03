"""Qt tests for the periodic element research browser."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
pytest.importorskip("PySide6")

from PySide6.QtWidgets import QApplication
from molecular_lab_ui.widgets.material_discovery import MaterialDiscoveryPanel
from molecular_lab.materials.catalog import MaterialCandidate, MaterialCatalog


def test_element_selector_always_retains_all_118_elements_and_unknowns():
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()

    assert panel.element_selector.count() == 118
    assert panel.element_results.rowCount() == 118

    og_index = panel.element_selector.findData("Og")
    assert og_index >= 0
    panel.element_selector.setCurrentIndex(og_index)
    assert "Oganesson (Og, atomic number 118)" in panel.element_facet_details.toPlainText()
    assert "molecular_bonding" not in panel.element_facet_details.toPlainText()
    assert "Unknown means not yet reviewed" in panel.element_facet_details.toPlainText()

    panel.facet_selector.setCurrentIndex(panel.facet_selector.findData("molecular_bonding"))
    panel.facet_status_selector.setCurrentIndex(
        panel.facet_status_selector.findData("supported")
    )
    assert panel.element_results.rowCount() == 12
    assert panel.element_selector.count() == 118
    panel.close()


def test_unknown_facet_filter_is_available_without_claiming_negative_chemistry():
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()
    panel.facet_selector.setCurrentIndex(
        panel.facet_selector.findData("coordination_complex_chemistry")
    )
    panel.facet_status_selector.setCurrentIndex(
        panel.facet_status_selector.findData("unknown")
    )
    assert panel.element_results.rowCount() == 118
    assert panel.element_selector.count() == 118
    panel.close()



def test_element_facet_details_expose_clickable_source_citations():
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()
    si_index = panel.element_selector.findData("Si")
    panel.element_selector.setCurrentIndex(si_index)
    rendered = panel.element_facet_details.toHtml()
    assert "NIST Chemistry WebBook" in rendered
    assert "https://webbook.nist.gov/cgi/cbook.cgi?ID=C7803625" in rendered
    assert "https://it.iucr.org/Ia/bz5005/" in rendered
    panel.close()



def test_compound_crystal_facet_filter_does_not_remove_elements_from_selector():
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()
    panel.facet_selector.setCurrentIndex(
        panel.facet_selector.findData("compound_crystal_roles")
    )
    panel.facet_status_selector.setCurrentIndex(
        panel.facet_status_selector.findData("supported")
    )
    assert panel.element_results.rowCount() == 9
    assert panel.element_selector.count() == 118
    panel.close()



def test_material_discovery_loads_bundled_catalog_by_default():
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()
    assert len(panel._bundled_catalog.candidates) == 14
    assert len(panel._catalog.candidates) == 14
    assert panel.table.rowCount() == 14
    assert "Bundled baseline: 14 material(s)" in panel.catalog_status.text()
    panel.close()


def test_project_catalog_is_an_overlay_and_does_not_replace_bundled_records(tmp_path):
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()
    project_catalog = MaterialCatalog((
        MaterialCandidate(
            material_id="project-propane",
            formula="C3H8",
            elements=("C", "H"),
            notes="Project-local user record",
        ),
    ))
    project_root = tmp_path
    target = project_root / ".molecular-lab" / "materials.json"
    project_catalog.write(target)

    panel.set_project_root(project_root)
    assert len(panel._bundled_catalog.candidates) == 14
    assert len(panel._project_catalog.candidates) == 1
    assert len(panel._catalog.candidates) == 15
    assert panel.table.rowCount() == 15
    assert "project overlay: 1" in panel.catalog_status.text()

    panel.evidence_filter.setCurrentIndex(panel.evidence_filter.findData("generated"))
    panel.apply_filters()
    assert panel.table.rowCount() == 1
    assert panel.table.item(0, 5).text() == "project-propane"

    panel.evidence_filter.setCurrentIndex(panel.evidence_filter.findData(None))
    panel.structure_filter.setCurrentIndex(panel.structure_filter.findData(False))
    panel.apply_filters()
    assert panel.table.rowCount() == 1

    panel.set_project_root(None)
    assert len(panel._catalog.candidates) == 14
    panel.close()



def test_material_discovery_filters_structured_class_phase_and_tags():
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()

    panel.material_class_filter.setText("semiconductor")
    panel.apply_filters()
    assert panel.table.rowCount() == 1
    assert panel.table.item(0, 5).text() == "gaas-zincblende"

    panel.material_class_filter.clear()
    panel.phase_filter.setText("rutile")
    panel.apply_filters()
    assert panel.table.rowCount() == 1
    assert panel.table.item(0, 5).text() == "tio2-rutile"

    panel.phase_filter.clear()
    panel.tags_filter.setText("oxide,mineral")
    panel.apply_filters()
    assert {panel.table.item(row, 5).text() for row in range(panel.table.rowCount())} == {
        "mgo-periclase", "tio2-rutile"
    }
    panel.close()



def test_material_discovery_filters_evidence_and_structure_availability():
    app = QApplication.instance() or QApplication([])
    panel = MaterialDiscoveryPanel()

    panel.evidence_filter.setCurrentIndex(panel.evidence_filter.findData("literature"))
    panel.apply_filters()
    assert panel.table.rowCount() == 14

    panel.evidence_filter.setCurrentIndex(panel.evidence_filter.findData(None))
    panel.structure_filter.setCurrentIndex(panel.structure_filter.findData(True))
    panel.apply_filters()
    assert panel.table.rowCount() == 14

    panel.structure_filter.setCurrentIndex(panel.structure_filter.findData(False))
    panel.apply_filters()
    assert panel.table.rowCount() == 0
    panel.close()
