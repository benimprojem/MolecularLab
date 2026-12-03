"""Qt tests for the periodic element research browser."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
pytest.importorskip("PySide6")

from PySide6.QtWidgets import QApplication
from molecular_lab_ui.widgets.material_discovery import MaterialDiscoveryPanel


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
