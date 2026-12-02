"""Read-only crystal-site inspector; a 3D renderer is a later UI milestone."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QFrame, QTableWidget, QTableWidgetItem, QVBoxLayout
from molecular_lab.structures.crystal import CrystalStructure

class StructureViewer(QFrame):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("structureViewer")
        self.setFrameShape(QFrame.Shape.StyledPanel)
        layout = QVBoxLayout(self)
        self.title = QLabel("Structure Viewer")
        self.title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.title.setStyleSheet("font-size: 18px; font-weight: 600;")
        layout.addWidget(self.title)
        self.summary = QLabel("Choose a structure to inspect.")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.table = QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(("Order", "Site ID", "Element", "fₓ", "fᵧ", "f_z", "Occupancy"))
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self.table, stretch=1)

    def set_structure(self, structure: CrystalStructure):
        self.title.setText(structure.structure_id)
        self.summary.setText(f"Crystal · {len(structure.sites)} sites · {structure.cell_volume_angstrom3:.6g} Å³ cell volume · fractional coordinates · site order preserved")
        self.table.setRowCount(len(structure.sites))
        for row, site in enumerate(structure.sites):
            values = (str(row), site.site_id, site.element, *(f"{v:.8g}" for v in site.fractional_coordinates), f"{site.occupancy:.6g}")
            for column, value in enumerate(values):
                self.table.setItem(row, column, QTableWidgetItem(value))

    def clear_structure(self):
        self.title.setText("Structure Viewer")
        self.summary.setText("Choose a structure to inspect.")
        self.table.setRowCount(0)
