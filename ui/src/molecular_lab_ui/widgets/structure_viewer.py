"""Read-only crystal inspector with optional Fastmolwidget 3D rendering."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QFrame, QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget
from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab_ui.structure_adapter import crystal_cell_parameters, crystal_to_render_atoms

class StructureViewer(QFrame):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("structureViewer")
        self.setFrameShape(QFrame.Shape.StyledPanel)
        root = QVBoxLayout(self)
        self.title = QLabel("Structure Viewer")
        self.title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.title.setStyleSheet("font-size: 18px; font-weight: 600;")
        root.addWidget(self.title)
        self.summary = QLabel("Choose a structure to inspect.")
        self.summary.setWordWrap(True)
        root.addWidget(self.summary)
        self.tabs = QTabWidget()
        root.addWidget(self.tabs, stretch=1)

        self.render_host = QWidget()
        self.render_layout = QVBoxLayout(self.render_host)
        self.render_note = QLabel("Optional 3D renderer not installed. Use Python 3.12+ and install ui[viewer3d].")
        self.render_note.setWordWrap(True)
        self.render_note.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.render_layout.addWidget(self.render_note)
        self.tabs.addTab(self.render_host, "3D")

        self.table = QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(("Order", "Site ID", "Element", "fₓ", "fᵧ", "f_z", "Occupancy"))
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.tabs.addTab(self.table, "Sites")
        self._render_widget = None
        self._atomtuple = None
        self._renderer_attempted = False

    def _ensure_renderer(self):
        if self._renderer_attempted:
            return
        self._renderer_attempted = True
        try:
            from fastmolwidget import Atomtuple, MoleculeWidget3D
        except ImportError:
            return
        self._atomtuple = Atomtuple
        self._render_widget = MoleculeWidget3D(self.render_host)
        self.render_layout.addWidget(self._render_widget)
        self.render_note.hide()

    def set_structure(self, structure: CrystalStructure):
        self.title.setText(structure.structure_id)
        self.summary.setText(f"Crystal · {len(structure.sites)} sites · {structure.cell_volume_angstrom3:.6g} Å³ cell volume · fractional coordinates preserved")
        self.table.setRowCount(len(structure.sites))
        for row, site in enumerate(structure.sites):
            values = (str(row), site.site_id, site.element, *(f"{v:.8g}" for v in site.fractional_coordinates), f"{site.occupancy:.6g}")
            for column, value in enumerate(values):
                self.table.setItem(row, column, QTableWidgetItem(value))
        self._ensure_renderer()
        if self._render_widget is not None:
            atoms = [
                self._atomtuple(label=a.label, type=a.element, x=a.x_angstrom, y=a.y_angstrom, z=a.z_angstrom, part=a.part)
                for a in crystal_to_render_atoms(structure)
            ]
            self._render_widget.open_molecule(atoms=atoms, cell=crystal_cell_parameters(structure))

    def clear_structure(self):
        self.title.setText("Structure Viewer")
        self.summary.setText("Choose a structure to inspect.")
        self.table.setRowCount(0)
        if self._render_widget is not None:
            self._render_widget.clear()
