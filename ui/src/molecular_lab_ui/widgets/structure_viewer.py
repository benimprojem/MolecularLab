"""Read-only molecular/crystal inspector with optional Fastmolwidget 3D rendering."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel,QFrame,QTableWidget,QTableWidgetItem,QTabWidget,QVBoxLayout,QWidget
from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab.structures.molecule import MolecularStructure
from molecular_lab_ui.structure_adapter import crystal_cell_parameters,crystal_to_render_atoms,molecule_to_render_atoms

class StructureViewer(QFrame):
    def __init__(self,parent=None):
        super().__init__(parent)
        self.setObjectName("structureViewer")
        self.setFrameShape(QFrame.Shape.StyledPanel)
        root=QVBoxLayout(self)
        self.title=QLabel("Structure Viewer")
        self.title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.title.setStyleSheet("font-size: 18px; font-weight: 600;")
        root.addWidget(self.title)
        self.summary=QLabel("Choose a structure to inspect.")
        self.summary.setWordWrap(True)
        root.addWidget(self.summary)
        self.tabs=QTabWidget()
        root.addWidget(self.tabs,stretch=1)
        self.render_host=QWidget()
        self.render_layout=QVBoxLayout(self.render_host)
        self.render_note=QLabel("Optional 3D renderer not installed. Use Python 3.12+ and install ui[viewer3d].")
        self.render_note.setWordWrap(True)
        self.render_note.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.render_layout.addWidget(self.render_note)
        self.tabs.addTab(self.render_host,"3D")
        self.table=QTableWidget(0,7)
        self.table.setHorizontalHeaderLabels(("Order","Atom/Site ID","Element","x/fx","y/fy","z/fz","Charge/Occ."))
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.tabs.addTab(self.table,"Atoms / Sites")
        self._render_widget=None
        self._atomtuple=None
        self._renderer_attempted=False

    def _ensure_renderer(self):
        if self._renderer_attempted:
            return
        self._renderer_attempted=True
        try:
            from fastmolwidget import Atomtuple,MoleculeWidget3D
        except ImportError:
            return
        self._atomtuple=Atomtuple
        self._render_widget=MoleculeWidget3D(self.render_host)
        self._render_widget.atomClicked.connect(self._select_atom)
        self.render_layout.addWidget(self._render_widget)
        self.render_note.hide()

    def _select_atom(self,atom_id: str):
        for row in range(self.table.rowCount()):
            item=self.table.item(row,1)
            if item is not None and item.text()==atom_id:
                self.table.selectRow(row)
                self.tabs.setCurrentWidget(self.table)
                return

    def set_structure(self,structure: CrystalStructure | MolecularStructure):
        self.title.setText(structure.structure_id)
        if isinstance(structure,CrystalStructure):
            self.summary.setText(f"Crystal · {len(structure.sites)} sites · {structure.cell_volume_angstrom3:.6g} Å³ · fractional coordinates")
            self.table.setHorizontalHeaderLabels(("Order","Site ID","Element","fₓ","fᵧ","f_z","Occupancy"))
            rows=[(str(i),s.site_id,s.element,*(f"{v:.8g}" for v in s.fractional_coordinates),f"{s.occupancy:.6g}") for i,s in enumerate(structure.sites)]
            render_atoms=crystal_to_render_atoms(structure)
            cell=crystal_cell_parameters(structure)
        else:
            self.summary.setText(f"Molecule · {len(structure.atoms)} atoms · {len(structure.bonds)} declared bonds · Cartesian Å")
            self.table.setHorizontalHeaderLabels(("Order","Atom ID","Element","x Å","y Å","z Å","Formal charge"))
            rows=[(str(i),a.atom_id,a.element,*(f"{v:.8g}" for v in a.cartesian_coordinates_angstrom),"" if a.formal_charge is None else str(a.formal_charge)) for i,a in enumerate(structure.atoms)]
            render_atoms=molecule_to_render_atoms(structure)
            cell=None
        self.table.setRowCount(len(rows))
        for row,values in enumerate(rows):
            for column,value in enumerate(values):
                self.table.setItem(row,column,QTableWidgetItem(value))
        self._ensure_renderer()
        if self._render_widget is not None:
            atoms=[self._atomtuple(label=a.label,type=a.element,x=a.x_angstrom,y=a.y_angstrom,z=a.z_angstrom,part=a.part) for a in render_atoms]
            self._render_widget.open_molecule(atoms=atoms,cell=cell)

    def clear_structure(self):
        self.title.setText("Structure Viewer")
        self.summary.setText("Choose a structure to inspect.")
        self.table.setRowCount(0)
        if self._render_widget is not None:
            self._render_widget.clear()
