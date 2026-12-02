"""Local material-candidate discovery UI; displays recorded evidence without inference."""
from __future__ import annotations

from pathlib import Path
import shutil

from PySide6.QtWidgets import (
    QFileDialog, QFormLayout, QHBoxLayout, QLabel, QLineEdit, QMessageBox,
    QPushButton, QTableWidget, QTableWidgetItem, QTextEdit, QVBoxLayout, QWidget,
)

from molecular_lab.materials.catalog import MaterialCatalog, PropertyConstraint


class MaterialDiscoveryPanel(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._catalog_path: Path | None = None
        self._catalog = MaterialCatalog(())
        self._visible = ()
        layout = QVBoxLayout(self)
        form = QFormLayout()
        self.formula_filter = QLineEdit()
        self.formula_filter.setPlaceholderText("e.g. SiO2 or substring")
        self.elements_filter = QLineEdit()
        self.elements_filter.setPlaceholderText("comma-separated, e.g. Si,O")
        self.property_name = QLineEdit()
        self.property_name.setPlaceholderText("Optional property key")
        self.property_unit = QLineEdit()
        self.property_unit.setPlaceholderText("Exact unit required")
        self.property_min = QLineEdit()
        self.property_max = QLineEdit()
        form.addRow("Formula", self.formula_filter)
        form.addRow("Required elements", self.elements_filter)
        form.addRow("Property constraint", self.property_name)
        form.addRow("Property unit", self.property_unit)
        bounds = QHBoxLayout()
        bounds.addWidget(QLabel("Min")); bounds.addWidget(self.property_min)
        bounds.addWidget(QLabel("Max")); bounds.addWidget(self.property_max)
        form.addRow("Target range", bounds)
        layout.addLayout(form)
        buttons = QHBoxLayout()
        self.import_button = QPushButton("Import Material Catalog JSON…")
        self.import_button.clicked.connect(self.import_catalog)
        buttons.addWidget(self.import_button)
        self.filter_button = QPushButton("Apply Filters")
        self.filter_button.clicked.connect(self.apply_filters)
        buttons.addWidget(self.filter_button)
        layout.addLayout(buttons)
        self.catalog_status = QLabel("No project catalog loaded. Import a versioned catalog to discover candidates.")
        self.catalog_status.setWordWrap(True)
        layout.addWidget(self.catalog_status)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(("Formula", "Elements", "Evidence", "Candidate ID"))
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._show_selected)
        layout.addWidget(self.table, stretch=2)
        self.details = QTextEdit()
        self.details.setReadOnly(True)
        self.details.setPlaceholderText("Candidate provenance and recorded properties appear here.")
        layout.addWidget(self.details, stretch=1)

    def set_project_root(self, root: str | Path | None):
        self._catalog_path = Path(root).resolve() / ".molecular-lab" / "materials.json" if root is not None else None
        self._catalog = MaterialCatalog(())
        if self._catalog_path is None or not self._catalog_path.is_file():
            self.catalog_status.setText("No material catalog in this project. Import a versioned catalog JSON.")
            self._populate(())
            return
        try:
            self._catalog = MaterialCatalog.read(self._catalog_path)
            self.catalog_status.setText(f"Catalog: {self._catalog_path} · {len(self._catalog.candidates)} candidate(s)")
            self.apply_filters()
        except (OSError, ValueError, KeyError, TypeError) as exc:
            self.catalog_status.setText(f"Catalog could not be loaded: {exc}")
            self._populate(())

    def import_catalog(self):
        if self._catalog_path is None:
            QMessageBox.information(self, "No project open", "Open a project before importing a material catalog.")
            return
        source, _ = QFileDialog.getOpenFileName(
            self, "Import Material Candidate Catalog", "", "Material catalog JSON (*.json)")
        if not source:
            return
        try:
            catalog = MaterialCatalog.read(source)
            catalog.write(self._catalog_path)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            QMessageBox.warning(self, "Invalid material catalog", str(exc))
            return
        self._catalog = catalog
        self.catalog_status.setText(f"Imported {len(catalog.candidates)} candidate(s) · {self._catalog_path}")
        self.apply_filters()

    def apply_filters(self):
        try:
            elements = tuple(item.strip() for item in self.elements_filter.text().split(",") if item.strip())
            constraints = ()
            name = self.property_name.text().strip()
            if name:
                unit = self.property_unit.text().strip()
                minimum = float(self.property_min.text()) if self.property_min.text().strip() else None
                maximum = float(self.property_max.text()) if self.property_max.text().strip() else None
                constraints = (PropertyConstraint(name, unit, minimum, maximum),)
            candidates = self._catalog.filter(
                formula=self.formula_filter.text(), required_elements=elements,
                constraints=constraints,
            )
        except (ValueError, TypeError) as exc:
            self.catalog_status.setText(f"Filter invalid: {exc}")
            return
        self._populate(candidates)
        self.catalog_status.setText(
            f"{len(candidates)} candidate(s) match · source catalog contains {len(self._catalog.candidates)}"
        )

    def _populate(self, candidates):
        self._visible = tuple(candidates)
        self.table.setRowCount(0)
        for candidate in self._visible:
            row = self.table.rowCount()
            self.table.insertRow(row)
            values = (
                candidate.formula, ", ".join(candidate.elements),
                candidate.evidence.value, candidate.material_id,
            )
            for column, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                if column == 3:
                    item.setData(256, candidate.material_id)
                self.table.setItem(row, column, item)
        self.details.clear()

    def _show_selected(self):
        row = self.table.currentRow()
        if row < 0 or row >= len(self._visible):
            self.details.clear()
            return
        candidate = self._visible[row]
        lines = [
            f"Candidate: {candidate.material_id}",
            f"Formula: {candidate.formula}",
            f"Elements: {', '.join(candidate.elements)}",
            f"Evidence: {candidate.evidence.value}",
            f"Source: {candidate.source or 'not recorded'}",
            f"Structure file: {candidate.structure_file or 'not linked'}",
            f"Notes: {candidate.notes or 'none'}",
            "",
            "PROPERTIES",
        ]
        if not candidate.properties:
            lines.append("No property values recorded; unknown values are not inferred.")
        for name, prop in sorted(candidate.properties.items()):
            lines.extend((
                f"{name}: {prop.value:g} {prop.unit}",
                f"  Evidence: {prop.evidence.value}",
                f"  Source: {prop.source or 'not recorded'}",
                f"  Method: {prop.method or 'not recorded'}",
            ))
        self.details.setPlainText("\\n".join(lines))
