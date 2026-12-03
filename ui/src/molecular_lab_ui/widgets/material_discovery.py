"""Local material-candidate discovery and periodic-element research UI."""
from __future__ import annotations

from pathlib import Path
import json
from importlib.resources import as_file, files

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox, QDialog, QFileDialog, QFormLayout, QGroupBox, QHBoxLayout, QLabel,
    QLineEdit, QMessageBox, QPushButton, QTableWidget, QTableWidgetItem,
    QTextBrowser, QTextEdit, QVBoxLayout, QWidget,
)

from molecular_lab.chemistry.elements import all_elements
from molecular_lab.chemistry.research_facets import (
    get_element_research_facets, get_research_facet_definitions, get_research_source,
)
from molecular_lab.structures.io import read_structure
from molecular_lab_ui.widgets.structure_viewer import StructureViewer
from molecular_lab.materials.catalog import (
    EvidenceKind, MaterialCatalog, PropertyConstraint, load_bundled_material_catalog,
)


_FACET_STATUSES = ("unknown", "supported", "condition_dependent", "not_supported")


class MaterialDiscoveryPanel(QWidget):
    useStructureRequested = Signal(object, str, str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._catalog_path: Path | None = None
        self._project_root: Path | None = None
        self._bundled_catalog = load_bundled_material_catalog()
        self._project_catalog = MaterialCatalog(())
        self._catalog = self._bundled_catalog
        self._catalog_summary = f"Bundled baseline: {len(self._bundled_catalog.candidates)} material(s); project overlay: 0"
        self._visible = ()
        self._elements = all_elements()
        self._facet_definitions = get_research_facet_definitions()

        layout = QVBoxLayout(self)
        self.element_research_toggle = QPushButton("Periodic element research ▸")
        self.element_research_toggle.setCheckable(True)
        self.element_research_toggle.toggled.connect(self._toggle_element_research)
        layout.addWidget(self.element_research_toggle)
        self.element_research_box = QGroupBox("118-element reference · evidence-backed independent facets")
        research_layout = QVBoxLayout(self.element_research_box)
        research_form = QFormLayout()
        self.element_selector = QComboBox()
        for element in self._elements:
            self.element_selector.addItem(
                f"{element.atomic_number:>3}  {element.symbol} — {element.name}",
                element.symbol,
            )
        self.facet_selector = QComboBox()
        self.facet_selector.addItem("All facets", "")
        for name, definition in self._facet_definitions.items():
            self.facet_selector.addItem(definition["title"], name)
        self.facet_status_selector = QComboBox()
        self.facet_status_selector.addItem("Any status", "")
        for status in _FACET_STATUSES:
            self.facet_status_selector.addItem(status.replace("_", " "), status)
        research_form.addRow("Selected element", self.element_selector)
        research_form.addRow("Facet filter", self.facet_selector)
        research_form.addRow("Status", self.facet_status_selector)
        research_layout.addLayout(research_form)
        self.facet_filter_button = QPushButton("Apply element filter")
        self.facet_filter_button.clicked.connect(self.apply_facet_filters)
        research_layout.addWidget(self.facet_filter_button)
        self.element_results = QTableWidget(0, 4)
        self.element_results.setHorizontalHeaderLabels(
            ("Atomic no.", "Symbol", "Element", "Facet status")
        )
        self.element_results.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.element_results.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.element_results.horizontalHeader().setStretchLastSection(True)
        self.element_results.itemSelectionChanged.connect(self._select_element_from_table)
        research_layout.addWidget(self.element_results)
        self.element_facet_details = QTextBrowser()
        self.element_facet_details.setOpenExternalLinks(True)
        self.element_facet_details.setMaximumHeight(170)
        research_layout.addWidget(self.element_facet_details)
        self.element_research_box.setVisible(False)
        layout.addWidget(self.element_research_box)
        self.element_selector.currentIndexChanged.connect(self._show_element_details)
        self.facet_selector.currentIndexChanged.connect(self.apply_facet_filters)
        self.facet_status_selector.currentIndexChanged.connect(self.apply_facet_filters)
        self.apply_facet_filters()
        self._show_element_details()

        form = QFormLayout()
        self.formula_filter = QLineEdit()
        self.formula_filter.setPlaceholderText("e.g. SiO2 or substring")
        self.elements_filter = QLineEdit()
        self.elements_filter.setPlaceholderText("comma-separated, e.g. Si,O")
        self.material_class_filter = QLineEdit()
        self.material_class_filter.setPlaceholderText("e.g. semiconductor, oxide, metal")
        self.phase_filter = QLineEdit()
        self.phase_filter.setPlaceholderText("e.g. rutile, alpha iron, halite")
        self.tags_filter = QLineEdit()
        self.tags_filter.setPlaceholderText("comma-separated tags, e.g. oxide,mineral")
        self.evidence_filter = QComboBox()
        self.evidence_filter.addItem("Any evidence", None)
        for evidence_kind in EvidenceKind:
            self.evidence_filter.addItem(evidence_kind.value, evidence_kind.value)
        self.structure_filter = QComboBox()
        self.structure_filter.addItem("Any structure state", None)
        self.structure_filter.addItem("Structure linked", True)
        self.structure_filter.addItem("No structure linked", False)
        self.property_name = QLineEdit()
        self.property_name.setPlaceholderText("Optional property key")
        self.property_unit = QLineEdit()
        self.property_unit.setPlaceholderText("Exact unit required")
        self.property_min = QLineEdit()
        self.property_max = QLineEdit()
        form.addRow("Formula", self.formula_filter)
        form.addRow("Required elements", self.elements_filter)
        form.addRow("Material class", self.material_class_filter)
        form.addRow("Phase / polymorph", self.phase_filter)
        form.addRow("Required tags", self.tags_filter)
        form.addRow("Evidence type", self.evidence_filter)
        form.addRow("Structure availability", self.structure_filter)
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
        self.catalog_status = QLabel(self._catalog_summary)
        self.catalog_status.setWordWrap(True)
        layout.addWidget(self.catalog_status)
        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(("Formula", "Phase", "Class", "Elements", "Evidence", "Candidate ID"))
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._show_selected)
        layout.addWidget(self.table, stretch=2)
        self.details = QTextEdit()
        self.details.setReadOnly(True)
        self.details.setPlaceholderText("Candidate provenance and recorded properties appear here.")
        layout.addWidget(self.details, stretch=1)
        action_row = QHBoxLayout()
        self.preview_structure_button = QPushButton("Preview Structure")
        self.preview_structure_button.setEnabled(False)
        self.preview_structure_button.clicked.connect(self.preview_selected_structure)
        action_row.addWidget(self.preview_structure_button)
        self.use_structure_button = QPushButton("Use in Calculation Setup")
        self.use_structure_button.setEnabled(False)
        self.use_structure_button.clicked.connect(self.use_selected_structure)
        action_row.addWidget(self.use_structure_button)
        self.inspect_recipe_button = QPushButton("Inspect Verified Recipe")
        self.inspect_recipe_button.setEnabled(False)
        self.inspect_recipe_button.clicked.connect(self.inspect_selected_recipe)
        action_row.addWidget(self.inspect_recipe_button)
        layout.addLayout(action_row)
        self.apply_filters()

    def _toggle_element_research(self, expanded: bool):
        self.element_research_box.setVisible(expanded)
        self.element_research_toggle.setText(
            "Periodic element research ▾" if expanded else "Periodic element research ▸"
        )

    def apply_facet_filters(self, *_):
        """Filter the research table; the explicit 118-element selector is never filtered."""
        selected_facet = self.facet_selector.currentData()
        selected_status = self.facet_status_selector.currentData()
        rows = []
        for element in self._elements:
            facets = get_element_research_facets(element.symbol)
            if selected_facet:
                status = facets[selected_facet]["status"]
                if selected_status and status != selected_status:
                    continue
                summary = f"{status} ({len(facets[selected_facet]['evidence'])} evidence)"
            else:
                matching = [
                    f"{name}: {record['status']}"
                    for name, record in facets.items()
                    if not selected_status or record["status"] == selected_status
                ]
                if selected_status and not matching:
                    continue
                summary = "; ".join(matching) if selected_status else (
                    f"{sum(len(item['evidence']) for item in facets.values())} evidence record(s)"
                )
            rows.append((element, summary))
        self.element_results.setRowCount(0)
        for element, summary in rows:
            row = self.element_results.rowCount()
            self.element_results.insertRow(row)
            for column, value in enumerate((
                element.atomic_number, element.symbol, element.name, summary,
            )):
                self.element_results.setItem(row, column, QTableWidgetItem(str(value)))
        self.element_results.setToolTip(
            f"{len(rows)} matching elements; the selector above always retains all 118 elements."
        )

    def _select_element_from_table(self):
        row = self.element_results.currentRow()
        if row < 0:
            return
        symbol_item = self.element_results.item(row, 1)
        if symbol_item is None:
            return
        index = self.element_selector.findData(symbol_item.text())
        if index >= 0:
            self.element_selector.setCurrentIndex(index)

    def _show_element_details(self, *_):
        from html import escape

        symbol = self.element_selector.currentData()
        if not symbol:
            self.element_facet_details.clear()
            return
        element = next(item for item in self._elements if item.symbol == symbol)
        facets = get_element_research_facets(symbol)
        parts = [
            f"<h3>{escape(element.name)} ({escape(symbol)}, atomic number {element.atomic_number})</h3>",
            "<p>Unknown means not yet reviewed / no evidence entered; it is not a negative claim. "
            "All elements remain selectable regardless of these research facets.</p>",
        ]
        for facet_name, record in facets.items():
            title = self._facet_definitions[facet_name]["title"]
            parts.append(
                f"<p><b>{escape(title)}:</b> {escape(record['status'])}</p>"
            )
            if not record["evidence"]:
                parts.append("<p>No evidence record entered.</p>")
                continue
            for evidence in record["evidence"]:
                source = get_research_source(evidence["source_id"])
                source_title = source.get("title", evidence["source_id"])
                source_url = source["url"]
                parts.append(
                    "<p>"
                    f"{escape(evidence['statement'])}<br>"
                    f"Confidence: {escape(evidence['confidence'])} · "
                    f"Conditions: {escape(evidence.get('conditions') or 'not specified')}<br>"
                    f"Source: <a href=\"{escape(source_url, quote=True)}\">"
                    f"{escape(source_title)}</a>"
                    "</p>"
                )
        self.element_facet_details.setHtml("".join(parts))

    def _merge_project_overlay(self):
        bundled = {item.material_id: item for item in self._bundled_catalog.candidates}
        duplicates = sorted(set(bundled).intersection(
            item.material_id for item in self._project_catalog.candidates
        ))
        if duplicates:
            raise ValueError(
                "project overlay duplicates bundled material IDs: " + ", ".join(duplicates)
            )
        merged = tuple(bundled.values()) + tuple(self._project_catalog.candidates)
        self._catalog = MaterialCatalog(merged)
        self._catalog_summary = (
            f"Bundled baseline: {len(self._bundled_catalog.candidates)} material(s); "
            f"project overlay: {len(self._project_catalog.candidates)}"
        )

    def set_project_root(self, root: str | Path | None):
        self._project_root = Path(root).resolve() if root is not None else None
        self._catalog_path = self._project_root / ".molecular-lab" / "materials.json" if self._project_root is not None else None
        self._project_catalog = MaterialCatalog(())
        if self._catalog_path is None or not self._catalog_path.is_file():
            self._catalog = self._bundled_catalog
            self._catalog_summary = (
                f"Bundled baseline: {len(self._bundled_catalog.candidates)} material(s); "
                "project overlay: 0"
            )
            self.apply_filters()
            return
        try:
            self._project_catalog = MaterialCatalog.read(self._catalog_path)
            self._merge_project_overlay()
            self.apply_filters()
        except (OSError, ValueError, KeyError, TypeError) as exc:
            self._catalog = self._bundled_catalog
            self._project_catalog = MaterialCatalog(())
            self._catalog_summary = f"Project overlay not loaded: {exc}"
            self.apply_filters()

    def import_catalog(self):
        if self._catalog_path is None:
            QMessageBox.information(self, "No project open", "Open a project before importing a material catalog.")
            return
        source, _ = QFileDialog.getOpenFileName(
            self, "Import Material Candidate Catalog", "", "Material catalog JSON (*.json)")
        if not source:
            return
        previous_overlay = self._project_catalog
        try:
            catalog = MaterialCatalog.read(source)
            self._project_catalog = catalog
            self._merge_project_overlay()
            catalog.write(self._catalog_path)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            self._project_catalog = previous_overlay
            self._merge_project_overlay()
            QMessageBox.warning(self, "Invalid material catalog", str(exc))
            return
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
            tags = tuple(item.strip() for item in self.tags_filter.text().split(",") if item.strip())
            candidates = self._catalog.filter(
                formula=self.formula_filter.text(), required_elements=elements,
                constraints=constraints, material_class=self.material_class_filter.text(),
                phase=self.phase_filter.text(), tags=tags,
                evidence=self.evidence_filter.currentData(),
                structure_available=self.structure_filter.currentData(),
            )
        except (ValueError, TypeError) as exc:
            self.catalog_status.setText(f"Filter invalid: {exc}")
            return
        self._populate(candidates)
        self.catalog_status.setText(
            f"{len(candidates)} candidate(s) match · {self._catalog_summary}"
        )

    def _populate(self, candidates):
        self._visible = tuple(candidates)
        self.table.setRowCount(0)
        for candidate in self._visible:
            row = self.table.rowCount()
            self.table.insertRow(row)
            values = (
                candidate.formula, candidate.phase, candidate.material_class,
                ", ".join(candidate.elements), candidate.evidence.value, candidate.material_id,
            )
            for column, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                if column == 5:
                    item.setData(256, candidate.material_id)
                self.table.setItem(row, column, item)
        self.details.clear()

    def _show_selected(self):
        row = self.table.currentRow()
        if row < 0 or row >= len(self._visible):
            self.details.clear()
            self.preview_structure_button.setEnabled(False)
            self.use_structure_button.setEnabled(False)
            self.inspect_recipe_button.setEnabled(False)
            return
        candidate = self._visible[row]
        self.preview_structure_button.setEnabled(bool(candidate.structure_file))
        self.use_structure_button.setEnabled(bool(candidate.structure_file))
        self.inspect_recipe_button.setEnabled(self._find_bundled_recipe(candidate) is not None)
        lines = [
            f"Candidate: {candidate.material_id}",
            f"Formula: {candidate.formula}",
            f"Elements: {', '.join(candidate.elements)}",
            f"Evidence: {candidate.evidence.value}",
            f"Material class: {candidate.material_class or 'not recorded'}",
            f"Phase: {candidate.phase or 'not recorded'}",
            f"Structure type: {candidate.structure_type or 'not recorded'}",
            f"Space group: {candidate.space_group or 'not recorded'}",
            f"Conditions: {candidate.conditions or 'not specified'}",
            f"Tags: {', '.join(candidate.tags) or 'none'}",
            f"License: {candidate.license or 'not recorded'}",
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
        self.details.setPlainText("\n".join(lines))


    def _selected_candidate(self):
        row = self.table.currentRow()
        if row < 0 or row >= len(self._visible):
            return None
        return self._visible[row]

    @staticmethod
    def _bundled_recipe_resources():
        directory = files("molecular_lab").joinpath("materials/data/recipes")
        return tuple(
            item for item in sorted(directory.iterdir(), key=lambda entry: entry.name)
            if item.name.endswith(".json") and item.is_file()
        )

    def _find_bundled_recipe(self, candidate):
        if not candidate.structure_file:
            return None
        for resource in self._bundled_recipe_resources():
            try:
                recipe = json.loads(resource.read_text(encoding="utf-8"))
            except (OSError, ValueError, TypeError):
                continue
            structure = recipe.get("structure", {})
            if structure.get("file") == candidate.structure_file:
                return recipe
        return None

    def _read_candidate_structure(self, candidate):
        relative = candidate.structure_file.replace("\\", "/")
        if relative.startswith("molecular_lab/"):
            resource_path = relative[len("molecular_lab/"):]
            resource = files("molecular_lab").joinpath(*resource_path.split("/"))
            with as_file(resource) as local_path:
                return read_structure(local_path)
        if self._project_root is None:
            raise ValueError("Project-local structure paths require an open project.")
        target = (self._project_root / relative).resolve()
        try:
            target.relative_to(self._project_root)
        except ValueError as exc:
            raise ValueError("Project structure path escapes the active project directory.") from exc
        if not target.is_file():
            raise FileNotFoundError(target)
        return read_structure(target)

    def use_selected_structure(self):
        candidate = self._selected_candidate()
        if candidate is None or not candidate.structure_file:
            return
        try:
            structure = self._read_candidate_structure(candidate)
        except (OSError, ValueError, TypeError) as exc:
            QMessageBox.warning(self, "Cannot import structure", str(exc))
            return
        self.useStructureRequested.emit(structure, candidate.material_id, candidate.formula)

    def preview_selected_structure(self):
        candidate = self._selected_candidate()
        if candidate is None or not candidate.structure_file:
            return
        try:
            structure = self._read_candidate_structure(candidate)
        except (OSError, ValueError, TypeError) as exc:
            QMessageBox.warning(self, "Cannot preview structure", str(exc))
            return
        dialog = QDialog(self)
        dialog.setWindowTitle(f"Structure preview — {candidate.formula} ({candidate.material_id})")
        dialog.resize(900, 650)
        layout = QVBoxLayout(dialog)
        viewer = StructureViewer(dialog)
        viewer.set_structure(structure)
        layout.addWidget(viewer)
        dialog.exec()

    def inspect_selected_recipe(self):
        candidate = self._selected_candidate()
        if candidate is None:
            return
        recipe = self._find_bundled_recipe(candidate)
        if recipe is None:
            QMessageBox.information(self, "No verified recipe", "No bundled verified calculation recipe is linked to this candidate.")
            return
        workflow = recipe.get("workflow", {})
        validation = recipe.get("validation", {})
        pseudopotential = recipe.get("pseudopotential", {})
        lines = [
            f"Recipe: {recipe.get('title', recipe.get('recipe_id', 'Unnamed recipe'))}",
            f"Status: {recipe.get('status', 'not specified')}",
            f"Backend: {workflow.get('backend', 'not specified')}",
            f"Verified version: {workflow.get('verified_version', 'not specified')}",
            f"Task: {workflow.get('task', 'not specified')}",
            f"Exchange-correlation: {workflow.get('smoke_settings', {}).get('exchange_correlation', 'not specified')}",
            f"Pseudopotential: {pseudopotential.get('file', 'not specified')}",
            f"Pseudopotential license: {pseudopotential.get('license', 'not specified')}",
            f"Validation result: {validation.get('result', 'not specified')}",
            f"Validation run: {validation.get('workflow_run', 'not specified')}",
            "",
            "SMOKE SETTINGS",
            json.dumps(workflow.get("smoke_settings", {}), indent=2, ensure_ascii=False),
            "",
            "EXPECTED ARTIFACTS",
            *recipe.get("expected_artifacts", []),
            "",
            "SCIENTIFIC LIMITATIONS",
            validation.get("note", "No validation note recorded."),
            "A verified smoke recipe is not a converged production preset.",
        ]
        dialog = QDialog(self)
        dialog.setWindowTitle(f"Calculation recipe — {candidate.formula}")
        dialog.resize(760, 620)
        layout = QVBoxLayout(dialog)
        text = QTextEdit(dialog)
        text.setReadOnly(True)
        text.setPlainText("\n".join(lines))
        layout.addWidget(text)
        dialog.exec()
