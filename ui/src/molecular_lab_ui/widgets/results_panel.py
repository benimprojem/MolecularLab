"""Read-only browser for persisted calculation result artifacts."""
from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtSvgWidgets import QSvgWidget
from PySide6.QtWidgets import QLabel, QTabWidget, QTextEdit, QVBoxLayout, QWidget

from molecular_lab.calculations.result_artifacts import read_electronic_structure_artifact
from molecular_lab.calculations.dft_settings import BandPath, BandPathPoint
from molecular_lab.calculations.fatband_plot import prepare_fatband_plot_data
from molecular_lab.calculations.fatband_svg import render_fatband_svg
from molecular_lab.calculations.fatband import FatBandDataset
from molecular_lab.calculations.electronic_structure_svg import (
    render_band_structure_svg, render_density_of_states_svg, render_projected_dos_svg,
)
from molecular_lab.materials.electronic_structure import (
    BandStructureData, DensityOfStatesData, ProjectedDensityOfStatesData,
)


class ResultsPanel(QWidget):
    """Display saved summaries and render supported persisted datasets."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        self.heading = QLabel("Select a completed job and choose Show Results.")
        self.heading.setWordWrap(True)
        layout.addWidget(self.heading)
        self.tabs = QTabWidget()
        self.details = QTextEdit()
        self.details.setReadOnly(True)
        self.details.setPlaceholderText("Persisted result summary will appear here.")
        self.tabs.addTab(self.details, "Summary")
        plot_page = QWidget()
        plot_layout = QVBoxLayout(plot_page)
        self.plot_status = QLabel("No band/DOS/PDOS artifact is attached to this job.")
        plot_layout.addWidget(self.plot_status)
        self.plot = QSvgWidget()
        plot_layout.addWidget(self.plot, stretch=1)
        self.tabs.addTab(plot_page, "Plot")
        layout.addWidget(self.tabs)

    def clear_result(self, message: str = "No result selected.") -> None:
        self.heading.setText(message)
        self.details.clear()
        self.plot.load(b"")
        self.plot_status.setText("No electronic-structure plot selected.")

    def show_job(self, job, project_root: str | Path | None = None) -> bool:
        """Load only versioned summary and electronic-structure artifacts."""
        candidates = []
        for item in job.output_files:
            path = Path(item).expanduser()
            if not path.is_absolute() and project_root is not None:
                path = Path(project_root) / path
            if path.name == "execution-summary.json":
                candidates.append(path)
        if not candidates:
            self.clear_result(f"{job.name}: no execution summary is recorded.")
            return False
        summary_path = candidates[0].resolve()
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            self.clear_result(f"Cannot read result summary: {exc}")
            return False
        if not isinstance(summary, dict) or summary.get("format") != "molecular-lab-execution-summary/v1":
            self.clear_result("Unsupported result-summary format.")
            return False

        energy = summary.get("total_energy") or {}
        forces = summary.get("forces") or {}
        stress = summary.get("stress") or {}
        settings = summary.get("settings_snapshot") or {}
        pseudopotentials = settings.get("pseudopotentials") or {}
        lines = [
            f"Job: {job.name}",
            f"Job ID: {job.job_id}",
            f"Task: {summary.get('task', job.task)}",
            f"Backend: {summary.get('backend', job.backend)}",
            f"Backend version: {summary.get('backend_version') or 'not reported'}",
            f"Execution status: {summary.get('status', job.status.value)}",
            f"Converged: {summary.get('converged')}",
            "",
            "RESULTS",
            f"Total energy: {energy.get('value')} {energy.get('unit', '')}".rstrip(),
            f"Forces: {len(forces.get('values') or ())} atom vector(s) · {forces.get('unit', 'unit not recorded')}",
            f"Stress: {'available' if stress.get('values') is not None else 'not available'} · {stress.get('unit', 'unit not recorded')}",
            f"Optimized structure: {summary.get('optimized_structure_file') or 'not produced'}",
            "",
            "PROVENANCE",
            f"Input structure: {summary.get('input_structure_file', 'not recorded')}",
            f"Settings format: {settings.get('format', 'not specified')}",
            f"Exchange-correlation: {settings.get('exchange_correlation', 'not specified')}",
            f"Energy cutoff: {settings.get('energy_cutoff', 'not specified')}",
            f"K-point mesh: {settings.get('kpoint_mesh', 'not specified')}",
            f"Pseudopotentials: {', '.join(sorted(pseudopotentials)) or 'not specified'}",
            f"Summary file: {summary_path}",
            f"Log file: {summary.get('log_file') or job.log_file or 'not recorded'}",
            "",
            "EVIDENCE / LIMITATIONS",
            f"Convergence: {'reported converged' if summary.get('converged') else 'not reported as converged'}",
            "This panel displays persisted backend output; it does not independently validate scientific convergence.",
            "No plot is available unless a supported electronic-structure artifact is explicitly attached to the job.",
            "",
            f"Backend message: {summary.get('message', '')}",
        ]
        self.heading.setText(f"{job.name} · {summary.get('status', job.status.value)}")
        self.details.setPlainText("\n".join(lines))
        self._load_electronic_plot(job, project_root)
        return True

    def _load_electronic_plot(self, job, project_root=None):
        candidates = []
        for item in job.output_files:
            path = Path(item).expanduser()
            if not path.is_absolute() and project_root is not None:
                path = Path(project_root) / path
            if path.name.endswith(".electronic-structure.json") or path.name in {
                "band-structure.json", "dos.json", "pdos.json",
            }:
                candidates.append(path)
        for path in candidates:
            try:
                data = read_electronic_structure_artifact(path)
                if isinstance(data, BandStructureData):
                    svg, label = render_band_structure_svg(data), "Band structure"
                elif isinstance(data, DensityOfStatesData):
                    svg, label = render_density_of_states_svg(data), "DOS"
                elif isinstance(data, ProjectedDensityOfStatesData):
                    svg, label = render_projected_dos_svg(data), "PDOS"
                elif isinstance(data, FatBandDataset):
                    document = json.loads(path.read_text(encoding="utf-8"))
                    provenance = document.get("provenance") or {}
                    path_records = provenance.get("band_path")
                    lattice = provenance.get("lattice_vectors_angstrom")
                    if not path_records or not lattice:
                        raise ValueError("fat-band artifact is missing explicit BandPath/lattice provenance")
                    band_path = BandPath(tuple(
                        BandPathPoint(tuple(item["coordinates"]), item["label"], item["points_to_next"])
                        for item in path_records
                    ))
                    plot_data = prepare_fatband_plot_data(
                        data, band_path=band_path,
                        lattice_vectors_angstrom=tuple(tuple(row) for row in lattice),
                        group_by="element_orbital", normalization="global_max",
                    )
                    svg, label = render_fatband_svg(plot_data), "Fat bands"
                else:
                    continue
                self.plot.load(svg.encode("utf-8"))
                self.plot_status.setText(f"{label} · {path}")
                self.tabs.setCurrentIndex(1)
                return True
            except (OSError, ValueError, json.JSONDecodeError) as exc:
                self.plot_status.setText(f"Cannot render {path.name}: {exc}")
        self.plot.load(b"")
        if candidates:
            self.plot_status.setText(
                "No renderable band/DOS/PDOS artifact found. Fat-band plotting "
                "requires its explicit BandPath and lattice context."
            )
        else:
            self.plot_status.setText("No band/DOS/PDOS artifact is attached to this job.")
        return False
