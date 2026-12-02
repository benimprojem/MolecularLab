"""Read-only browser for persisted calculation result artifacts."""
from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtWidgets import QLabel, QTextEdit, QVBoxLayout, QWidget


class ResultsPanel(QWidget):
    """Display saved job summaries with explicit units and provenance."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        self.heading = QLabel("Select a completed job and choose Show Results.")
        self.heading.setWordWrap(True)
        layout.addWidget(self.heading)
        self.details = QTextEdit()
        self.details.setReadOnly(True)
        self.details.setPlaceholderText("Persisted result summary will appear here.")
        layout.addWidget(self.details)

    def clear_result(self, message: str = "No result selected.") -> None:
        self.heading.setText(message)
        self.details.clear()

    def show_job(self, job, project_root: str | Path | None = None) -> bool:
        """Load only the worker's versioned execution-summary artifact."""
        candidates = [
            Path(item).expanduser()
            for item in job.output_files
            if Path(item).name == "execution-summary.json"
        ]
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
            "No band/DOS/PDOS/fat-band plot is available unless that data is explicitly persisted by a supported workflow.",
            "",
            f"Backend message: {summary.get('message', '')}",
        ]
        self.heading.setText(f"{job.name} · {summary.get('status', job.status.value)}")
        self.details.setPlainText("\n".join(lines))
        return True
