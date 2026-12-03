"""Background worker for a single persisted DFT job."""
from pathlib import Path
from threading import Event
import json
from PySide6.QtCore import QObject, QRunnable, Signal
from molecular_lab.calculations.dft_settings import DFTTask
from molecular_lab.calculations.execution import execute_dft_calculation, DFTExecutionResult, DFTExecutionStatus
from molecular_lab.calculations.settings_io import dft_settings_from_dict
from molecular_lab.calculations.result_artifacts import write_electronic_structure_artifact
from molecular_lab.jobs import JobStatus
from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab.structures.io import read_structure, write_crystal_structure


def execute_persisted_job(job_id, project_root, store, *, executor=execute_dft_calculation, cancel_event=None):
    root = Path(project_root).expanduser().resolve()
    job = store.get(job_id)
    if job.status is not JobStatus.QUEUED:
        raise ValueError("job must be queued")
    store.transition(job_id, JobStatus.PREPARING, stage="Validating snapshot")
    try:
        if cancel_event is not None and cancel_event.is_set():
            store.transition(job_id, JobStatus.CANCELLED, stage="Cancelled before solver start", error_message="Cancelled by user before solver execution.")
            return DFTExecutionResult(job.backend, DFTExecutionStatus.CANCELLED, "Cancelled before solver execution.")
        task = DFTTask(job.task)
        if task not in (DFTTask.SCF, DFTTask.RELAX, DFTTask.VC_RELAX, DFTTask.BANDS, DFTTask.DOS):
            raise ValueError("worker does not support this DFT task")
        if task in (DFTTask.BANDS, DFTTask.DOS) and job.backend.strip().lower() not in ("qe", "quantum_espresso", "quantum-espresso"):
            raise ValueError(f"{task.value.upper()} execution is currently supported only by Quantum ESPRESSO")
        structure_path = (root / job.structure_file).resolve()
        if not structure_path.is_relative_to(root):
            raise ValueError("structure path escapes project")
        structure = read_structure(structure_path)
        if not isinstance(structure, CrystalStructure):
            raise ValueError("DFT requires a crystal structure")
        settings = dft_settings_from_dict(job.settings_snapshot)
        if settings.task is not task:
            raise ValueError("task and settings snapshot mismatch")
        settings.validate_for_structure(structure)
        work = Path(job.working_directory).expanduser().resolve()
        work.mkdir(parents=True, exist_ok=True)
        log = work / "logs" / "execution.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        store.transition(job_id, JobStatus.RUNNING, stage="DFT backend", log_file=str(log))
        if executor is execute_dft_calculation:
            result = executor(job.backend, structure, settings, working_directory=work, log_file=log, cancel_event=cancel_event)
        else:
            result = executor(job.backend, structure, settings, working_directory=work, log_file=log)
        log.write_text(
            f"Backend: {result.backend}\nStatus: {result.status.value}\nMessage: {result.message}\n"
            f"\nSTDOUT\n{result.stdout or ''}\n\nSTDERR\n{result.stderr or ''}\n",
            encoding="utf-8",
        )
        summary_path = work / "execution-summary.json"
        outputs = [str(log), str(summary_path)]
        optimized_path = None
        if result.optimized_structure is not None:
            optimized_path = work / "optimized_structure.json"
            write_crystal_structure(result.optimized_structure, optimized_path)
            outputs.append(str(optimized_path))
        electronic_artifacts = {}
        provenance = {
            "job_id": job_id, "backend": result.backend,
            "backend_version": result.backend_version, "task": task.value,
            "exchange_correlation": settings.exchange_correlation,
            "input_structure_file": job.structure_file,
        }
        datasets = (
            ("band_structure", result.band_structure),
            ("dos", result.density_of_states),
            ("pdos", result.projected_density_of_states),
            ("fatband", result.fat_band_structure),
        )
        for artifact_name, dataset in datasets:
            if dataset is None:
                continue
            artifact_path = work / f"{artifact_name}.electronic-structure.json"
            artifact_provenance = dict(provenance)
            if artifact_name == "fatband":
                artifact_provenance["band_path"] = [
                    {"coordinates": point.coordinates, "label": point.label,
                     "points_to_next": point.points_to_next}
                    for point in settings.band_path.points
                ]
                artifact_provenance["lattice_vectors_angstrom"] = structure.lattice_vectors_angstrom
            write_electronic_structure_artifact(artifact_path, dataset, provenance=artifact_provenance)
            outputs.append(str(artifact_path))
            electronic_artifacts[artifact_name] = str(artifact_path)
        summary = {
            "format": "molecular-lab-execution-summary/v1",
            "job_id": job_id,
            "task": task.value,
            "backend": result.backend,
            "backend_version": result.backend_version,
            "status": result.status.value,
            "message": result.message,
            "converged": result.converged,
            "total_energy": {"value": result.total_energy_ev, "unit": "eV"},
            "forces": {"values": result.forces_ev_per_angstrom, "unit": "eV/angstrom"},
            "stress": {"values": result.stress_gpa, "unit": "GPa"},
            "return_code": result.return_code,
            "optimized_structure_file": str(optimized_path) if optimized_path else None,
            "electronic_structure_artifacts": electronic_artifacts,
            "log_file": str(log),
            "settings_snapshot": job.settings_snapshot,
            "input_structure_file": job.structure_file,
        }
        summary_path.write_text(
            json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        if result.status is DFTExecutionStatus.CANCELLED:
            store.transition(job_id, JobStatus.CANCELLED, stage="Cancelled", exit_code=result.return_code,
                            error_message=result.message, output_files=tuple(outputs))
        elif result.status is DFTExecutionStatus.SUCCEEDED:
            store.transition(job_id, JobStatus.SUCCEEDED, stage="Completed",
                            exit_code=result.return_code, output_files=tuple(outputs))
        else:
            store.transition(job_id, JobStatus.FAILED, stage=result.status.value,
                            exit_code=result.return_code, error_message=result.message,
                            output_files=tuple(outputs))
        return result
    except Exception as exc:
        if store.get(job_id).status in (JobStatus.PREPARING, JobStatus.RUNNING):
            store.transition(job_id, JobStatus.FAILED, stage="Worker error",
                            error_message=f"{type(exc).__name__}: {exc}")
        raise


class _Signals(QObject):
    finished = Signal(str, bool, str)


class DFTJobWorker(QRunnable):
    def __init__(self, job_id, project_root, store):
        super().__init__()
        self.job_id = job_id
        self.project_root = str(project_root)
        self.store = store
        self.signals = _Signals()
        self.cancel_event = Event()
        self.setAutoDelete(True)

    def cancel(self):
        self.cancel_event.set()

    def run(self):
        try:
            result = execute_persisted_job(self.job_id, self.project_root, self.store, cancel_event=self.cancel_event)
            self.signals.finished.emit(self.job_id, result.succeeded, result.message)
        except Exception as exc:
            self.signals.finished.emit(self.job_id, False, f"{type(exc).__name__}: {exc}")
