"""Worker integration tests use a fake executor; no external solver is started."""
import json
import sys
from threading import Event
from dataclasses import replace
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
pytest.importorskip("PySide6")

from molecular_lab.calculations.dft_settings import (
    BandPath, BandPathPoint, DOSSettings, DFTCalculationSettings, DFTOutput,
    DFTTask, EnergyCutoff, KPointMesh, PseudopotentialReference,
)
from molecular_lab.calculations.execution import DFTExecutionResult, DFTExecutionStatus
from molecular_lab.calculations.settings_io import dft_settings_to_dict
from molecular_lab.jobs import CalculationJob, JobStatus, JobStore
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure
from molecular_lab.structures.io import read_structure, write_crystal_structure
from molecular_lab_ui.workers.dft_job import execute_persisted_job


def fixture(root):
    structure = CrystalStructure(
        "worker", ((4., 0., 0.), (0., 4., 0.), (0., 0., 4.)),
        (CrystalSite("C1", "C", (0., 0., 0.)),),
    )
    path = write_crystal_structure(structure, root / "structures" / "c.json")
    settings = DFTCalculationSettings(
        task=DFTTask.SCF, exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(400), kpoint_mesh=KPointMesh((2, 2, 2)),
        pseudopotentials={"C": PseudopotentialReference("C", "C.upf", "PBE", "fixture")},
        requested_outputs=(DFTOutput.TOTAL_ENERGY,),
    )
    job = CalculationJob.create(
        name="mock", backend="qe", task="scf",
        structure_file=path.relative_to(root).as_posix(),
        working_directory=str(root / "calc"),
        settings_snapshot=dft_settings_to_dict(settings), job_id="job",
    )
    store = JobStore(root)
    store.create(job)
    store.transition("job", JobStatus.QUEUED)
    return store, job


def test_worker_persists_full_result_and_marks_success(tmp_path):
    store, job = fixture(tmp_path)
    fixture_structure = read_structure(tmp_path / "structures" / "c.json")

    def fake(*args, working_directory, log_file):
        assert Path(working_directory).is_dir()
        return DFTExecutionResult(
            "qe", DFTExecutionStatus.SUCCEEDED, "mock success",
            total_energy_ev=-4.2, converged=True, return_code=0,
            stdout="mock stdout", optimized_structure=fixture_structure,
            forces_ev_per_angstrom=((0.1, 0.0, -0.1),),
            stress_gpa=((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
        )

    result = execute_persisted_job("job", tmp_path, store, executor=fake)
    final = store.get("job")
    assert result.succeeded and final.status is JobStatus.SUCCEEDED
    assert "mock stdout" in Path(final.log_file).read_text()
    summary = json.loads(Path(final.output_files[1]).read_text())
    assert summary["total_energy"]["value"] == -4.2
    assert summary["total_energy"]["unit"] == "eV"
    assert summary["forces"]["unit"] == "eV/angstrom"
    assert summary["stress"]["unit"] == "GPa"
    assert Path(summary["optimized_structure_file"]).is_file()
    assert len(final.output_files) == 3


def test_worker_rejects_unsupported_task_and_marks_failure(tmp_path):
    _store, job = fixture(tmp_path)
    unsupported = replace(job, task="vibrations", settings_snapshot={}, status=JobStatus.CREATED)
    other = JobStore(tmp_path / "other")
    other.create(unsupported)
    other.transition("job", JobStatus.QUEUED)
    with pytest.raises(ValueError, match="vibrations"):
        execute_persisted_job("job", tmp_path / "other", other)
    assert other.get("job").status is JobStatus.FAILED


@pytest.mark.parametrize("task", (DFTTask.BANDS, DFTTask.DOS))
def test_worker_allows_gpaw_bands_and_dos(tmp_path, task):
    _store, job = fixture(tmp_path)
    common = dict(
        task=task, exchange_correlation="PBE", energy_cutoff=EnergyCutoff(400),
        kpoint_mesh=KPointMesh((2, 2, 2)),
        pseudopotentials={"C": PseudopotentialReference("C", "C.upf", "PBE", "fixture")},
    )
    if task is DFTTask.BANDS:
        settings = DFTCalculationSettings(
            **common, band_path=BandPath((
                BandPathPoint((0., 0., 0.), "G", 1),
                BandPathPoint((0.5, 0., 0.), "X", 0),
            )), requested_outputs=(DFTOutput.BAND_STRUCTURE,),
        )
    else:
        settings = DFTCalculationSettings(
            **common, dos=DOSSettings(-5., 5., points=101, broadening_ev=0.1),
            requested_outputs=(DFTOutput.DENSITY_OF_STATES,),
        )
    root = tmp_path / task.value
    structure = read_structure(tmp_path / "structures" / "c.json")
    structure_path = write_crystal_structure(structure, root / "structures" / "c.json")
    other = JobStore(root)
    gpaw_job = replace(
        job, backend="gpaw", task=task.value,
        structure_file=structure_path.relative_to(root).as_posix(),
        working_directory=str(root / "calc"),
        settings_snapshot=dft_settings_to_dict(settings), status=JobStatus.CREATED,
    )
    other.create(gpaw_job)
    other.transition("job", JobStatus.QUEUED)

    def fake(backend, structure, received, *, working_directory, log_file):
        assert backend == "gpaw"
        assert received.task is task
        return DFTExecutionResult("gpaw", DFTExecutionStatus.SUCCEEDED, "mock GPAW result", converged=True)

    result = execute_persisted_job("job", root, other, executor=fake)
    assert result.succeeded
    assert other.get("job").status is JobStatus.SUCCEEDED



def test_worker_persists_user_cancellation_before_solver_start(tmp_path):
    store, _job = fixture(tmp_path)
    cancel = Event()
    cancel.set()

    def forbidden_executor(*args, **kwargs):
        raise AssertionError("solver must not start after cancellation")

    result = execute_persisted_job(
        "job", tmp_path, store, executor=forbidden_executor,
        cancel_event=cancel,
    )
    final = store.get("job")
    assert result.status is DFTExecutionStatus.CANCELLED
    assert final.status is JobStatus.CANCELLED
    assert "before solver execution" in final.error_message.lower()



def test_worker_includes_gpaw_checkpoint_in_cancelled_job_outputs(tmp_path):
    store, _job = fixture(tmp_path)
    work = tmp_path / "calc"

    def fake(backend, structure, settings, *, working_directory, log_file):
        checkpoint = Path(working_directory) / "logs" / "gpaw-restart.gpw"
        checkpoint.parent.mkdir(parents=True, exist_ok=True)
        checkpoint.write_text("restart data", encoding="utf-8")
        return DFTExecutionResult(
            "gpaw", DFTExecutionStatus.CANCELLED,
            f"Cancelled at safe point; checkpoint: {checkpoint}",
        )

    result = execute_persisted_job("job", tmp_path, store, executor=fake)
    final = store.get("job")
    assert result.status is DFTExecutionStatus.CANCELLED
    assert final.status is JobStatus.CANCELLED
    assert any(path.endswith("gpaw-restart.gpw") for path in final.output_files)
    checkpoint = next(Path(path) for path in final.output_files if path.endswith("gpaw-restart.gpw"))
    assert checkpoint.read_text(encoding="utf-8") == "restart data"
