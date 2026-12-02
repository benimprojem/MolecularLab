"""Worker integration tests use a fake executor; no external solver is started."""
import json,sys
from pathlib import Path
import pytest
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/"ui"/"src"))
pytest.importorskip("PySide6")
from molecular_lab.calculations.dft_settings import DFTCalculationSettings,DFTOutput,DFTTask,EnergyCutoff,KPointMesh,PseudopotentialReference
from molecular_lab.calculations.execution import DFTExecutionResult,DFTExecutionStatus
from molecular_lab.calculations.settings_io import dft_settings_to_dict
from molecular_lab.jobs import CalculationJob,JobStatus,JobStore
from molecular_lab.structures.crystal import CrystalSite,CrystalStructure
from molecular_lab.structures.io import write_crystal_structure
from molecular_lab_ui.workers.dft_job import execute_persisted_job

def fixture(root):
    structure=CrystalStructure("worker",((4.,0.,0.),(0.,4.,0.),(0.,0.,4.)),(CrystalSite("C1","C",(0.,0.,0.)),))
    path=write_crystal_structure(structure,root/"structures"/"c.json")
    settings=DFTCalculationSettings(task=DFTTask.SCF,exchange_correlation="PBE",energy_cutoff=EnergyCutoff(400),kpoint_mesh=KPointMesh((2,2,2)),pseudopotentials={"C":PseudopotentialReference("C","C.upf","PBE","fixture")},requested_outputs=(DFTOutput.TOTAL_ENERGY,))
    job=CalculationJob.create(name="mock",backend="qe",task="scf",structure_file=path.relative_to(root).as_posix(),working_directory=str(root/"calc"),settings_snapshot=dft_settings_to_dict(settings),job_id="job")
    store=JobStore(root);store.create(job);store.transition("job",JobStatus.QUEUED);return store,job

def test_worker_writes_result_and_marks_success(tmp_path):
    store,job=fixture(tmp_path)
    def fake(*args,working_directory,log_file):
        assert Path(working_directory).is_dir()
        return DFTExecutionResult("qe",DFTExecutionStatus.SUCCEEDED,"mock success",total_energy_ev=-4.2,converged=True,return_code=0,stdout="mock stdout")
    result=execute_persisted_job("job",tmp_path,store,executor=fake)
    final=store.get("job")
    assert result.succeeded and final.status is JobStatus.SUCCEEDED
    assert "mock stdout" in Path(final.log_file).read_text()
    assert json.loads(Path(final.output_files[0]).read_text())["total_energy_ev"]==-4.2

def test_worker_rejects_unsupported_task_and_marks_failure(tmp_path):
    store,job=fixture(tmp_path)
    from dataclasses import replace
    unsupported=replace(job,task="bands",settings_snapshot={},status=JobStatus.CREATED)
    other=JobStore(tmp_path/"other");other.create(unsupported);other.transition("job",JobStatus.QUEUED)
    with pytest.raises(ValueError,match="SCF, RELAX and VC_RELAX"):execute_persisted_job("job",tmp_path/"other",other)
    assert other.get("job").status is JobStatus.FAILED
