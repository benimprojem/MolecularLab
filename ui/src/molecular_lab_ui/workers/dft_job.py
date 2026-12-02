"""Background worker for a single persisted DFT job."""
from pathlib import Path
import json
from PySide6.QtCore import QObject,QRunnable,Signal
from molecular_lab.calculations.dft_settings import DFTTask
from molecular_lab.calculations.execution import execute_dft_calculation,DFTExecutionStatus
from molecular_lab.calculations.settings_io import dft_settings_from_dict
from molecular_lab.jobs import JobStatus
from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab.structures.io import read_structure

def execute_persisted_job(job_id,project_root,store,*,executor=execute_dft_calculation):
    root=Path(project_root).resolve();job=store.get(job_id)
    if job.status is not JobStatus.QUEUED: raise ValueError("job must be queued")
    store.transition(job_id,JobStatus.PREPARING,stage="Validating snapshot")
    try:
        task=DFTTask(job.task)
        if task not in (DFTTask.SCF,DFTTask.RELAX,DFTTask.VC_RELAX): raise ValueError("worker supports SCF, RELAX and VC_RELAX only")
        structure_path=(root/job.structure_file).resolve()
        if not structure_path.is_relative_to(root): raise ValueError("structure path escapes project")
        structure=read_structure(structure_path)
        if not isinstance(structure,CrystalStructure): raise ValueError("DFT requires a crystal structure")
        settings=dft_settings_from_dict(job.settings_snapshot)
        if settings.task is not task: raise ValueError("task and settings snapshot mismatch")
        settings.validate_for_structure(structure)
        work=Path(job.working_directory).expanduser().resolve();work.mkdir(parents=True,exist_ok=True)
        log=work/"logs"/"execution.log";log.parent.mkdir(parents=True,exist_ok=True)
        store.transition(job_id,JobStatus.RUNNING,stage="DFT backend",log_file=str(log))
        result=executor(job.backend,structure,settings,working_directory=work,log_file=log)
        log.write_text(f"{result.backend} | {result.status.value}\n{result.message}\n\n{result.stdout or ''}\n\n{result.stderr or ''}",encoding="utf-8")
        summary=work/"execution-summary.json"
        summary.write_text(json.dumps({"format":"molecular-lab-execution-summary/v1","job_id":job_id,"backend":result.backend,"status":result.status.value,"message":result.message,"converged":result.converged,"total_energy_ev":result.total_energy_ev,"return_code":result.return_code,"backend_version":result.backend_version,"log_file":str(log)},indent=2,allow_nan=False)+"\n",encoding="utf-8")
        outputs=(str(summary),str(log))
        if result.status is DFTExecutionStatus.SUCCEEDED: store.transition(job_id,JobStatus.SUCCEEDED,stage="Completed",exit_code=result.return_code,output_files=outputs)
        else: store.transition(job_id,JobStatus.FAILED,stage=result.status.value,exit_code=result.return_code,error_message=result.message,output_files=outputs)
        return result
    except Exception as exc:
        if store.get(job_id).status in (JobStatus.PREPARING,JobStatus.RUNNING):
            store.transition(job_id,JobStatus.FAILED,stage="Worker error",error_message=f"{type(exc).__name__}: {exc}")
        raise

class _Signals(QObject): finished=Signal(str,bool,str)
class DFTJobWorker(QRunnable):
    def __init__(self,job_id,project_root,store):
        super().__init__();self.job_id=job_id;self.project_root=str(project_root);self.store=store;self.signals=_Signals();self.setAutoDelete(True)
    def run(self):
        try:
            result=execute_persisted_job(self.job_id,self.project_root,self.store)
            self.signals.finished.emit(self.job_id,result.succeeded,result.message)
        except Exception as exc: self.signals.finished.emit(self.job_id,False,f"{type(exc).__name__}: {exc}")
