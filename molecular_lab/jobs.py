"""Persistent calculation job records and lifecycle transitions (no process execution)."""
from __future__ import annotations
import json
import threading
from dataclasses import dataclass,field,replace
from datetime import datetime,timezone
from enum import Enum
from pathlib import Path
from typing import Any
from uuid import uuid4

JOB_STORE_FORMAT="molecular-lab-job-store/v1"

def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")

class JobStatus(str,Enum):
    CREATED="created"
    QUEUED="queued"
    PREPARING="preparing"
    RUNNING="running"
    SUCCEEDED="succeeded"
    FAILED="failed"
    CANCELLED="cancelled"

_TERMINAL={JobStatus.SUCCEEDED,JobStatus.FAILED,JobStatus.CANCELLED}
_ALLOWED={
    JobStatus.CREATED:{JobStatus.QUEUED,JobStatus.CANCELLED},
    JobStatus.QUEUED:{JobStatus.PREPARING,JobStatus.FAILED,JobStatus.CANCELLED},
    JobStatus.PREPARING:{JobStatus.RUNNING,JobStatus.FAILED,JobStatus.CANCELLED},
    JobStatus.RUNNING:{JobStatus.SUCCEEDED,JobStatus.FAILED,JobStatus.CANCELLED},
    JobStatus.SUCCEEDED:set(),JobStatus.FAILED:set(),JobStatus.CANCELLED:set(),
}

@dataclass(frozen=True,slots=True)
class CalculationJob:
    job_id: str
    name: str
    backend: str
    task: str
    structure_file: str
    working_directory: str
    settings_snapshot: dict[str,Any]=field(default_factory=dict)
    status: JobStatus=JobStatus.CREATED
    created_at: str=field(default_factory=_utc_now)
    updated_at: str=field(default_factory=_utc_now)
    stage: str=""
    progress_percent: int|None=None
    exit_code: int|None=None
    error_message: str=""
    log_file: str=""
    output_files: tuple[str,...]=()

    def __post_init__(self):
        for key in ("job_id","name","backend","task","structure_file","working_directory"):
            value=getattr(self,key)
            if not isinstance(value,str) or not value.strip():
                raise ValueError(f"{key} must be a non-empty string")
        if not isinstance(self.status,JobStatus):
            object.__setattr__(self,"status",JobStatus(self.status))
        if self.progress_percent is not None and (
            isinstance(self.progress_percent,bool) or not isinstance(self.progress_percent,int)
            or not 0<=self.progress_percent<=100
        ):
            raise ValueError("progress_percent must be an integer from 0 to 100 or None")
        try:
            snapshot=json.loads(json.dumps(self.settings_snapshot,allow_nan=False))
        except (TypeError,ValueError) as exc:
            raise ValueError(f"settings_snapshot must be JSON-compatible: {exc}") from exc
        object.__setattr__(self,"settings_snapshot",snapshot)
        object.__setattr__(self,"output_files",tuple(self.output_files))

    @classmethod
    def create(cls,*,name:str,backend:str,task:str,structure_file:str,working_directory:str,
               settings_snapshot:dict[str,Any]|None=None,job_id:str|None=None) -> "CalculationJob":
        return cls(job_id=job_id or uuid4().hex,name=name,backend=backend,task=task,
                   structure_file=structure_file,working_directory=working_directory,
                   settings_snapshot=settings_snapshot or {})

    def transition(self,target:JobStatus|str,*,stage:str|None=None,progress_percent:int|None=None,
                   exit_code:int|None=None,error_message:str|None=None,log_file:str|None=None,
                   output_files:tuple[str,...]|None=None) -> "CalculationJob":
        target=JobStatus(target)
        if target not in _ALLOWED[self.status]:
            raise ValueError(f"invalid job transition: {self.status.value} -> {target.value}")
        progress=self.progress_percent if progress_percent is None else progress_percent
        if target is JobStatus.SUCCEEDED and progress is None:
            progress=100
        return replace(self,status=target,updated_at=_utc_now(),
            stage=self.stage if stage is None else stage,
            progress_percent=progress,
            exit_code=self.exit_code if exit_code is None else exit_code,
            error_message=self.error_message if error_message is None else error_message,
            log_file=self.log_file if log_file is None else log_file,
            output_files=self.output_files if output_files is None else tuple(output_files))

    def to_dict(self) -> dict[str,Any]:
        return {"job_id":self.job_id,"name":self.name,"backend":self.backend,"task":self.task,
            "structure_file":self.structure_file,"working_directory":self.working_directory,
            "settings_snapshot":self.settings_snapshot,"status":self.status.value,
            "created_at":self.created_at,"updated_at":self.updated_at,"stage":self.stage,
            "progress_percent":self.progress_percent,"exit_code":self.exit_code,
            "error_message":self.error_message,"log_file":self.log_file,"output_files":list(self.output_files)}

    @classmethod
    def from_dict(cls,data:dict[str,Any]) -> "CalculationJob":
        try:
            return cls(**{**data,"status":JobStatus(data["status"]),"output_files":tuple(data.get("output_files",()))})
        except (KeyError,TypeError,ValueError) as exc:
            raise ValueError(f"invalid calculation job record: {exc}") from exc

class JobStore:
    """Single-process JSON job store with atomic file replacement."""
    def __init__(self,project_root:str|Path):
        self.project_root=Path(project_root).expanduser().resolve()
        self.path=self.project_root/".molecular-lab"/"jobs.json"
        self._lock=threading.RLock()

    def list_jobs(self) -> tuple[CalculationJob,...]:
        with self._lock:
            data=self._read()
            return tuple(sorted(data,key=lambda job:job.created_at,reverse=True))

    def get(self,job_id:str) -> CalculationJob:
        with self._lock:
            for job in self._read():
                if job.job_id==job_id:return job
        raise KeyError(job_id)

    def create(self,job:CalculationJob) -> CalculationJob:
        if job.status is not JobStatus.CREATED:
            raise ValueError("new jobs must start in CREATED status")
        with self._lock:
            jobs=self._read()
            if any(existing.job_id==job.job_id for existing in jobs):
                raise ValueError(f"job ID already exists: {job.job_id}")
            jobs.append(job)
            self._write(jobs)
        return job

    def transition(self,job_id:str,target:JobStatus|str,**updates) -> CalculationJob:
        with self._lock:
            jobs=self._read()
            for index,job in enumerate(jobs):
                if job.job_id==job_id:
                    updated=job.transition(target,**updates)
                    jobs[index]=updated
                    self._write(jobs)
                    return updated
        raise KeyError(job_id)

    def _read(self) -> list[CalculationJob]:
        if not self.path.exists():return []
        try:data=json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError,json.JSONDecodeError) as exc:raise ValueError(f"cannot read job store: {exc}") from exc
        if not isinstance(data,dict) or data.get("format")!=JOB_STORE_FORMAT or not isinstance(data.get("jobs"),list):
            raise ValueError(f"unsupported or malformed job store; expected {JOB_STORE_FORMAT}")
        return [CalculationJob.from_dict(item) for item in data["jobs"]]

    def _write(self,jobs:list[CalculationJob]) -> None:
        self.path.parent.mkdir(parents=True,exist_ok=True)
        payload={"format":JOB_STORE_FORMAT,"jobs":[job.to_dict() for job in jobs]}
        temporary=self.path.with_suffix(".json.tmp")
        temporary.write_text(json.dumps(payload,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
        temporary.replace(self.path)
