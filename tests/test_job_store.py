"""Persistent job store lifecycle and atomic JSON round-trip tests."""
import json
import pytest
from molecular_lab.jobs import CalculationJob,JobStatus,JobStore,JOB_STORE_FORMAT

def sample_job():
    return CalculationJob.create(name="SCF test",backend="qe",task="scf",structure_file="structures/cell.json",
        working_directory="calculations/job-001",settings_snapshot={"cutoff_ev":400,"kmesh":[4,4,4]},job_id="job-001")

def test_job_lifecycle_persists_across_store_instances(tmp_path):
    store=JobStore(tmp_path)
    job=store.create(sample_job())
    assert job.status is JobStatus.CREATED
    store.transition(job.job_id,JobStatus.QUEUED)
    store.transition(job.job_id,JobStatus.PREPARING,stage="input preparation")
    store.transition(job.job_id,JobStatus.RUNNING,stage="pw.x",progress_percent=25,log_file="logs/pw.log")
    done=store.transition(job.job_id,JobStatus.SUCCEEDED,exit_code=0,output_files=("results/scf.json",))
    assert done.progress_percent==100
    loaded=JobStore(tmp_path).get(job.job_id)
    assert loaded==done
    assert loaded.settings_snapshot=={"cutoff_ev":400,"kmesh":[4,4,4]}

def test_invalid_job_transitions_and_progress_are_rejected(tmp_path):
    store=JobStore(tmp_path)
    job=store.create(sample_job())
    with pytest.raises(ValueError,match="invalid job transition"):
        job.transition(JobStatus.RUNNING)
    with pytest.raises(ValueError,match="progress_percent"):
        job.transition(JobStatus.QUEUED,progress_percent=101)
    queued=store.transition(job.job_id,JobStatus.QUEUED)
    cancelled=store.transition(queued.job_id,JobStatus.CANCELLED)
    with pytest.raises(ValueError,match="invalid job transition"):
        cancelled.transition(JobStatus.RUNNING)

def test_job_store_rejects_unknown_format(tmp_path):
    path=tmp_path/".molecular-lab"/"jobs.json"
    path.parent.mkdir()
    path.write_text(json.dumps({"format":"future","jobs":[]}))
    with pytest.raises(ValueError,match="unsupported or malformed"):
        JobStore(tmp_path).list_jobs()
