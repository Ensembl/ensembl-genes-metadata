"""Prefect deployment entry point for one RNA-seq ENA submission job."""

import json
from pathlib import Path
from typing import Optional

from prefect import flow  # type: ignore
from prefect.runtime import flow_run  # type: ignore

from gb_prefect.models.evidence import EvidenceKind, EvidenceJob, EvidenceStatus, transition_state
from gb_prefect.models.pipeline_options import TaskRunOptions
from gb_prefect.pipelines.rnaseq_evidence import ena_submission_run
from gb_prefect.tasks.nextflow import run_nextflow_pipeline
from gb_prefect.tasks.rnaseq_cleanup import cleanup_nextflow_work_dir
from gb_prefect.utils.credentials_utils import resolve_webin_credentials
from gb_prefect.utils.enscode_utils import resolve_enscode


def _load_job(job_file: str) -> EvidenceJob:
    job = EvidenceJob.from_mapping(json.loads(Path(job_file).read_text(encoding="utf-8")))
    if job.kind is not EvidenceKind.ENA:
        raise ValueError(f"Job {job.job_id} is {job.kind.value}, expected ena")
    return job


@flow(name="RNAseq_ena_submission", log_prints=True, retries=1, retry_delay_seconds=120)
def rnaseq_ena_submission_flow(
    job_file: str,
    webin_user: str,
    enscode: Optional[str] = None,
    webin_secret_block: Optional[str] = None,
    dry_run: bool = False,
    create_artifact: bool = True,
):
    """Run one TEST or PROD ENA submission from a planner-generated JSON job record."""
    job = _load_job(job_file)
    flow_id = str(flow_run.id) if flow_run.id else None
    if not dry_run:
        transition_state(job, EvidenceStatus.RUNNING, flow_run_id=flow_id)
    try:
        credentials = resolve_webin_credentials(dry_run=dry_run, webin_secret_block=webin_secret_block)
        run = ena_submission_run(
            job,
            resolve_enscode(enscode, dry_run),
            webin_user,
            credentials.password if not dry_run else None,
        )
        result = run_nextflow_pipeline(run, TaskRunOptions(dry_run=dry_run, create_artifact=create_artifact))
    except Exception as err:
        if not dry_run:
            transition_state(job, EvidenceStatus.FAILED, flow_run_id=flow_id, error=str(err))
        raise
    if not dry_run:
        transition_state(job, EvidenceStatus.SUCCEEDED, flow_run_id=flow_id)
        try:
            cleanup_nextflow_work_dir(run)
        except Exception as err:  # cleanup failure must not invalidate completed submission outputs
            print(f"WARNING: Nextflow succeeded but its work directory needs manual cleanup: {err}")
    return result
