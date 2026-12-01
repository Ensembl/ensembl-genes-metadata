"""Prefect deployment entry point for tissue-group aggregate track preparation."""

from typing import Optional

from prefect import flow  # type: ignore

import json
from pathlib import Path

from gb_prefect.models.evidence import EvidenceJob, EvidenceKind
from gb_prefect.flows.rnaseq.track_preparation import rnaseq_track_preparation_flow


@flow(name="RNAseq_aggregate_track_preparation", log_prints=True)
def rnaseq_aggregate_track_preparation_flow(
    job_file: str,
    enscode: Optional[str] = None,
    dry_run: bool = False,
    create_artifact: bool = True,
):
    """Run the aggregate-specific Nextflow pipeline using a validated run manifest."""
    job = EvidenceJob.from_mapping(json.loads(Path(job_file).read_text(encoding="utf-8")))
    if job.kind is not EvidenceKind.TRACK or job.track_stage != "aggregate":
        raise ValueError(f"Job {job.job_id} must be a track job with track_stage='aggregate'")
    return rnaseq_track_preparation_flow(
        job_file=job_file,
        enscode=enscode,
        dry_run=dry_run,
        create_artifact=create_artifact,
        track_stage="aggregate",
    )
