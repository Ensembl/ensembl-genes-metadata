"""Explicitly review-gated cleanup of staged RNA-seq BAM copies."""

import json
from pathlib import Path

from prefect import flow  # type: ignore

from gb_prefect.models.evidence import EvidenceJob
from gb_prefect.tasks.rnaseq_cleanup import cleanup_reviewed_staged_inputs


def _load_job(job_file: str) -> EvidenceJob:
    return EvidenceJob.from_mapping(json.loads(Path(job_file).read_text(encoding="utf-8")))


@flow(name="RNAseq_reviewed_staging_cleanup", log_prints=True)
def rnaseq_reviewed_staging_cleanup_flow(
    track_job_file: str,
    ena_job_file: str,
    reviewed: bool = False,
) -> None:
    """Remove staged BAMs only after a human has reviewed both job outputs.

    Set ``reviewed=True`` only after confirming the track outputs and ENA submission artifacts.
    Both job state files must independently report success; source ``/lts`` BAMs are never
    removed by this flow.
    """
    track_job = _load_job(track_job_file)
    ena_job = _load_job(ena_job_file)
    cleanup_reviewed_staged_inputs(track_job, ena_job, reviewed)
