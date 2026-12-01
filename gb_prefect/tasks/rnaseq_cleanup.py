"""Guarded cleanup operations for RNA-seq Nextflow work and staged inputs."""

import shutil
from pathlib import Path

from prefect import task  # type: ignore

from gb_prefect.models.evidence import EvidenceJob, EvidenceKind, EvidenceStatus, read_state
from gb_prefect.models.nextflow import NextflowRun


@task(log_prints=True)
def cleanup_nextflow_work_dir(run: NextflowRun) -> None:
    """Remove only this run's dedicated ``<outdir>/work`` directory after success."""
    if not run.work_dir:
        print(f"No dedicated work directory configured for {run.name}; nothing to clean")
        return

    outdir = Path(run.outdir).resolve()
    work_dir = Path(run.work_dir)
    if work_dir.name != "work" or work_dir.resolve().parent != outdir:
        raise ValueError(f"Refusing to clean non-isolated Nextflow work directory: {work_dir}")
    if work_dir.is_symlink():
        raise ValueError(f"Refusing to clean symlinked Nextflow work directory: {work_dir}")
    if not work_dir.exists():
        print(f"Nextflow work directory already absent: {work_dir}")
        return
    try:
        shutil.rmtree(work_dir)
        print(f"Removed successful Nextflow work directory: {work_dir}")
    except OSError as err:
        print(f"WARNING: could not remove successful work directory {work_dir}: {err}")


@task(log_prints=True)
def cleanup_reviewed_staged_inputs(
    track_job: EvidenceJob,
    ena_job: EvidenceJob,
    reviewed: bool,
) -> None:
    """Remove one GCA's isolated staged BAM copies after both outputs are reviewed."""
    if not reviewed:
        raise ValueError("Staged-input cleanup requires reviewed=True after output review")
    if track_job.kind is not EvidenceKind.TRACK or ena_job.kind is not EvidenceKind.ENA:
        raise ValueError("Provide one track job and one ENA job")
    if track_job.gca_accession != ena_job.gca_accession:
        raise ValueError("Track and ENA jobs must refer to the same GCA")
    for job in (track_job, ena_job):
        status = read_state(job).get("status")
        if status != EvidenceStatus.SUCCEEDED.value:
            raise ValueError(f"Job {job.job_id} is {status!r}; both jobs must have succeeded")

    if not track_job.lts_stage_dir:
        raise ValueError(f"Track job {track_job.job_id} has no lts_stage_dir")
    stage_dir = Path(track_job.lts_stage_dir)
    if not stage_dir.is_absolute() or stage_dir.name != track_job.gca_accession:
        raise ValueError(
            "Staged inputs must use an absolute, per-GCA directory named "
            f"{track_job.gca_accession}: {stage_dir}"
        )
    resolved = stage_dir.resolve()
    lts_root = Path("/lts").resolve()
    if resolved == Path(resolved.anchor) or resolved == lts_root or lts_root in resolved.parents:
        raise ValueError(f"Refusing to remove source or root directory: {resolved}")
    if stage_dir.is_symlink():
        raise ValueError(f"Refusing to remove symlinked staged-input directory: {stage_dir}")
    if not resolved.exists():
        print(f"Staged-input directory already absent: {resolved}")
        return
    try:
        shutil.rmtree(resolved)
        print(f"Removed reviewed staged inputs for {track_job.gca_accession}: {resolved}")
    except OSError as err:
        print(f"WARNING: could not remove staged inputs {resolved}: {err}")
