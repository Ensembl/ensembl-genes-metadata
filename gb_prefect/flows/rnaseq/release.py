"""Gated Prefect orchestration for a complete transcriptomic track release.

The release contract is a JSON file produced by the planner. It contains paths
to immutable job records and manifests plus command argv templates for
DataChecks and JSON preparation. Each stage is a separate deployment; the
parent flow only advances when the preceding child and its release checks pass.
"""

from __future__ import annotations

import asyncio
import csv
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import uuid
from pathlib import Path
from typing import Any

from prefect import flow  # type: ignore
from prefect.deployments import run_deployment  # type: ignore


DEFAULT_RUN_TRACK_DEPLOYMENT = "RNAseq_track_preparation/RNAseq_track_preparation"
DEFAULT_AGGREGATE_DEPLOYMENT = (
    "RNAseq_aggregate_track_preparation/RNAseq_aggregate_track_preparation"
)
DEFAULT_ENA_DEPLOYMENT = "RNAseq_ena_submission/RNAseq_ena_submission"


def _load_release(path: str) -> dict[str, Any]:
    release = json.loads(Path(path).read_text(encoding="utf-8"))
    required = {
        "release_id", "run_track_job_file", "aggregate_track_job_file",
        "ena_job_file", "selected_runs", "run_to_tissue", "run_manifest",
        "aggregate_manifest", "chrom_sizes", "datacheck_command", "handover_command",
        "aggregate_datacheck_command", "release_datacheck_command",
        "run_report", "aggregate_report", "handover_json", "handover_report",
        "release_report", "stage_files", "lts_stage_dir",
    }
    missing = sorted(required - release.keys())
    if missing:
        raise ValueError(f"Release contract lacks fields: {', '.join(missing)}")
    release["release_contract_path"] = str(Path(path).resolve())
    return release


def _format_command(template: list[str], release: dict[str, Any], report_path: Path) -> list[str]:
    values = {key: str(value) for key, value in release.items() if isinstance(value, (str, Path))}
    values["report"] = str(report_path)
    return [part.format_map(values) for part in template]


def _run_check(command: list[str], label: str) -> None:
    result = subprocess.run(command, check=False, text=True, capture_output=True)
    print(f"{label} stdout:\\n{result.stdout}")
    if result.returncode:
        raise RuntimeError(
            f"{label} failed ({result.returncode}): {result.stderr or result.stdout}"
        )


async def _run_child(deployment: str, job_file: str, *, webin_user: str | None = None) -> Any:
    parameters: dict[str, Any] = {"job_file": job_file, "dry_run": False}
    if webin_user:
        parameters["webin_user"] = webin_user
    state = await asyncio.to_thread(
        run_deployment,
        name=deployment,
        parameters=parameters,
        timeout=None,
        wait_for_completion=True,
    )
    if state is None or not state.is_completed():
        raise RuntimeError(f"Child deployment {deployment} did not complete successfully: {state}")
    return state


def _stage_verified_files(release: dict[str, Any]) -> list[str]:
    destination = Path(release["lts_stage_dir"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        raise FileExistsError(f"LTS release staging destination already exists: {destination}")
    staging = Path(tempfile.mkdtemp(
        prefix=f".{destination.name}.partial-{uuid.uuid4().hex[:8]}-",
        dir=str(destination.parent),
    ))
    copied: list[Path] = []
    try:
        product_paths: set[str] = set()
        for key in ("run_manifest", "aggregate_manifest"):
            manifest_path = Path(release[key])
            with manifest_path.open(encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    track_file = row.get("track_file") or row.get("track_path") or row.get("path")
                    if track_file:
                        product_paths.add(track_file)
        contract_path = release.get("release_contract_path")
        explicit_files = list(release["stage_files"])
        if contract_path:
            explicit_files.append(contract_path)
        for raw_path in [*explicit_files, *sorted(product_paths)]:
            source = Path(raw_path)
            if not source.is_file():
                raise FileNotFoundError(f"Verified release file is missing: {source}")
            if str(source) in product_paths:
                target = staging / "tracks" / source.name
            else:
                target = staging / source.name
            target.parent.mkdir(parents=True, exist_ok=True)
            temporary = target.with_name(f".{target.name}.partial")
            shutil.copy2(source, temporary)
            os.replace(temporary, target)
            copied.append(target.relative_to(staging))
        checksums = {}
        for relative_path in copied:
            target = staging / relative_path
            digest = hashlib.sha256()
            with target.open("rb") as handle:
                for block in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(block)
            checksums[str(relative_path)] = digest.hexdigest()
        (staging / "release.complete").write_text(
            json.dumps({"release_id": release["release_id"], "files": checksums}, indent=2) + "\n",
            encoding="utf-8",
        )
        os.replace(staging, destination)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return [str(destination / path) for path in copied]


@flow(name="RNAseq_transcriptomic_release", log_prints=True)
async def rnaseq_transcriptomic_release_flow(
    release_file: str,
    run_track_deployment: str = DEFAULT_RUN_TRACK_DEPLOYMENT,
    aggregate_deployment: str = DEFAULT_AGGREGATE_DEPLOYMENT,
    ena_deployment: str = DEFAULT_ENA_DEPLOYMENT,
    webin_user: str | None = None,
) -> dict[str, Any]:
    """Run ENA + run tracks in parallel, then gate aggregates, JSON, and LTS staging."""
    release = _load_release(release_file)
    print(f"Starting transcriptomic release {release['release_id']}")

    # Submission and run-level tracks are independent products. Keep ENA in flight
    # while the run-level gate and aggregate stage proceed.
    run_task = asyncio.create_task(
        _run_child(run_track_deployment, release["run_track_job_file"])
    )
    ena_task = asyncio.create_task(
        _run_child(ena_deployment, release["ena_job_file"], webin_user=webin_user)
    )
    try:
        await run_task
        _run_check(
            _format_command(release["datacheck_command"], release, Path(release["run_report"])),
            "run-level DataChecks",
        )
        await _run_child(aggregate_deployment, release["aggregate_track_job_file"])
        _run_check(
            _format_command(release["aggregate_datacheck_command"], release, Path(release["aggregate_report"])),
            "aggregate DataChecks",
        )
        await ena_task
    except Exception:
        # Do not leave a child submission unobserved when an earlier gate fails.
        await asyncio.gather(ena_task, return_exceptions=True)
        raise
    _run_check(
        _format_command(release["handover_command"], release, Path(release["handover_report"])),
        "handover JSON generation",
    )
    _run_check(
        _format_command(release["release_datacheck_command"], release, Path(release["release_report"])),
        "final release DataChecks",
    )
    staged = _stage_verified_files(release)
    print("Validated bundle staged to LTS; human handover remains a separate review step.")
    return {"release_id": release["release_id"], "status": "staged_for_review", "staged_files": staged}
