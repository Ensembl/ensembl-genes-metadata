"""Prefect flow for the daily registry annotation-status synchronisation."""

from __future__ import annotations

import importlib
import json
import os
import sys
from pathlib import Path
from typing import Any

from prefect import flow
from prefect.artifacts import create_markdown_artifact
from prefect.blocks.system import Secret
from prefect.runtime import flow_run as prefect_flow_run


def _load_db_config(block_name: str) -> Any:
    """Load and validate one MySQLConfig from a Prefect Secret block."""
    value = Secret.load(block_name).get()
    if not isinstance(value, dict):
        raise TypeError(f"Secret block '{block_name}' must contain a JSON object")

    required = {"host", "user", "password", "port", "database"}
    missing = required.difference(value)
    if missing:
        raise ValueError(f"Secret block '{block_name}' is missing: {', '.join(sorted(missing))}")

    script_dir = Path(__file__).resolve().parents[2] / "src" / "python" / "registry_status_update"
    if str(script_dir) not in sys.path:
        sys.path.insert(0, str(script_dir))
    update_annotation_status = importlib.import_module("update_annotation_status")
    return update_annotation_status.MySQLConfig(
        host=value["host"],
        user=value["user"],
        password=value["password"],
        port=int(value["port"]),
        database=value["database"],
    )


def _load_db_config_file(path: str, password_required: bool = True) -> Any:
    """Load one MySQLConfig from a JSON file available to the worker."""
    with open(path, encoding="utf-8") as credentials_file:
        value = json.load(credentials_file)
    if not isinstance(value, dict):
        raise TypeError(f"Credential file '{path}' must contain a JSON object")

    required = {"host", "user", "port", "database"}
    if password_required:
        required.add("password")
    missing = required.difference(value)
    if missing:
        raise ValueError(f"Credential file '{path}' is missing: {', '.join(sorted(missing))}")

    script_dir = Path(__file__).resolve().parents[2] / "src" / "python" / "registry_status_update"
    if str(script_dir) not in sys.path:
        sys.path.insert(0, str(script_dir))
    update_annotation_status = importlib.import_module("update_annotation_status")
    return update_annotation_status.MySQLConfig(
        host=value["host"],
        user=value["user"],
        password=value.get("password"),
        port=int(value["port"]),
        database=value["database"],
    )


def _load_registry_config_file(path: str) -> tuple[Any, Any]:
    """Load read and write registry configs from one JSON file."""
    with open(path, encoding="utf-8") as credentials_file:
        value = json.load(credentials_file)
    if not isinstance(value, dict):
        raise TypeError(f"Credential file '{path}' must contain a JSON object")

    required = {"host", "user_r", "user_w", "password", "port", "database"}
    missing = required.difference(value)
    if missing:
        raise ValueError(f"Credential file '{path}' is missing: {', '.join(sorted(missing))}")

    script_dir = Path(__file__).resolve().parents[2] / "src" / "python" / "registry_status_update"
    if str(script_dir) not in sys.path:
        sys.path.insert(0, str(script_dir))
    update_annotation_status = importlib.import_module("update_annotation_status")

    registry_read_db = update_annotation_status.MySQLConfig(
        host=value["host"],
        user=value["user_r"],
        password=None,
        port=int(value["port"]),
        database=value["database"],
    )
    registry_write_db = update_annotation_status.MySQLConfig(
        host=value["host"],
        user=value["user_w"],
        password=value["password"],
        port=int(value["port"]),
        database=value["database"],
    )
    return registry_read_db, registry_write_db


def _publish_update_artifact(result: dict[str, Any], test: bool, log_file: str | None) -> None:
    """Publish changed rows so they are visible from the Prefect UI."""
    status_updates = result.get("status_updates")
    method_updates = result.get("method_updates")
    status_count = len(status_updates) if status_updates is not None else 0
    method_count = len(method_updates) if method_updates is not None else 0

    status_text = status_updates.to_string(index=False) if status_count else "No status updates."
    method_text = method_updates.to_string(index=False) if method_count else "No method updates."
    mode = "would be updated" if test else "updated"
    markdown = f"""# Registry annotation-status update

**Mode:** {"test / no writes" if test else "apply updates"}

**Status rows {mode}:** {status_count}  
**Method rows {mode}:** {method_count}

**Log file:** `{log_file or "not specified"}`

## Status updates

```text
{status_text}
```

## Annotation-method updates

```text
{method_text}
```
"""
    create_markdown_artifact(
        key="registry-annotation-status-update",
        description="Registry annotation-status updates and test-mode preview",
        markdown=markdown,
    )


def _cleanup_successful_slurm_files(slurm_working_dir: str | None) -> None:
    """Remove only this successful run's Slurm script and output files."""
    job_id = os.environ.get("SLURM_JOB_ID")
    if not job_id:
        return

    directory = Path(slurm_working_dir or Path.cwd()).resolve()
    flow_run_id = str(prefect_flow_run.id)
    filenames = [f"slurm_{job_id}.out", f"slurm_{job_id}.err"]
    filenames.append(f"slurm_cli_{flow_run_id}.sh")

    for filename in filenames:
        path = directory / filename
        try:
            path.unlink(missing_ok=True)
        except OSError as exc:
            print(f"Could not remove successful Slurm file {path}: {exc}")


@flow(name="daily-registry-annotation-status", log_prints=True)
def registry_annotation_status_flow(
    test: bool = False,
    apply_method: bool = False,
    registry_credentials_file: str | None = None,
    production_credentials_file: str | None = None,
    log_file: str | None = None,
    slurm_working_dir: str | None = None,
) -> None:
    """Synchronise production annotation statuses into the registry.

    Credentials are read at run time from worker-visible JSON files. Set
    ``test=True`` for a no-write verification run.
    """
    script_dir = Path(__file__).resolve().parents[2] / "src" / "python" / "registry_status_update"
    if str(script_dir) not in sys.path:
        sys.path.insert(0, str(script_dir))
    update_annotation_status = importlib.import_module("update_annotation_status")

    if registry_credentials_file and production_credentials_file:
        registry_read_db, registry_write_db = _load_registry_config_file(registry_credentials_file)
        production_db = _load_db_config_file(production_credentials_file, password_required=False)
    elif registry_credentials_file or production_credentials_file:
        raise ValueError("Pass both registry and production credential file paths, or neither")
    else:
        registry_read_db = _load_db_config("gb-registry-status-registry-db")
        registry_write_db = _load_db_config("gb-registry-status-registry-db")
        production_db = _load_db_config("gb-registry-status-production-db")
    result = update_annotation_status.main(
        registry_read_db, registry_write_db, production_db, test, apply_method, log_file
    )
    _publish_update_artifact(result, test, log_file)
    _cleanup_successful_slurm_files(slurm_working_dir)


if __name__ == "__main__":
    registry_annotation_status_flow()
