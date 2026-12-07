"""Facts about the flow run that survive a retry, unlike "now".

A retry on a later day keeps the same inputs and folder, so Nextflow can -resume.
"""

from datetime import datetime

from prefect.runtime import flow_run  # type: ignore


def run_start() -> datetime:
    """The flow run's first expected start, local naive time; unchanged on a retry. Outside a run: now."""
    return datetime.fromtimestamp(flow_run.scheduled_start_time.timestamp())


def run_name_suffix() -> str:
    """Return "_<flow run name>", unique per run and kept on a retry; "" outside a flow run."""
    name = flow_run.name
    return f"_{name}" if name else ""


def is_retry() -> bool:
    """True if this flow run has run before (automatic or UI retry)."""
    return (flow_run.run_count or 0) > 1
