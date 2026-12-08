import time
from typing import Any, Dict, List, Optional, Tuple

import httpx
from prefect import task  # type: ignore
from prefect.client.orchestration import get_client  # type: ignore
from prefect.client.schemas.filters import (  # type: ignore
    DeploymentFilter,
    DeploymentFilterId,
    FlowRunFilter,
    FlowRunFilterState,
    FlowRunFilterStateType,
)
from prefect.client.schemas.objects import StateType  # type: ignore
from prefect.deployments import run_deployment  # type: ignore
from prefect.exceptions import ObjectNotFound  # type: ignore
from prefect.runtime import flow_run  # type: ignore

from gb_metadata.update_busco_events import claim_busco, get_busco_status, release_busco_claim
from gb_prefect.utils.credentials_utils import PipelineCredentials

# Attempts at triggering one run, and the wait between them. Every attempt uses the same
# idempotency key, so a retry after a lost response returns the run already created instead of
# creating a second one.
TRIGGER_ATTEMPTS = 3
TRIGGER_RETRY_WAIT_SECONDS = 5


def _no_run_created(error: Exception) -> bool:
    """True if error proves no run was created: no such deployment, or a 4xx other than timeout/rate limit.

    After anything else (lost connection, timeout, 5xx) the run may exist.
    """
    if isinstance(error, ObjectNotFound):
        return True
    if isinstance(error, httpx.HTTPStatusError):
        code = error.response.status_code
        return 400 <= code < 500 and code not in (408, 429)
    return False


def _trigger_run(
    deployment_name: str, parameters: Dict[str, Any], idempotency_key: str
) -> Tuple[Optional[Exception], bool]:
    """Trigger one run, retrying with the same idempotency_key. Returns (error, run_may_exist).

    (None, True) on success; run_may_exist is False only if the error proves no run was created.
    """
    error: Optional[Exception] = None
    for attempt in range(1, TRIGGER_ATTEMPTS + 1):
        try:
            run_deployment(
                name=deployment_name, parameters=parameters, timeout=0, idempotency_key=idempotency_key
            )
            return None, True
        except Exception as err:  # pylint: disable=broad-exception-caught
            error = err
            if _no_run_created(err):
                return err, False
            print(f"Trigger attempt {attempt}/{TRIGGER_ATTEMPTS} failed: {err!r}")
            if attempt < TRIGGER_ATTEMPTS:
                time.sleep(TRIGGER_RETRY_WAIT_SECONDS)
    return error, True


@task(log_prints=True)
def get_free_slots(deployment_name: str) -> int:
    """Return how many more runs of deployment_name ("flow_name/deployment_name") its work pool can take.

    That is concurrency_limit minus active slots minus waiting runs, which the pool itself doesn't count.
    Raises if the pool has no concurrency_limit, to avoid flooding the cluster.
    """
    with get_client(sync_client=True) as client:
        deployment = client.read_deployment_by_name(deployment_name)
        pool_name = deployment.work_pool_name
        if not pool_name:
            raise ValueError(f"Deployment '{deployment_name}' has no work pool.")
        status = client.read_work_pool_concurrency_status(pool_name)
        waiting = client.count_flow_runs(
            deployment_filter=DeploymentFilter(id=DeploymentFilterId(any_=[deployment.id])),
            flow_run_filter=FlowRunFilter(
                state=FlowRunFilterState(type=FlowRunFilterStateType(any_=[StateType.SCHEDULED]))
            ),
        )

    if status.concurrency_limit is None:
        raise ValueError(
            f"Work pool '{pool_name}' has no concurrency_limit set -- automatic dispatch "
            "refuses to run without one."
        )

    free = max(status.concurrency_limit - status.active_slots - waiting, 0)
    print(
        f"Pool '{pool_name}' (for {deployment_name}): {status.active_slots}/"
        f"{status.concurrency_limit} slots active, {waiting} run(s) waiting to start, {free} free"
    )
    return free


@task(log_prints=True)
def dispatch_rows(  # pylint: disable=too-many-arguments,too-many-positional-arguments
    rows: List[Dict[str, str]],
    db_params: Dict[str, Any],
    force: bool,
    dry_run: bool,
    deployment_name: str,
    update_registry: bool = False,
    post_run_cleanup: bool = False,
    metadata_secret_block: Optional[str] = None,
    credentials: Optional[PipelineCredentials] = None,
) -> Dict[str, List[str]]:
    """Trigger deployment_name for each row {gca, taxon_id, busco_dataset} not done or in_progress.

    force: trigger those too.
    update_registry: claim each GCA (in_progress) before triggering, and have its run load the results.
        Skipped if its status changed meanwhile, so two dispatchers can't run it twice. If the trigger
        fails, the claim is released only when no run can exist. No status row: triggered unclaimed.
    post_run_cleanup: passed to each run (see busco_gca_flow).
    metadata_secret_block, credentials: passed to each run, so it writes to the same DB; explicit
        credentials are stored there as a visible parameter.
    """
    triggered: List[str] = []
    skipped: List[str] = []

    for row in rows:
        gca = row["gca"]
        status = get_busco_status(gca, db_params)

        if status in ("done", "in_progress") and not force:
            print(f"Skipping {gca}: already {status} (use --force to override)")
            skipped.append(gca)
            continue

        # in_progress can't be claimed again (the UPDATE would change nothing); with --force
        # it's re-triggered as is.
        claim_from = status if update_registry and status not in (None, "in_progress") else None

        if dry_run:
            if claim_from:
                print(f"[dry run] Would claim {gca} ({claim_from} -> in_progress)")
            print(f"[dry run] Would trigger {deployment_name} for {gca}")
            triggered.append(gca)
            continue

        if claim_from:
            if not claim_busco(gca, (claim_from,), db_params):
                print(f"Skipping {gca}: status changed from {claim_from} before it could be claimed")
                skipped.append(gca)
                continue
            print(f"Claimed {gca} ({claim_from} -> in_progress)")

        # Scoped to this dispatch run, not the bare gca -- an unscoped key would dedupe
        # against ANY past run for this gca forever (including from a previous dispatch,
        # hours or days ago), silently returning the old run instead of creating a new
        # one, with no error. Scoping to flow_run.id still protects against the same row
        # being double-triggered within this one dispatch run, without blocking a later,
        # separate dispatch from ever re-triggering the same gca again.
        error, run_may_exist = _trigger_run(
            deployment_name,
            {
                "gca": gca,
                "taxon_id": row["taxon_id"],
                "busco_dataset": row.get("busco_dataset") or None,
                "update_registry": update_registry,
                "post_run_cleanup": post_run_cleanup,
                "metadata_secret_block": metadata_secret_block,
                "credentials": credentials,
            },
            idempotency_key=f"{flow_run.id}-{gca}",
        )
        if error is not None:
            if claim_from and not run_may_exist:
                # Certainly no run was created, so don't leave a ghost in_progress behind.
                release_busco_claim(gca, claim_from, db_params)
                print(f"Trigger failed for {gca}; released claim back to {claim_from}")
            elif claim_from:
                # The run may exist: releasing would let another dispatch start a second run in
                # the same directory. A stuck in_progress is the safer failure.
                print(
                    f"WARNING: trigger of {gca} failed with an unknown outcome; left in_progress. "
                    f"Check Prefect for a {deployment_name} run of {gca} before re-dispatching it."
                )
            raise error
        print(f"Triggered {deployment_name} for {gca}")
        triggered.append(gca)

    print(f"Triggered: {len(triggered)}, skipped: {len(skipped)}")
    return {"triggered": triggered, "skipped": skipped}
