import logging
from typing import Optional

from prefect import flow  # type: ignore

from gb_metadata.update_busco_events import insert_busco_candidates, mark_existing_busco_done
from gb_prefect.tasks.busco_dispatch import dispatch_rows
from gb_prefect.utils.credentials_utils import PipelineCredentials, resolve_credentials
from gb_prefect.utils.stats_split_csv import read_gca_csv

BUSCO_GCA_DEPLOYMENT = "BUSCO_gca/busco-gca"


@flow(name="BUSCO_dispatch", log_prints=True)
def busco_dispatch_flow(  # pylint: disable=too-many-arguments,too-many-positional-arguments
    csv_file: str,
    force: bool = False,
    dry_run: bool = False,
    update_registry: bool = True,
    post_run_cleanup: bool = False,
    deployment_name: str = BUSCO_GCA_DEPLOYMENT,
    credentials: Optional[PipelineCredentials] = None,
    metadata_secret_block: Optional[str] = None,
):
    """Trigger busco_gca_flow for each GCA in csv_file (gca,taxon_id,busco_dataset).

    Refreshes assembly_events first (unless dry_run), even with update_registry off.

    force: also run GCAs already done or in_progress.
    update_registry: claim each GCA (in_progress) before triggering; its run loads the results and
        marks it done. Off: no BUSCO status or results are written.
    post_run_cleanup: on success remove <outdir>/<gca>; on failure mark the GCA failed and keep the logs.
    credentials: override metadata_secret_block, e.g. for local tests. Both are passed to the triggered
        runs, where explicit credentials are stored as a visible parameter.
    """
    # logging.basicConfig() is a no-op here: importing `prefect` already attaches a
    # PrefectConsoleHandler to the root logger, so basicConfig's "only if no handlers
    # exist yet" guard silently skips. Attach a FileHandler explicitly instead, so
    # update_busco_events's logging.info() calls (queries, candidate counts) land in a
    # real file without removing Prefect's own console handler.
    file_handler = logging.FileHandler("busco_dispatch.log", mode="w")
    file_handler.setFormatter(logging.Formatter("%(asctime)s:%(levelname)s:%(message)s"))
    root_logger = logging.getLogger()
    root_logger.addHandler(file_handler)
    root_logger.setLevel(logging.INFO)

    db_params = resolve_credentials(
        credentials, metadata_secret_block=metadata_secret_block
    ).metadata_db_params

    print("Refreshing assembly_events before dispatching...")
    mark_existing_busco_done(db_params, execute=not dry_run)
    insert_busco_candidates(db_params, execute=not dry_run)

    rows = read_gca_csv(csv_file)
    print(f"Read {len(rows)} GCA(s) from {csv_file}")

    return dispatch_rows(
        rows,
        db_params,
        force,
        dry_run,
        deployment_name,
        update_registry,
        post_run_cleanup,
        metadata_secret_block=metadata_secret_block,
        credentials=credentials,
    )
