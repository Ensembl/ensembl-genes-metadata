import logging
from typing import List, Optional

from prefect import flow  # type: ignore

from gb_metadata.update_busco_events import get_taxon_id, insert_busco_candidates, mark_existing_busco_done
from gb_prefect.tasks.busco_dispatch import dispatch_rows
from gb_prefect.utils.credentials_utils import PipelineCredentials, resolve_credentials

BUSCO_GCA_DEPLOYMENT = "BUSCO_gca/busco-gca"


def _read_gca_list_file(path: str) -> List[str]:
    """Read one GCA accession per line."""
    with open(path, encoding="utf-8") as f:
        return [line.strip() for line in f if line.strip()]


@flow(name="BUSCO_dispatch_from_list", log_prints=True)
def busco_dispatch_from_list_flow(  # pylint: disable=too-many-arguments,too-many-positional-arguments
    gca_list: Optional[List[str]] = None,
    gca_file: Optional[str] = None,
    force: bool = False,
    dry_run: bool = False,
    update_registry: bool = True,
    post_run_cleanup: bool = False,
    deployment_name: str = BUSCO_GCA_DEPLOYMENT,
    credentials: Optional[PipelineCredentials] = None,
    metadata_secret_block: Optional[str] = None,
):
    """Trigger busco_gca_flow for each GCA in gca_list and/or gca_file (one per line), de-duplicated.

    taxon_id comes from the metadata DB; a GCA not in the DB is skipped.
    Refreshes assembly_events first (unless dry_run), even with update_registry off.

    force: also run GCAs already done or in_progress.
    update_registry: claim each GCA before triggering and load its results. Off: no BUSCO status or
        results are written.
    post_run_cleanup: on success remove <outdir>/<gca>; on failure mark the GCA failed and keep the logs.
    credentials: override metadata_secret_block. Both are passed to the triggered runs, where explicit
        credentials are stored as a visible parameter.
    """
    file_handler = logging.FileHandler("busco_dispatch_from_list.log", mode="w")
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

    gcas = list(gca_list or [])
    if gca_file:
        gcas += _read_gca_list_file(gca_file)
    seen = set()
    unique_gcas = [g for g in gcas if not (g in seen or seen.add(g))]
    print(f"Resolving taxon_id for {len(unique_gcas)} GCA(s)")

    rows = []
    not_found = []
    for gca in unique_gcas:
        taxon_id = get_taxon_id(gca, db_params)
        if taxon_id is None:
            print(f"Skipping {gca}: not found in the metadata DB")
            not_found.append(gca)
            continue
        rows.append({"gca": gca, "taxon_id": str(taxon_id), "busco_dataset": ""})

    result = dispatch_rows(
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
    result["not_found"] = not_found
    return result
