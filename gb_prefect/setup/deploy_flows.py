"""Deploy the flows to their Prefect work pools, which must already exist.

- metadata pool: registry/update flows, one run at a time each, so a flow never writes to the DB twice
  at once.
- busco pool: busco_gca. Its concurrency limit sizes the automatic dispatch. Give busco_gca its own
  --flow-outdir.
- dispatch pool (process): BUSCO dispatchers and from_query. They run with <asm-venv>/bin/python;
  --work-pool and Slurm options don't apply. Only from_query takes an outdir, which the dispatch host
  must see.

Workers clone --branch from GitHub at run time: push it first.
sbatch scripts and Slurm logs go to <outdir>/<--job-dir>.
To add a flow, add a FlowDeployment to FLOWS (and its pool to POOLS).

Run from the repository root, with PREFECT_API_URL set:

    python gb_prefect/setup/deploy_flows.py \\
        --branch main \\
        --outdir /path/to/output \\
        --flow-outdir busco_gca=/path/to/busco_output \\
        --enscode /path/to/enscode \\
        --asm-venv /path/to/asm_venv \\
        [--metadata-pool POOL] [--busco-pool POOL] [--work-pool POOL] [--job-dir slurm_jobs] \\
        [--flows register update busco_gca] [--name-suffix _test] [--dry-run]
"""

from gb_prefect.utils.deploy_utils import FlowDeployment, main

# Work pools by key; each key's name can be changed with --<key>-pool.
POOLS = {
    "metadata": "genebuild-metadata",
    "busco": "genebuild-busco",
    "dispatch": "genebuild-dispatch",
    # "omark": "genebuild-omark",
}

FLOWS = {
    # ensembl-genes-metadata pipelines
    "update": FlowDeployment(
        name="gb_metadata_update",
        entrypoint="gb_prefect/flows/assembly_metadata/gb_registry_update.py:gb_registry_update_flow",
        work_pool="metadata",
        description="Assembly metadata update",
        tags=["metadata_update"],
        concurrency_limit=1,
        cpu=2,
        memory=4,
        time_limit=24,
    ),
    "by_date": FlowDeployment(
        name="gb_metadata_update_per_date",
        entrypoint="gb_prefect/flows/assembly_metadata/gb_registry_update_by_date.py:gb_registry_update_by_date_flow",
        work_pool="metadata",
        description="Assembly metadata by_date",
        tags=["metadata_update"],
        concurrency_limit=1,
        cpu=2,
        memory=4,
        time_limit=24,
    ),
    "from_query": FlowDeployment(
        name="gb_metadata_update_from_query",
        entrypoint=(
            "gb_prefect/flows/assembly_metadata/gb_registry_update_from_query.py"
            ":gb_registry_update_from_query_flow"
        ),
        work_pool="dispatch",
        runs_nextflow=False,
        takes_outdir=True,
        description="Assembly metadata update, in batches, for the GCAs a registry query returns",
        tags=["dispatch", "metadata_update"],
        concurrency_limit=1,
    ),
    "register": FlowDeployment(
        name="gb_metadata_registry",
        entrypoint="gb_prefect/flows/assembly_metadata/gb_registry.py:gb_registry_flow",
        work_pool="metadata",
        description="Assembly metadata register",
        tags=["metadata_registry"],
        concurrency_limit=1,
    ),
    "register_by_gca": FlowDeployment(
        name="gb_metadata_registry_per_gca",
        entrypoint="gb_prefect/flows/assembly_metadata/gb_registry_by_gca.py:gb_registry_by_gca_flow",
        work_pool="metadata",
        description="Assembly metadata register_by_gca",
        tags=["metadata_registry"],
        concurrency_limit=1,
    ),
    # ensembl-genes-metadata scripts (run_script; no Nextflow, but a Slurm job like the flows above)
    "is_reference": FlowDeployment(
        name="gb_is_reference",
        entrypoint="gb_prefect/flows/gb_is_reference.py:gb_is_reference_flow",
        work_pool="metadata",
        description="NCBI reference assembly check",
        tags=["metadata_registry"],
        memory=1,
        time_limit=1,
    ),
    # ensembl-genes-nf pipelines
    "busco_gca": FlowDeployment(
        name="busco-gca",
        entrypoint="gb_prefect/flows/statistics/gb_busco_gca.py:busco_gca_flow",
        work_pool="busco",
        description="BUSCO for a single GCA",
        tags=["busco"],
        cpu=2,
        memory=4,
        time_limit=24,
        separate_outdir=True,
    ),
    "busco_dispatch_automatic": FlowDeployment(
        name="busco-dispatch-automatic",
        entrypoint="gb_prefect/flows/statistics/gb_busco_dispatch_automatic.py:busco_dispatch_automatic_flow",
        work_pool="dispatch",
        runs_nextflow=False,
        description="Automatic BUSCO dispatch",
        tags=["dispatch", "busco"],
        concurrency_limit=1,
    ),
    "busco_dispatch_list": FlowDeployment(
        name="busco-dispatch-list",
        entrypoint="gb_prefect/flows/statistics/gb_busco_dispatch_from_list.py:busco_dispatch_from_list_flow",
        work_pool="dispatch",
        runs_nextflow=False,
        description="BUSCO dispatch from a list",
        tags=["dispatch", "busco"],
        concurrency_limit=1,
    ),
    "busco_dispatch": FlowDeployment(
        name="busco-dispatch",
        entrypoint="gb_prefect/flows/statistics/gb_busco_dispatch.py:busco_dispatch_flow",
        work_pool="dispatch",
        runs_nextflow=False,
        description="BUSCO dispatch from a CSV",
        tags=["dispatch", "busco"],
        concurrency_limit=1,
    ),
    # "omark_db": FlowDeployment(name="omark-db", entrypoint=..., work_pool="omark", ...),
}


if __name__ == "__main__":
    main(
        FLOWS,
        POOLS,
        description="Deploy the Nextflow flows (ensembl-genes-metadata and ensembl-genes-nf pipelines).",
    )
