"""Create the daily registry annotation-status deployment from the local checkout."""

from prefect import flow
from prefect.schedules import Cron

CHECKOUT = "/hps/software/users/ensembl/genebuild/lazar/ensembl-genes-metadata"
POOL = "lazar-update"
VENV = "/hps/nobackup/flicek/ensembl/genebuild/lazar/prefect/.venv"
REGISTRY_CREDENTIALS_FILE = "/nfs/production/flicek/ensembl/genebuild/lazar/prefect/configs/registry_db.conf"
PRODUCTION_CREDENTIALS_FILE = (
    "/nfs/production/flicek/ensembl/genebuild/lazar/prefect/configs/production_db.conf"
)
LOG_FILE = (
    "/nfs/production/flicek/ensembl/genebuild/lazar/prefect/log/" "registry_status_update_{date}_{time}.log"
)
SLURM_DIR = "/nfs/production/flicek/ensembl/genebuild/lazar/prefect"

flow.from_source(
    source=CHECKOUT,
    entrypoint="gb_prefect/flows/gb_registry_status_update.py:registry_annotation_status_flow",
).deploy(
    name="daily-registry-annotation-status",
    work_pool_name=POOL,
    parameters={
        "test": False,
        "apply_method": False,
        "registry_credentials_file": REGISTRY_CREDENTIALS_FILE,
        "production_credentials_file": PRODUCTION_CREDENTIALS_FILE,
        "log_file": LOG_FILE,
        "slurm_working_dir": f"{SLURM_DIR}/slurm_jobs",
    },
    job_variables={
        "cpu": 1,
        "memory": 16,
        "time_limit": 2,
        "working_dir": f"{SLURM_DIR}/slurm_jobs",
        "setup_commands": [f"source {VENV}/bin/activate"],
    },
    schedules=[Cron("0 9 * * *", timezone="Europe/London")],
    concurrency_limit=1,
    tags=["genebuild", "registry-status"],
)
