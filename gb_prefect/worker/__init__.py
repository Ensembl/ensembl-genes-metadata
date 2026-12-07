"""`slurm-cli` Prefect worker: submits flow runs as Slurm jobs via `sbatch`."""

from gb_prefect.worker.worker import SlurmCliWorker

__all__ = ["SlurmCliWorker"]
