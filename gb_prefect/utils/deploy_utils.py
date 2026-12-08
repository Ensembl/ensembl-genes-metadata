"""Command line and deploy logic for gb_prefect/setup/deploy_flows.py.

Flow code is always cloned from this repository; the pipelines are found under ENSCODE.
"""

import argparse
import json
import sys
from pathlib import Path
from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Sequence

FLOW_REPO_URL = "https://github.com/Ensembl/ensembl-genes-metadata.git"
DEFAULT_NEXTFLOW_MODULE = "nextflow/25.04.6"

# Folder inside each flow's output directory for the worker's sbatch scripts (slurm_cli_<run>.sh)
# and Slurm's slurm_<job>.out/.err; also the Slurm job's working directory.
DEFAULT_JOB_DIR = "slurm_jobs"


@dataclass(frozen=True)
class FlowDeployment:  # pylint: disable=too-many-instance-attributes
    """One deployment of a flow.

    Attributes:
        name: --name-suffix is appended.
        entrypoint: "path.py:function", relative to the repository root.
        work_pool: Key in the script's pools, not the pool's name.
        description: Shown in the Prefect UI, followed by the branch.
        tags: Added to "genebuild" and the branch tag.
        cpu, memory, time_limit: Slurm resources of the head job, which must outlive the pipeline.
            memory in GB, time_limit in hours.
        concurrency_limit: Max simultaneous runs; None for no limit.
        parameters: Defaults on top of outdir and enscode.
        separate_outdir: Warn if the flow has no --flow-outdir of its own.
        runs_nextflow: False for an orchestration flow on a process pool: no outdir/enscode, and
            --work-pool, Slurm options and --flow-outdir don't apply.
        takes_outdir: With runs_nextflow=False, pass an outdir anyway (--flow-outdir or --outdir).
    """

    name: str
    entrypoint: str
    work_pool: str
    description: str
    tags: Sequence[str] = ()
    cpu: int = 1
    memory: int = 4
    time_limit: int = 2
    concurrency_limit: Optional[int] = None
    parameters: Mapping[str, Any] = field(default_factory=dict)
    separate_outdir: bool = False
    runs_nextflow: bool = True
    takes_outdir: bool = False


def _pool_dest(key: str) -> str:
    return f"pool_{key.replace('-', '_')}"


def parse_args(
    flows: Mapping[str, FlowDeployment], pools: Mapping[str, str], description: str
) -> argparse.Namespace:
    """Parse the deploy options; args.pools holds the resolved pool names, by key."""
    unknown = sorted({flow.work_pool for flow in flows.values()} - set(pools))
    if unknown:
        raise ValueError(f"Flows use work pool key(s) missing from pools: {unknown}")

    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--branch", default="main", help="Git branch the worker clones.")
    parser.add_argument(
        "--name-suffix",
        default="",
        help="Appended to the deployment names, e.g. _test; leave empty to replace the production ones.",
    )
    parser.add_argument("--flows", nargs="+", choices=sorted(flows), default=sorted(flows))
    parser.add_argument(
        "--outdir",
        required=True,
        help="Base output directory of every flow (also the job's working dir), unless --flow-outdir.",
    )
    parser.add_argument(
        "--flow-outdir",
        action="append",
        default=[],
        metavar="KEY=PATH",
        help="Base output directory of one flow instead of --outdir, e.g. busco_gca=/path; repeatable.",
    )
    parser.add_argument(
        "--job-dir",
        default=DEFAULT_JOB_DIR,
        metavar="NAME",
        help="Folder inside each flow's output directory (--outdir or --flow-outdir) for the worker's "
        "sbatch scripts and Slurm .out/.err files; also the job's working directory. "
        f"Default: {DEFAULT_JOB_DIR}.",
    )
    parser.add_argument("--enscode", required=True, help="Path to the ENSCODE directory.")
    parser.add_argument(
        "--asm-venv",
        required=True,
        help="Venv with gb_prefect + prefect installed; activated by the worker before the flow run.",
    )
    parser.add_argument(
        "--nextflow-module",
        default=DEFAULT_NEXTFLOW_MODULE,
        help="Environment module loaded by the worker before the flow run.",
    )
    for key, default in pools.items():
        users = ", ".join(sorted(name for name, flow in flows.items() if flow.work_pool == key)) or "none"
        parser.add_argument(
            f"--{key}-pool",
            dest=_pool_dest(key),
            default=default,
            metavar="POOL",
            help=f"Work pool of the {key} flows ({users}). Default: {default}.",
        )
    parser.add_argument(
        "--work-pool",
        help="slurm-cli work pool for every selected Nextflow flow, e.g. a personal test pool.",
    )
    parser.add_argument("--partition", help="Slurm partition, optional.")
    parser.add_argument("--cpu", type=int, help="Override every flow's CPU count.")
    parser.add_argument("--memory", type=int, help="Override every flow's memory, in GB.")
    parser.add_argument("--time-limit", type=int, help="Override every flow's wall time, in hours.")
    parser.add_argument(
        "--dry-run", action="store_true", help="Print the deployments that would be made; deploy nothing."
    )
    args = parser.parse_args()

    flow_outdirs: Dict[str, str] = {}
    for value in args.flow_outdir:
        key, sep, path = value.partition("=")
        if not sep or not path:
            parser.error(f"--flow-outdir must be KEY=PATH, got {value!r}")
        if key not in flows:
            parser.error(f"--flow-outdir: unknown flow {key!r} (choose from {', '.join(sorted(flows))})")
        if not flows[key].runs_nextflow and not flows[key].takes_outdir:
            parser.error(f"--flow-outdir: {key} doesn't run a Nextflow pipeline and takes no outdir")
        flow_outdirs[key] = path
    if not args.job_dir or "/" in args.job_dir:
        parser.error(f"--job-dir must be a single folder name, not a path: {args.job_dir!r}")
    args.flow_outdir = flow_outdirs
    args.pools = {key: getattr(args, _pool_dest(key)) for key in pools}
    return args


def build_deployment(
    flow_deployment: FlowDeployment, args: argparse.Namespace, outdir: Optional[str] = None
) -> Dict[str, Any]:
    """Return flow_deployment's deploy() arguments. outdir defaults to args.outdir.

    The job's working directory (sbatch script, Slurm logs) is <outdir>/<args.job_dir>.
    """
    outdir = outdir or args.outdir
    if not flow_deployment.runs_nextflow:
        return _process_pool_deployment(flow_deployment, args, outdir)

    def override(value: Optional[int], default: int) -> int:
        return default if value is None else value

    spec: Dict[str, Any] = {
        "name": f"{flow_deployment.name}{args.name_suffix}",
        "entrypoint": flow_deployment.entrypoint,
        "work_pool_name": args.work_pool or args.pools[flow_deployment.work_pool],
        "parameters": {"outdir": outdir, "enscode": args.enscode, **flow_deployment.parameters},
        "job_variables": {
            "cpu": override(args.cpu, flow_deployment.cpu),
            "memory": override(args.memory, flow_deployment.memory),
            "time_limit": override(args.time_limit, flow_deployment.time_limit),
            "partition": args.partition,
            "working_dir": str(Path(outdir) / args.job_dir),
            "setup_commands": [
                f"module load {args.nextflow_module}",
                f"source {args.asm_venv}/bin/activate",
            ],
        },
        "tags": ["genebuild", *flow_deployment.tags, args.branch],
        "description": f"{flow_deployment.description} from branch {args.branch}.",
    }
    if flow_deployment.concurrency_limit is not None:
        spec["concurrency_limit"] = flow_deployment.concurrency_limit
    return spec


def _process_pool_deployment(
    flow_deployment: FlowDeployment, args: argparse.Namespace, outdir: str
) -> Dict[str, Any]:
    """Return the deploy() arguments of a flow on a process pool (runs_nextflow=False)."""
    parameters = dict(flow_deployment.parameters)
    if flow_deployment.takes_outdir:
        parameters = {"outdir": outdir, **parameters}
    spec: Dict[str, Any] = {
        "name": f"{flow_deployment.name}{args.name_suffix}",
        "entrypoint": flow_deployment.entrypoint,
        "work_pool_name": args.pools[flow_deployment.work_pool],
        "parameters": parameters,
        "job_variables": {"command": f"{args.asm_venv}/bin/python -m prefect.engine"},
        "tags": ["genebuild", *flow_deployment.tags, args.branch],
        "description": f"{flow_deployment.description} from branch {args.branch}.",
    }
    if flow_deployment.concurrency_limit is not None:
        spec["concurrency_limit"] = flow_deployment.concurrency_limit
    return spec


def main(flows: Mapping[str, FlowDeployment], pools: Mapping[str, str], description: str) -> None:
    """Deploy the selected flows, or print them with --dry-run."""
    args = parse_args(flows, pools, description)
    for key in args.flows:
        if flows[key].runs_nextflow and flows[key].separate_outdir and key not in args.flow_outdir:
            print(
                f"WARNING: {key} uses --outdir {args.outdir}; its output usually has its own "
                f"directory (--flow-outdir {key}=PATH).",
                file=sys.stderr,
            )
    specs: List[Dict[str, Any]] = [
        build_deployment(flows[key], args, args.flow_outdir.get(key)) for key in args.flows
    ]

    if args.dry_run:
        print(json.dumps(specs, indent=2))
        print(f"Dry run: {len(specs)} deployment(s) resolved, nothing deployed.")
        return

    # Imported here so --dry-run works without a Prefect server configured.
    from prefect import flow  # type: ignore  # pylint: disable=import-outside-toplevel
    from prefect.runner.storage import GitRepository  # type: ignore  # pylint: disable=import-outside-toplevel

    source = GitRepository(url=FLOW_REPO_URL, branch=args.branch)
    for spec in specs:
        entrypoint = spec.pop("entrypoint")
        # from_source is typed sync-or-async; called from sync code it returns the Flow.
        remote_flow = flow.from_source(source=source, entrypoint=entrypoint)
        deployment_id = remote_flow.deploy(**spec)  # type: ignore[union-attr]
        print(f"Deployed {entrypoint} as {spec['name']} on {spec['work_pool_name']} ({deployment_id})")
