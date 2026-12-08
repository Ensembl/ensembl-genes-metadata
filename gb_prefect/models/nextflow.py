"""Inputs and outputs of Nextflow runs."""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence


@dataclass(frozen=True)
class CsvInput:
    """Rows written to <outdir>/<run name>.csv and passed as the pipeline parameter param.

    Keys missing from a row are written empty.
    """

    param: str
    columns: Sequence[str]
    rows: Sequence[Mapping[str, Any]]


@dataclass(frozen=True)
class NextflowRun:  # pylint: disable=too-many-instance-attributes
    """One Nextflow pipeline run.

    Attributes:
        pipeline: main.nf, relative to enscode.
        outdir: Launch directory.
        secret_params: Passed in an owner-only -params-file, never on the command line.
        config: Passed with -C, relative to enscode: the ONLY config Nextflow loads.
        dag_file: DAG file name, inside outdir.
        weblog_url: nf-metro events URL (-with-weblog); set by the task when metro_map is used.
        metro_map: nf-metro map (.mmd), relative to enscode (see gb_prefect/nextflow/metro.py).
        fail_on_ignored_errors: Fail if Nextflow exits 0 but ignored failed tasks.
    """

    name: str
    enscode: str
    pipeline: str
    outdir: str
    params: Mapping[str, Any] = field(default_factory=dict)
    secret_params: Mapping[str, Any] = field(default_factory=dict)
    config: Optional[str] = None
    csv_input: Optional[CsvInput] = None
    profile: Optional[str] = None
    with_report: bool = False
    dag_file: Optional[str] = None
    weblog_url: Optional[str] = None
    metro_map: Optional[str] = None
    resume: bool = False
    fail_on_ignored_errors: bool = True

    def __post_init__(self) -> None:
        """Reject a relative outdir, and a parameter given twice.

        Command-line params override the -params-file, so a duplicate would silently drop the secret value.
        """
        # Nextflow runs with cwd=outdir, so a relative outdir would resolve the params file, CSV
        # and DAG paths built from it a second time, under itself.
        if not Path(self.outdir).is_absolute():
            raise ValueError(f"outdir must be an absolute path: {self.outdir}")
        overlap = set(self.params) & set(self.secret_params)
        if overlap:
            raise ValueError(f"Parameter(s) in both params and secret_params: {sorted(overlap)}")
        if self.csv_input is not None and (
            self.csv_input.param in self.params or self.csv_input.param in self.secret_params
        ):
            raise ValueError(
                f"csv_input.param {self.csv_input.param!r} is also given in params/secret_params"
            )


@dataclass(frozen=True)
class NextflowResult:  # pylint: disable=too-many-instance-attributes
    """Outcome of run_nextflow_pipeline.

    Attributes:
        returncode: Nextflow's exit code; 0 for a dry run.
        files: Other files written for the run (csv, params, ...), by type.
        ignored_errors: Failed tasks the pipeline ignored, as "<task> (exit <status>)".
    """

    name: str
    returncode: int
    command: str
    command_file: str
    log_file: str
    outdir: str
    dry_run: bool
    resumed: bool
    files: Dict[str, str] = field(default_factory=dict)
    ignored_errors: List[str] = field(default_factory=list)


class NextflowRunError(RuntimeError):
    """Nextflow exited non-zero, or ignored failed tasks (see NextflowRun.fail_on_ignored_errors)."""

    def __init__(self, result: NextflowResult):
        if result.returncode != 0:
            reason = f"failed with return code {result.returncode}"
        else:
            shown = ", ".join(result.ignored_errors[:5])
            more = f" and {len(result.ignored_errors) - 5} more" if len(result.ignored_errors) > 5 else ""
            reason = (
                f"exited 0, but {len(result.ignored_errors)} task(s) failed and were ignored by the "
                f"pipeline: {shown}{more}"
            )
        super().__init__(f"Nextflow run {result.name} {reason}. See log: {result.log_file}")
        self.result = result

    def __reduce__(self):
        # Default exception pickling would call cls(message); rebuild from result instead.
        return (self.__class__, (self.result,))
