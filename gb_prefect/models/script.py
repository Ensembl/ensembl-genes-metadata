"""Input and output of run_script (gb_prefect/tasks/script.py)."""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Mapping, Sequence


@dataclass(frozen=True)
class ScriptRun:
    """One command to run, e.g. ``[sys.executable, ".../src/python/is_reference.py", "--file", path]``.

    Attributes:
        name: Names the log, command record and artifact; must be unique within outdir.
        argv: Run directly, no shell: no quoting, pipes, globs or $VARS.
        outdir: Working directory; also holds the log and command record.
        env: Added to the flow run's environment.
        secret_env: Same, for secrets: redacted from logs, left out of the command record. Never
            put credentials in argv.
    """

    name: str
    argv: Sequence[str]
    outdir: str
    env: Mapping[str, str] = field(default_factory=dict)
    secret_env: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.argv:
            raise ValueError("argv must name a command to run")
        # The command runs with cwd=outdir, so a relative outdir would resolve paths built from
        # it (log, output files in argv) a second time, under itself.
        if not Path(self.outdir).is_absolute():
            raise ValueError(f"outdir must be an absolute path: {self.outdir}")
        overlap = set(self.env) & set(self.secret_env)
        if overlap:
            raise ValueError(f"Variable(s) in both env and secret_env: {sorted(overlap)}")


@dataclass(frozen=True)
class ScriptResult:
    """Outcome of run_script. returncode is 0 for a dry run; command leaves out secret_env values."""

    name: str
    returncode: int
    command: str
    command_file: str
    log_file: str
    outdir: str
    dry_run: bool


class ScriptRunError(RuntimeError):
    """A script exited non-zero."""

    def __init__(self, result: ScriptResult):
        super().__init__(
            f"Script run {result.name} failed with return code {result.returncode}. "
            f"See log: {result.log_file}"
        )
        self.result = result

    def __reduce__(self):
        # Default exception pickling would call cls(message); rebuild from result instead.
        return (self.__class__, (self.result,))
