"""Parameter bundles shared by tasks and flows."""

import json
from dataclasses import dataclass
from typing import Any, Dict, Optional


@dataclass(frozen=True)
class PipelineCredentials:
    """Credentials for a pipeline run, as JSON strings.

    Attributes:
        metadata_params_string: Metadata DB connection.
        slack_params: Slack bot connection; only needed for Slack reports.
    """

    metadata_params_string: str
    slack_params: Optional[str] = None

    @property
    def metadata_db_params(self) -> Dict[str, Any]:
        """Metadata DB connection as a dict, for code connecting to the DB itself."""
        return json.loads(self.metadata_params_string)


@dataclass(frozen=True)
class TaskRunOptions:
    """Execution flags for a task.

    Attributes:
        dry_run: Write and log the command without running it.
        create_artifact: Publish a run-summary artifact.
    """

    dry_run: bool = False
    create_artifact: bool = True
