"""Create or update the Prefect Secret blocks the flows load their credentials from.

- gb-metadata-db-params: metadata DB, for the registry, update and BUSCO flows.
- gb-slack-params: Slack bot, for the update flows' slack_report.
- nf-metro-token: live-map server token (--metro-token prompts for it); goes with the Prefect
  Variable nf-metro-url.

Run from the repository root, in the venv with gb_prefect, with PREFECT_API_URL set:

    python gb_prefect/setup/create_secrets.py \
        --metadata-json ~/secrets/metadata_params.json \
        --slack-json ~/secrets/slack_params.json

The JSON files are not needed afterwards. Their content:
    metadata: {"host": "...", "port": 1234, "user": "...", "password": "...", "database": "..."}
    slack: {"slack_bot_token": "xoxb-..."}
"""

import argparse
import getpass
import json
from pathlib import Path

from prefect.blocks.system import Secret  # type: ignore

from gb_prefect.utils.credentials_utils import DEFAULT_METADATA_SECRET_BLOCK, DEFAULT_SLACK_SECRET_BLOCK
from gb_prefect.utils.metro_utils import METRO_TOKEN_SECRET_BLOCK


def save_secret_from_json(json_path: str, block_name: str, overwrite: bool) -> None:
    """Validate a JSON file and store it as a Prefect Secret block."""
    value = json.loads(Path(json_path).expanduser().read_text(encoding="utf-8"))
    Secret(value=value).save(block_name, overwrite=overwrite)
    print(f"Saved Secret block '{block_name}' with keys: {sorted(value)}")


def save_metro_token(block_name: str, overwrite: bool) -> None:
    """Prompt for the nf-metro token (not echoed) and store it as a Prefect Secret block."""
    token = getpass.getpass("nf-metro token: ").strip()
    if not token:
        raise SystemExit("No token given; nothing saved.")
    Secret(value=token).save(block_name, overwrite=overwrite)
    print(f"Saved Secret block '{block_name}'")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata-json", help="JSON file with metadata DB connection parameters.")
    parser.add_argument("--slack-json", help="JSON file with Slack bot connection parameters.")
    parser.add_argument("--metadata-block", default=DEFAULT_METADATA_SECRET_BLOCK)
    parser.add_argument("--slack-block", default=DEFAULT_SLACK_SECRET_BLOCK)
    parser.add_argument(
        "--metro-token",
        action="store_true",
        help="Prompt for the nf-metro live-map server's token and store it.",
    )
    parser.add_argument("--metro-block", default=METRO_TOKEN_SECRET_BLOCK)
    parser.add_argument(
        "--overwrite", action="store_true", help="Replace the blocks if they already exist."
    )
    args = parser.parse_args()

    if not args.metadata_json and not args.slack_json and not args.metro_token:
        parser.error("Pass at least one of --metadata-json / --slack-json / --metro-token.")
    if args.metadata_json:
        save_secret_from_json(args.metadata_json, args.metadata_block, args.overwrite)
    if args.slack_json:
        save_secret_from_json(args.slack_json, args.slack_block, args.overwrite)
    if args.metro_token:
        save_metro_token(args.metro_block, args.overwrite)
