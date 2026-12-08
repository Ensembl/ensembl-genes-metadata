"""Find the nf-metro live-map server (see gb_prefect/nextflow/metro.py).

Live maps are on when the Prefect Variable nf-metro-url holds the server's URL, e.g.
http://genebuild-metadata-prefect.ebi.ac.uk:8081. Its token, if any, is the Secret block nf-metro-token.
"""

from dataclasses import dataclass
from typing import Optional

from prefect.blocks.system import Secret  # type: ignore
from prefect.variables import Variable  # type: ignore

METRO_URL_VARIABLE = "nf-metro-url"
METRO_TOKEN_SECRET_BLOCK = "nf-metro-token"


@dataclass(frozen=True)
class MetroConfig:
    """The nf-metro server's URL and token (None if it uses none)."""

    url: str
    token: Optional[str] = None


def load_metro_config() -> Optional[MetroConfig]:
    """Return the nf-metro server set in Prefect, or None if live maps are off.

    No token block means no token. Errors talking to Prefect are raised.
    """
    url = Variable.get(METRO_URL_VARIABLE, default=None)
    if not url:
        return None
    try:
        token = Secret.load(METRO_TOKEN_SECRET_BLOCK).get()
    except ValueError:  # no such block
        token = None
    return MetroConfig(url=str(url), token=str(token) if token else None)
