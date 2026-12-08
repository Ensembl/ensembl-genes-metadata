"""Register Nextflow runs with an nf-metro live-map server (`serve-multi`). Standard library only.

https://github.com/seqeralabs/nf-metro. The server keeps its newest 100 runs, in memory: a view URL
dies with a restart or 100 newer runs.
"""

import json
import urllib.parse
import urllib.request
from dataclasses import dataclass
from typing import Optional

# Seconds to wait for the server; registering is skipped rather than holding up the run.
REGISTER_TIMEOUT_S = 10


@dataclass(frozen=True)
class MetroRun:
    """A run registered with the nf-metro server.

    Attributes:
        view_url: Live map, for people.
        events_url: Where Nextflow sends events. May include the token: treat as a secret.
    """

    id: str
    view_url: str
    events_url: str


def register_run(
    server_url: str,
    map_text: str,
    name: str,
    token: Optional[str] = None,
    timeout: float = REGISTER_TIMEOUT_S,
) -> MetroRun:
    """Register a run with the nf-metro server and return its URLs.

    The token also goes in the events URL, since Nextflow's weblog can't send headers.
    Raises URLError (unreachable), HTTPError (401 bad token, 400 invalid map) or ValueError (bad response).
    """
    base = server_url.rstrip("/") + "/"
    request = urllib.request.Request(
        urllib.parse.urljoin(base, "maps") + "?" + urllib.parse.urlencode({"name": name}),
        data=map_text.encode("utf-8"),
        headers={"Content-Type": "text/plain; charset=utf-8", **({"X-Metro-Token": token} if token else {})},
        method="POST",
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:  # nosec B310 -- configured URL
        body = json.loads(response.read().decode("utf-8"))
    try:
        run_id, view, events = body["id"], body["view"], body["events"]
    except (KeyError, TypeError) as err:
        raise ValueError(f"Unexpected response from {base}maps: {body!r}") from err

    events_url = urllib.parse.urljoin(base, events)
    if token:
        separator = "&" if urllib.parse.urlparse(events_url).query else "?"
        events_url += separator + urllib.parse.urlencode({"token": token})
    return MetroRun(id=str(run_id), view_url=urllib.parse.urljoin(base, view), events_url=events_url)
