from __future__ import annotations

from pathlib import Path


def append_log(path: Path, msg: str) -> None:
    """Append a message to the log at path, creating parent directories."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as fh:
        fh.write(msg)


def read_from(path: Path, offset: int) -> str:
    """Return path's content from byte offset on."""
    with path.open("rb") as fh:
        fh.seek(offset)
        return fh.read().decode("utf-8", errors="replace")
