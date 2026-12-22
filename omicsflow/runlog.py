"""Structured run log (OP 1.4): one JSON object per line in ``<project>/logs/run.jsonl``.

Each record always has ``ts`` (UTC, ISO 8601, milliseconds), ``level``, ``event`` and
``message``; callers add structured fields (``stage``, ``fingerprint``, ``seconds``, …).
The file is append-only across runs (``--resume`` keeps adding), one record per line.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path


def utc_stamp() -> str:
    now = datetime.now(timezone.utc)
    return now.strftime("%Y-%m-%dT%H:%M:%S.") + f"{now.microsecond // 1000:03d}Z"


class RunLog:
    """Append-only JSONL logger bound to one project directory."""

    def __init__(self, project_dir: str | Path):
        self.path = Path(project_dir) / "logs" / "run.jsonl"
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._handle = self.path.open("a", encoding="utf-8")

    def emit(self, event: str, message: str = "", *, level: str = "info", **fields) -> dict:
        record = {"ts": utc_stamp(), "level": level, "event": event, "message": message}
        record.update(fields)
        self._handle.write(json.dumps(record, ensure_ascii=False) + "\n")
        self._handle.flush()
        return record

    def close(self) -> None:
        if not self._handle.closed:
            self._handle.close()

    def __enter__(self) -> "RunLog":
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()


def read_log(project_dir: str | Path) -> list[dict]:
    """Parse ``logs/run.jsonl``; malformed lines are skipped (never raises)."""
    path = Path(project_dir) / "logs" / "run.jsonl"
    if not path.is_file():
        return []
    records = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            records.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return records