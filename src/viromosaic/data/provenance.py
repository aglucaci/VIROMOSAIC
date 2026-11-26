"""Provenance: an append-only log of every operation applied to a dataset."""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
from typing import Any, Iterator

from .._version import __version__


def _jsonable(v: Any) -> Any:
    if isinstance(v, (str, int, float, bool)) or v is None:
        return v
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, set)):
        return [_jsonable(x) for x in v]
    if hasattr(v, "item") and callable(v.item):  # numpy scalars
        try:
            return v.item()
        except Exception:
            pass
    if isinstance(v, os.PathLike):
        return os.fspath(v)
    return repr(v) if not hasattr(v, "shape") else f"<{type(v).__name__} shape={getattr(v, 'shape', None)}>"


def file_checksum(path: str | os.PathLike, algo: str = "sha256") -> str:
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return f"{algo}:{h.hexdigest()}"


class Provenance:
    """Ordered record of steps. Each entry is a plain JSON-serialisable dict."""

    def __init__(self, entries: list[dict] | None = None):
        self.entries: list[dict] = list(entries or [])

    def record(self, step: str, params: dict | None = None, **extra: Any) -> dict:
        entry = {
            "step": step,
            "params": _jsonable(params or {}),
            "timestamp": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
            "software_version": __version__,
        }
        entry.update({k: _jsonable(v) for k, v in extra.items()})
        self.entries.append(entry)
        return entry

    def __iter__(self) -> Iterator[dict]:
        return iter(self.entries)

    def __len__(self) -> int:
        return len(self.entries)

    def __getitem__(self, i):
        return self.entries[i]

    def copy(self) -> "Provenance":
        return Provenance(json.loads(json.dumps(self.entries)))

    def last(self, step: str | None = None) -> dict | None:
        for e in reversed(self.entries):
            if step is None or e["step"] == step:
                return e
        return None

    def to_json(self) -> str:
        return json.dumps(self.entries, indent=2)

    def __repr__(self) -> str:
        lines = [f"Provenance ({len(self)} steps)"]
        for i, e in enumerate(self.entries, 1):
            params = ", ".join(f"{k}={v!r}" for k, v in e["params"].items())
            lines.append(f"  {i:>2}. {e['step']}({params})")
        return "\n".join(lines)
