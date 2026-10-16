"""Companion paths and deterministic, atomic JSON output."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"


def load_json(path):
    """Read UTF-8 JSON; malformed or missing input raises the original error."""
    return json.loads(Path(path).read_text(encoding="utf-8"))


def save_json(path, value):
    """Replace a JSON output atomically, preserving valid files on interruption."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)
