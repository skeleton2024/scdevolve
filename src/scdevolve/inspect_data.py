"""CLI for deterministic GSE96583 structural inspection."""

from __future__ import annotations

import json
from pathlib import Path

from scdevolve.data import write_inspection


ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    report = write_inspection(
        ROOT / "data" / "raw" / "gse96583",
        ROOT / "artifacts" / "data" / "gse96583_inspection.json",
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
