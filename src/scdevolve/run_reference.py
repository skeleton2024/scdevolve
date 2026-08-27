"""CLI entry point for the frozen reference protocol."""

from __future__ import annotations

import json
from pathlib import Path

from scdevolve.reference import run_reference


ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    print(json.dumps(run_reference(ROOT), indent=2))


if __name__ == "__main__":
    main()
