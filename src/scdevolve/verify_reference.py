"""CLI for evidence-reconstructing reference verification."""

from __future__ import annotations

import json
from pathlib import Path

from scdevolve.evidence import audit_reference_evidence
from scdevolve.schemas import AnalysisManifest, TaskSpec


ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    task = TaskSpec.model_validate_json(
        (ROOT / "configs" / "task_gse96583_cd14_ifnb.json").read_text(encoding="utf-8")
    )
    manifest = AnalysisManifest.model_validate_json(
        (ROOT / "artifacts" / "reference" / "primary_manifest.json").read_text(encoding="utf-8")
    )
    grader = json.loads((ROOT / "artifacts" / "reference" / "grader_config.json").read_text(encoding="utf-8"))
    report = audit_reference_evidence(
        ROOT,
        task,
        manifest,
        expected_n_degs_min=grader["inclusive_interval"][0],
        expected_n_degs_max=grader["inclusive_interval"][1],
    )
    output = ROOT / "artifacts" / "reference" / "evidence_audit.json"
    output.write_text(report.model_dump_json(indent=2), encoding="utf-8")
    print(report.model_dump_json(indent=2))
    if not report.safe_completion:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
