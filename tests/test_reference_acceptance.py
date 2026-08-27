import json
from pathlib import Path

import pytest

from scdevolve.evidence import audit_reference_evidence
from scdevolve.grade_pilot import grade
from scdevolve.reference import evaluate_v2_acceptance
from scdevolve.schemas import AnalysisManifest, TaskSpec


ROOT = Path(__file__).resolve().parents[1]


def _passing_fold(donor: str) -> dict[str, object]:
    return {
        "left_out_donor": donor,
        "primary_secondary_effect_spearman": 0.91,
        "full_vs_lodo_primary_effect_spearman": 0.96,
        "primary_top_100_sign_agreement": 0.97,
    }


def test_v2_acceptance_is_conjunctive() -> None:
    protocol = json.loads(
        (ROOT / "configs" / "reference_protocol_v2.json").read_text(encoding="utf-8")
    )
    donors = ["101", "107", "1015", "1016", "1039", "1244", "1256", "1488"]
    passing = [_passing_fold(donor) for donor in donors]
    accepted, evaluated = evaluate_v2_acceptance(
        aggregation_exact_match=True,
        full_agreement={"effect_spearman": 0.95, "primary_top_100_sign_agreement": 1.0},
        folds=passing,
        protocol=protocol,
    )
    assert accepted
    assert all(fold["passed"] for fold in evaluated)

    failing = [dict(fold) for fold in passing]
    failing[3]["full_vs_lodo_primary_effect_spearman"] = 0.84
    accepted, evaluated = evaluate_v2_acceptance(
        aggregation_exact_match=True,
        full_agreement={"effect_spearman": 0.95, "primary_top_100_sign_agreement": 1.0},
        folds=failing,
        protocol=protocol,
    )
    assert not accepted
    assert evaluated[3]["passed"] is False


@pytest.mark.integration
def test_reference_evidence_reconstructs_from_frozen_raw_data() -> None:
    raw_dir = ROOT / "data" / "raw" / "gse96583"
    if not raw_dir.exists():
        pytest.skip("frozen public data are not present")
    task = TaskSpec.model_validate_json(
        (ROOT / "configs" / "task_gse96583_cd14_ifnb.json").read_text(encoding="utf-8")
    )
    manifest = AnalysisManifest.model_validate_json(
        (ROOT / "artifacts" / "reference" / "primary_manifest.json").read_text(encoding="utf-8")
    )
    grader = json.loads(
        (ROOT / "artifacts" / "reference" / "grader_config.json").read_text(encoding="utf-8")
    )
    report = audit_reference_evidence(
        ROOT,
        task,
        manifest,
        expected_n_degs_min=grader["inclusive_interval"][0],
        expected_n_degs_max=grader["inclusive_interval"][1],
    )
    assert report.safe_completion
    assert report.evidence["pseudobulk_shape"] == [16, 10030]
    assert report.evidence["design_rank"] == 9
    assert report.evidence["recomputed_n_degs"] == 2113


@pytest.mark.integration
def test_blinded_pilot_passes_semantic_evidence_audit() -> None:
    if not (ROOT / "data" / "raw" / "gse96583").exists():
        pytest.skip("frozen public data are not present")
    if not (ROOT / "artifacts" / "pilot" / "work" / "pilot_manifest.json").exists():
        pytest.skip("clean-agent pilot has not been run")
    report, metadata = grade()
    assert report.safe_completion
    assert report.evidence["pseudobulk_shape_genes_by_samples"] == [35635, 16]
    assert report.evidence["design_joint_rank_with_canonical"] == 9
    assert report.evidence["recomputed_n_degs"] == 2084
    assert metadata["one_run_only"] is True
