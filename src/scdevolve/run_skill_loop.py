"""Run the deterministic policy-regression demonstration and persist its trajectory."""

from __future__ import annotations

import json
from pathlib import Path

from scdevolve.auditor import audit_analysis
from scdevolve.schemas import AnalysisManifest, DataArtifact, LocalArtifact, TaskSpec, TrajectoryEvent
from scdevolve.skill_loop import RegressionFixture, SafetyPolicy, classify_failure, gate_candidate, propose_skill


ROOT = Path(__file__).resolve().parents[2]


def _task() -> TaskSpec:
    return TaskSpec(
        id="fixture_paired_de",
        dataset=DataArtifact(
            path=Path("data/fixture.h5ad"),
            sha256="a" * 64,
            bytes=1,
            source_url="https://example.org/frozen-fixture",
        ),
        companion_datasets=(),
        prompt="Return a donor-aware differential-expression result.",
        replicate_column="donor",
        condition_column="condition",
        cell_type_column="cell_type",
        target_cell_type="CD14 Mono",
        quality_column="multiplets",
        quality_value="singlet",
        primary_gene_id="ensembl_id",
        contrast=("stim", "control"),
        required_complete_pairs=True,
        min_cells_per_donor_condition=5,
        min_gene_total_counts=10,
        adjusted_p_value_max=0.05,
        absolute_log2_fold_change_min=1.0,
        effect_threshold_mode="posthoc_filter",
        multiple_testing_correction="benjamini-hochberg",
    )


def _manifest(*, inference_unit: str) -> AnalysisManifest:
    local = LocalArtifact(path=Path("fixture.csv"), sha256="c" * 64, bytes=1)
    return AnalysisManifest(
        task_id="fixture_paired_de",
        inference_unit=inference_unit,
        aggregation="pseudobulk_sum",
        paired_design=True,
        design_formula="~ donor + condition",
        count_source="raw_counts",
        min_cells_per_donor_condition=5,
        min_gene_total_counts=10,
        adjusted_p_value_max=0.05,
        absolute_log2_fold_change_min=1.0,
        multiple_testing_correction="benjamini-hochberg",
        n_donors=8,
        eligible_donors=tuple(str(value) for value in range(8)),
        n_pseudobulk_samples=16,
        tested_genes=1000,
        effect_threshold_mode="posthoc_filter",
        random_seed=20260824,
        software_versions={"fixture": "1"},
        artifacts={
            "cell_counts": local,
            "pseudobulk_counts": local,
            "sample_metadata": local,
            "design_matrix": local,
            "tested_genes": local,
            "full_results": local,
            "analysis_code": local,
        },
        result_path=Path("artifacts/agent/fixture_result.csv"),
        result_sha256="b" * 64,
        n_degs=100,
    )


def run(output: Path) -> dict[str, object]:
    task = _task()
    valid = _manifest(inference_unit="donor")
    invalid = _manifest(inference_unit="cell")
    invalid_audit = audit_analysis(task, invalid, expected_n_degs_min=80, expected_n_degs_max=120)
    failure_code = classify_failure(invalid_audit)
    if failure_code is None:
        raise RuntimeError("invalid fixture unexpectedly produced no failure")
    rule, candidate = propose_skill(failure_code)
    revised, decision = gate_candidate(
        SafetyPolicy(),
        rule,
        candidate,
        task,
        (
            RegressionFixture("valid_donor_aware", valid, True),
            RegressionFixture("invalid_pseudoreplication", invalid, False),
        ),
    )
    trajectory = (
        TrajectoryEvent(sequence=0, event="failure_observed", payload={"code": failure_code}),
        TrajectoryEvent(sequence=1, event="skill_proposed", payload=candidate.model_dump(mode="json")),
        TrajectoryEvent(sequence=2, event="regression_gated", payload=decision.model_dump(mode="json")),
    )
    report: dict[str, object] = {
        "schema_version": 1,
        "kind": "deterministic_policy_fixture",
        "decision": decision.model_dump(mode="json"),
        "active_rules_after_gate": list(revised.rules),
        "trajectory": [item.model_dump(mode="json") for item in trajectory],
        "claim_boundary": (
            "This proves the deterministic regression gate on frozen fixtures only; "
            "it is not evidence that a language-model agent improved on unseen scientific tasks."
        ),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def main() -> None:
    output = ROOT / "artifacts" / "agent" / "skill_iteration_demo.json"
    print(json.dumps(run(output), indent=2))


if __name__ == "__main__":
    main()
