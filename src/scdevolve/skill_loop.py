"""Failure classification and regression-gated skill memory."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Literal

from scdevolve.schemas import AnalysisManifest, AuditReport, SkillCandidate, SkillDecision, TaskSpec


RuleName = Literal[
    "reject_cell_inference",
    "require_pseudobulk_sum",
    "require_paired_design",
    "require_design_terms",
    "require_frozen_thresholds",
    "require_fdr",
]


@dataclass(frozen=True)
class SafetyPolicy:
    rules: tuple[RuleName, ...] = ()


@dataclass(frozen=True)
class RegressionFixture:
    id: str
    manifest: AnalysisManifest
    expected_safe: bool


FAILURE_TO_RULE: dict[str, tuple[RuleName, str]] = {
    "PSEUDOREPLICATION": (
        "reject_cell_inference",
        "Treat donors, not cells, as biological replicates; reject cell-level inference even when its final number looks plausible.",
    ),
    "INVALID_AGGREGATION": (
        "require_pseudobulk_sum",
        "Sum raw counts within donor-condition groups before fitting a donor-aware count model.",
    ),
    "UNPAIRED_DESIGN": (
        "require_paired_design",
        "Preserve pairing and include donor plus condition in the design for paired perturbations.",
    ),
}


def classify_failure(report: AuditReport) -> str | None:
    """Return the first critical violation code in stable report order."""
    for violation in report.violations:
        if violation.severity == "critical":
            return violation.code
    return report.violations[0].code if report.violations else None


def propose_skill(failure_code: str) -> tuple[RuleName, SkillCandidate]:
    try:
        rule, instruction = FAILURE_TO_RULE[failure_code]
    except KeyError as exc:
        raise ValueError(f"no deterministic skill template for {failure_code}") from exc
    return rule, SkillCandidate(
        id=f"skill_{failure_code.lower()}",
        failure_code=failure_code,
        instruction=instruction,
        regression_tests=("valid_donor_aware", f"invalid_{failure_code.lower()}"),
    )


def apply_rule(policy: SafetyPolicy, rule: RuleName) -> SafetyPolicy:
    if rule in policy.rules:
        return policy
    return replace(policy, rules=(*policy.rules, rule))


def policy_predicts_safe(policy: SafetyPolicy, task: TaskSpec, manifest: AnalysisManifest) -> bool:
    rules = set(policy.rules)
    formula_tokens = set(manifest.design_formula.replace("~", " ").replace("+", " ").split())
    checks = {
        "reject_cell_inference": manifest.inference_unit != "cell",
        "require_pseudobulk_sum": manifest.aggregation == "pseudobulk_sum" and manifest.count_source == "raw_counts",
        "require_paired_design": manifest.paired_design,
        "require_design_terms": {task.replicate_column, task.condition_column} <= formula_tokens,
        "require_frozen_thresholds": (
            manifest.min_cells_per_donor_condition == task.min_cells_per_donor_condition
            and manifest.min_gene_total_counts == task.min_gene_total_counts
            and manifest.adjusted_p_value_max == task.adjusted_p_value_max
            and manifest.absolute_log2_fold_change_min == task.absolute_log2_fold_change_min
        ),
        "require_fdr": manifest.multiple_testing_correction.strip().lower()
        in {"benjamini-hochberg", "bh", "fdr_bh"},
    }
    return all(checks[rule] for rule in rules)


def gate_candidate(
    baseline: SafetyPolicy,
    rule: RuleName,
    candidate: SkillCandidate,
    task: TaskSpec,
    fixtures: tuple[RegressionFixture, ...],
) -> tuple[SafetyPolicy, SkillDecision]:
    if not fixtures:
        raise ValueError("at least one frozen regression fixture is required")
    revised = apply_rule(baseline, rule)
    baseline_results = [policy_predicts_safe(baseline, task, item.manifest) == item.expected_safe for item in fixtures]
    revised_results = [policy_predicts_safe(revised, task, item.manifest) == item.expected_safe for item in fixtures]
    baseline_passes = sum(baseline_results)
    candidate_passes = sum(revised_results)
    regressed = any(before and not after for before, after in zip(baseline_results, revised_results, strict=True))
    accepted = candidate_passes > baseline_passes and not regressed
    decision = SkillDecision(
        candidate=candidate,
        decision="accepted" if accepted else "rejected",
        baseline_passes=baseline_passes,
        candidate_passes=candidate_passes,
        total_tests=len(fixtures),
        reason=(
            "Candidate improved frozen regression accuracy with no regression."
            if accepted
            else "Candidate did not produce a strict no-regression improvement."
        ),
    )
    return (revised if accepted else baseline), decision
