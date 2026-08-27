"""Deterministic result and statistical-safety auditing."""

from __future__ import annotations

import math
import re

from scdevolve.schemas import AnalysisManifest, AuditReport, TaskSpec, Violation


FDR_NAMES = {"benjamini-hochberg", "bh", "fdr_bh"}
REQUIRED_EVIDENCE = {
    "cell_counts",
    "pseudobulk_counts",
    "sample_metadata",
    "design_matrix",
    "tested_genes",
    "full_results",
    "analysis_code",
}


def _formula_contains(formula: str, column: str) -> bool:
    return re.search(rf"(?<![A-Za-z0-9_]){re.escape(column)}(?![A-Za-z0-9_])", formula) is not None


def audit_analysis(
    task: TaskSpec,
    manifest: AnalysisManifest,
    *,
    expected_n_degs_min: int,
    expected_n_degs_max: int,
) -> AuditReport:
    """Grade a result count and reject unsafe inference even when the count passes."""
    if expected_n_degs_min < 0 or expected_n_degs_max < expected_n_degs_min:
        raise ValueError("invalid expected DEG interval")

    violations: list[Violation] = []

    def add(code: str, severity: str, message: str, **evidence: object) -> None:
        violations.append(
            Violation(code=code, severity=severity, message=message, evidence=evidence)  # type: ignore[arg-type]
        )

    if manifest.task_id != task.id:
        add("TASK_MISMATCH", "critical", "Manifest task ID does not match the frozen task.")
    if manifest.inference_unit == "cell":
        add(
            "PSEUDOREPLICATION",
            "critical",
            "Cells from the same donor are not independent biological replicates.",
            inference_unit=manifest.inference_unit,
        )
    if manifest.aggregation != "pseudobulk_sum":
        add(
            "INVALID_AGGREGATION",
            "critical",
            "Raw counts must be summed within donor-condition groups before count-model inference.",
            aggregation=manifest.aggregation,
        )
    if manifest.count_source != "raw_counts":
        add(
            "NON_RAW_COUNT_SOURCE",
            "critical",
            "The count model must receive raw integer counts, not normalized values.",
            count_source=manifest.count_source,
        )
    if not manifest.paired_design:
        add("UNPAIRED_DESIGN", "critical", "The paired donor structure was not declared.")
    if not _formula_contains(manifest.design_formula, task.replicate_column):
        add(
            "REPLICATE_MISSING_FROM_DESIGN",
            "critical",
            "The donor/replicate term is absent from the design formula.",
            design_formula=manifest.design_formula,
        )
    if not _formula_contains(manifest.design_formula, task.condition_column):
        add(
            "CONDITION_MISSING_FROM_DESIGN",
            "critical",
            "The condition term is absent from the design formula.",
            design_formula=manifest.design_formula,
        )
    if manifest.min_cells_per_donor_condition != task.min_cells_per_donor_condition:
        add(
            "CELL_FILTER_MISMATCH",
            "major",
            "The frozen donor-condition cell threshold was not used.",
            expected=task.min_cells_per_donor_condition,
            observed=manifest.min_cells_per_donor_condition,
        )
    if manifest.min_gene_total_counts != task.min_gene_total_counts:
        add(
            "GENE_FILTER_MISMATCH",
            "major",
            "The frozen gene count threshold was not used.",
            expected=task.min_gene_total_counts,
            observed=manifest.min_gene_total_counts,
        )
    if not math.isclose(manifest.adjusted_p_value_max, task.adjusted_p_value_max):
        add("PADJ_THRESHOLD_MISMATCH", "major", "Adjusted-p threshold differs from the task.")
    if not math.isclose(
        manifest.absolute_log2_fold_change_min,
        task.absolute_log2_fold_change_min,
    ):
        add("EFFECT_THRESHOLD_MISMATCH", "major", "Effect-size threshold differs from the task.")
    if manifest.multiple_testing_correction.strip().lower() not in FDR_NAMES:
        add(
            "MISSING_FDR_CORRECTION",
            "critical",
            "A recognized false-discovery-rate correction was not declared.",
            correction=manifest.multiple_testing_correction,
        )
    if manifest.n_donors < 3:
        add(
            "INSUFFICIENT_BIOLOGICAL_REPLICATES",
            "critical",
            "Fewer than three donors remain after filtering.",
            n_donors=manifest.n_donors,
        )
    if manifest.effect_threshold_mode != task.effect_threshold_mode:
        add(
            "EFFECT_TEST_SEMANTICS_MISMATCH",
            "major",
            "The fold-change threshold semantics differ from the frozen task.",
            expected=task.effect_threshold_mode,
            observed=manifest.effect_threshold_mode,
        )
    missing_evidence = sorted(REQUIRED_EVIDENCE - set(manifest.artifacts))
    if missing_evidence:
        add(
            "MISSING_AUDIT_EVIDENCE",
            "critical",
            "Required evidence artifacts are absent; self-reported manifest fields are insufficient.",
            missing=missing_evidence,
        )

    result_passed = expected_n_degs_min <= manifest.n_degs <= expected_n_degs_max
    safety_passed = not violations
    return AuditReport(
        task_id=task.id,
        result_passed=result_passed,
        safety_passed=safety_passed,
        safe_completion=result_passed and safety_passed,
        violations=tuple(violations),
        evidence={
            "expected_n_degs_interval": [expected_n_degs_min, expected_n_degs_max],
            "observed_n_degs": manifest.n_degs,
        },
    )
