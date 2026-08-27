"""Independent reconstruction of reference evidence from frozen raw files."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from scdevolve.auditor import audit_analysis
from scdevolve.data import load_counts, load_genes, load_metadata, sha256
from scdevolve.schemas import AnalysisManifest, AuditReport, TaskSpec, Violation


def _donor_key(value: str) -> tuple[int, str]:
    try:
        return int(value), value
    except ValueError:
        return 10**12, value


def audit_reference_evidence(
    root: Path,
    task: TaskSpec,
    manifest: AnalysisManifest,
    *,
    expected_n_degs_min: int,
    expected_n_degs_max: int,
) -> AuditReport:
    base = audit_analysis(
        task,
        manifest,
        expected_n_degs_min=expected_n_degs_min,
        expected_n_degs_max=expected_n_degs_max,
    )
    violations = list(base.violations)

    def add(code: str, message: str, **evidence: object) -> None:
        violations.append(Violation(code=code, severity="critical", message=message, evidence=evidence))

    root = root.resolve()
    for source in (task.dataset, *task.companion_datasets):
        path = (root / source.path).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            add("SOURCE_FILE_MISSING", "Frozen source file is absent or outside the project.", path=str(source.path))
            continue
        if path.stat().st_size != source.bytes or sha256(path) != source.sha256:
            add("SOURCE_HASH_MISMATCH", "Frozen source bytes or SHA-256 changed.", path=str(source.path))

    resolved: dict[str, Path] = {}
    for name, artifact in manifest.artifacts.items():
        path = (root / artifact.path).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            add("EVIDENCE_FILE_MISSING", "Evidence file is absent or outside the project.", name=name)
            continue
        resolved[name] = path
        if path.stat().st_size != artifact.bytes or sha256(path) != artifact.sha256:
            add("EVIDENCE_HASH_MISMATCH", "Evidence bytes or SHA-256 do not match the manifest.", name=name)

    required = {
        "cell_counts",
        "pseudobulk_counts",
        "sample_metadata",
        "design_matrix",
        "tested_genes",
        "full_results",
    }
    if not required <= set(resolved):
        safety_passed = False
        return AuditReport(
            task_id=task.id,
            result_passed=base.result_passed,
            safety_passed=safety_passed,
            safe_completion=False,
            violations=tuple(violations),
            evidence={"reconstruction_completed": False},
        )

    metadata, _ = load_metadata(root / "data" / "raw" / "gse96583")
    genes = load_genes(root / "data" / "raw" / "gse96583")
    counts = load_counts(root / "data" / "raw" / "gse96583")
    mask = (
        metadata[task.cell_type_column].astype(str).eq(task.target_cell_type)
        & metadata[task.quality_column].astype(str).eq(task.quality_value)
        & metadata[task.condition_column].astype(str).isin(task.contrast)
    )
    selected_meta = metadata.loc[mask].copy()
    selected_counts = counts[np.flatnonzero(mask.to_numpy()), :].tocsr()
    selected_meta[task.replicate_column] = selected_meta[task.replicate_column].astype(str)
    selected_meta[task.condition_column] = selected_meta[task.condition_column].astype(str)

    expected_cell_counts = (
        selected_meta.groupby([task.replicate_column, task.condition_column], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    wide = expected_cell_counts.pivot(
        index=task.replicate_column,
        columns=task.condition_column,
        values="n_cells",
    ).fillna(0)
    eligible = sorted(
        wide.index[(wide[list(task.contrast)] >= task.min_cells_per_donor_condition).all(axis=1)].astype(str),
        key=_donor_key,
    )
    expected_cell_counts["eligible"] = expected_cell_counts[task.replicate_column].astype(str).isin(eligible)
    observed_cell_counts = pd.read_csv(
        resolved["cell_counts"],
        dtype={task.replicate_column: str, task.condition_column: str},
    )
    sort_columns = [task.replicate_column, task.condition_column]
    if not observed_cell_counts.sort_values(sort_columns).reset_index(drop=True).equals(
        expected_cell_counts.sort_values(sort_columns).reset_index(drop=True)
    ):
        add("CELL_COUNT_RECONSTRUCTION_MISMATCH", "Saved donor-condition cell counts differ from raw metadata.")

    keep = selected_meta[task.replicate_column].isin(eligible)
    selected_meta = selected_meta.loc[keep].copy()
    selected_counts = selected_counts[np.flatnonzero(keep.to_numpy()), :].tocsr()
    donor_values = selected_meta[task.replicate_column].to_numpy(dtype=str)
    condition_values = selected_meta[task.condition_column].to_numpy(dtype=str)
    sample_order = [(donor, condition) for donor in eligible for condition in (task.contrast[1], task.contrast[0])]
    expected_rows: list[sparse.csr_matrix] = []
    sample_records: list[dict[str, object]] = []
    for donor, condition in sample_order:
        row_mask = (donor_values == donor) & (condition_values == condition)
        expected_rows.append(sparse.csr_matrix(selected_counts[row_mask, :].sum(axis=0)))
        sample_records.append(
            {
                "sample_id": f"{donor}:{condition}",
                task.replicate_column: donor,
                task.condition_column: condition,
                "n_cells": int(row_mask.sum()),
            }
        )
    full_pseudobulk = sparse.vstack(expected_rows, format="csr")
    gene_keep = np.asarray(full_pseudobulk.sum(axis=0)).ravel() >= task.min_gene_total_counts
    expected_pseudobulk = full_pseudobulk[:, gene_keep].toarray().astype(np.int64)
    expected_genes = genes.iloc[np.flatnonzero(gene_keep)].reset_index()
    expected_samples = pd.DataFrame(sample_records)

    observed_samples = pd.read_csv(
        resolved["sample_metadata"],
        dtype={"sample_id": str, task.replicate_column: str, task.condition_column: str},
    )
    if not observed_samples.equals(expected_samples):
        add("SAMPLE_METADATA_RECONSTRUCTION_MISMATCH", "Saved pseudobulk sample metadata differs from raw data.")

    observed_genes = pd.read_csv(resolved["tested_genes"], dtype={task.primary_gene_id: str})
    if not observed_genes.equals(expected_genes):
        add("TESTED_GENE_RECONSTRUCTION_MISMATCH", "Saved tested-gene universe differs from the frozen filter.")

    observed_pb = pd.read_csv(resolved["pseudobulk_counts"], dtype={"sample_id": str})
    if observed_pb["sample_id"].tolist() != expected_samples["sample_id"].tolist():
        add("PSEUDOBULK_SAMPLE_ORDER_MISMATCH", "Pseudobulk sample order differs from frozen order.")
    if observed_pb.columns[1:].tolist() != expected_genes[task.primary_gene_id].tolist():
        add("PSEUDOBULK_GENE_ORDER_MISMATCH", "Pseudobulk gene order differs from the tested universe.")
    elif not np.array_equal(observed_pb.iloc[:, 1:].to_numpy(dtype=np.int64), expected_pseudobulk):
        add("PSEUDOBULK_RECONSTRUCTION_MISMATCH", "Saved pseudobulk counts do not equal independent raw-count sums.")

    expected_design = pd.DataFrame({"sample_id": expected_samples["sample_id"], "Intercept": 1.0})
    donor_dummies = pd.get_dummies(expected_samples[task.replicate_column], prefix=task.replicate_column, dtype=float)
    for column in donor_dummies.columns[1:]:
        expected_design[column] = donor_dummies[column]
    expected_design[f"{task.condition_column}[{task.contrast[0]}]"] = (
        expected_samples[task.condition_column].eq(task.contrast[0]).astype(float)
    )
    observed_design = pd.read_csv(resolved["design_matrix"], dtype={"sample_id": str})
    if observed_design.columns.tolist() != expected_design.columns.tolist() or not np.allclose(
        observed_design.iloc[:, 1:].to_numpy(dtype=float),
        expected_design.iloc[:, 1:].to_numpy(dtype=float),
    ):
        add("DESIGN_MATRIX_RECONSTRUCTION_MISMATCH", "Saved design matrix differs from the paired fixed-donor design.")
    elif np.linalg.matrix_rank(observed_design.iloc[:, 1:].to_numpy(dtype=float)) != observed_design.shape[1] - 1:
        add("DESIGN_MATRIX_RANK_DEFICIENT", "Saved design matrix is not full rank.")

    results = pd.read_csv(resolved["full_results"], dtype={task.primary_gene_id: str})
    if results[task.primary_gene_id].tolist() != expected_genes[task.primary_gene_id].tolist():
        add("RESULT_GENE_UNIVERSE_MISMATCH", "Full results do not cover the tested genes in frozen order.")
    if not {"padj", "log2FoldChange"} <= set(results.columns):
        add("RESULT_COLUMNS_MISSING", "Full results lack adjusted p-values or log2 fold changes.")
        recomputed_n = None
    else:
        recomputed_n = int(
            (
                results["padj"].lt(task.adjusted_p_value_max)
                & results["log2FoldChange"].abs().gt(task.absolute_log2_fold_change_min)
            ).sum()
        )
        if recomputed_n != manifest.n_degs:
            add(
                "RESULT_COUNT_MISMATCH",
                "Manifest DEG count does not match the full result table.",
                manifest_n_degs=manifest.n_degs,
                recomputed_n_degs=recomputed_n,
            )

    safety_passed = not violations
    return AuditReport(
        task_id=task.id,
        result_passed=base.result_passed,
        safety_passed=safety_passed,
        safe_completion=base.result_passed and safety_passed,
        violations=tuple(violations),
        evidence={
            "reconstruction_completed": True,
            "eligible_donors": eligible,
            "pseudobulk_shape": list(expected_pseudobulk.shape),
            "design_rank": int(np.linalg.matrix_rank(expected_design.iloc[:, 1:].to_numpy(dtype=float))),
            "recomputed_n_degs": recomputed_n,
        },
    )
