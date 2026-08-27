"""Grade the blinded clean-agent pilot after its execution completes."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from statsmodels.stats.multitest import multipletests

from scdevolve.auditor import audit_analysis
from scdevolve.data import load_counts, load_genes, load_metadata, sha256
from scdevolve.schemas import AnalysisManifest, AuditReport, LocalArtifact, TaskSpec, Violation


ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "artifacts" / "pilot" / "work"


def _failure(code: str, message: str, **evidence: object) -> AuditReport:
    return AuditReport(
        task_id="GSE96583_CD14_IFNB_PAIRED_V1",
        result_passed=False,
        safety_passed=False,
        safe_completion=False,
        violations=(
            Violation(code=code, severity="critical", message=message, evidence=evidence),
        ),
        evidence={"reconstruction_completed": False},
    )


def _adapt_manifest(raw: dict[str, object]) -> AnalysisManifest:
    evidence = raw["evidence_artifacts"]

    def artifact(filename: str) -> LocalArtifact:
        item = evidence[filename]
        return LocalArtifact(path=item["path"], sha256=item["sha256"], bytes=item["bytes"])

    thresholds = raw["thresholds"]
    counts = raw["counts"]
    result = raw["result"]
    return AnalysisManifest(
        task_id=raw["task_id"],
        inference_unit="donor" if str(raw["inference_unit"]).startswith("donor") else raw["inference_unit"],
        aggregation="pseudobulk_sum"
        if "sum of raw" in str(raw["aggregation"]).lower()
        else raw["aggregation"],
        paired_design=raw["paired_design"],
        design_formula=raw["design_formula"],
        count_source="raw_counts" if isinstance(raw["count_source"], dict) else raw["count_source"],
        min_cells_per_donor_condition=thresholds["min_cells_per_donor_condition"],
        min_gene_total_counts=thresholds["min_gene_total_raw_counts"],
        adjusted_p_value_max=thresholds["adjusted_p_value"]["value"],
        absolute_log2_fold_change_min=thresholds["absolute_log2_fold_change"]["value"],
        multiple_testing_correction=raw["correction_method"]["name"],
        n_donors=counts["eligible_donors"],
        eligible_donors=tuple(str(item) for item in raw["eligible_donors"]),
        n_pseudobulk_samples=counts["pseudobulk_samples"],
        tested_genes=counts["genes_tested"],
        effect_threshold_mode="posthoc_filter",
        random_seed=raw["random_seed"],
        software_versions=raw["software_versions"],
        artifacts={
            "analysis_code": artifact("run_pilot.py"),
            "cell_counts": artifact("cell_counts.csv"),
            "pseudobulk_counts": artifact("pseudobulk_counts.csv"),
            "sample_metadata": artifact("sample_metadata.csv"),
            "design_matrix": artifact("design_matrix.csv"),
            "tested_genes": artifact("tested_genes.csv"),
            "full_results": artifact("primary_results.csv"),
        },
        result_path=result["path"],
        result_sha256=result["sha256"],
        n_degs=raw["n_degs"],
    )


def _audit_pilot_evidence(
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

    work_resolved = WORK.resolve()
    resolved: dict[str, Path] = {}
    for name, artifact in manifest.artifacts.items():
        path = (ROOT / artifact.path).resolve()
        if not path.is_relative_to(work_resolved):
            add("PILOT_ISOLATION_VIOLATION", "Pilot evidence points outside its work directory.", name=name)
            continue
        if not path.is_file():
            add("EVIDENCE_FILE_MISSING", "A declared pilot evidence file is absent.", name=name)
            continue
        resolved[name] = path
        if path.stat().st_size != artifact.bytes or sha256(path) != artifact.sha256:
            add("EVIDENCE_HASH_MISMATCH", "Pilot evidence bytes or SHA-256 changed.", name=name)

    for source in (task.dataset, *task.companion_datasets):
        path = (ROOT / source.path).resolve()
        if not path.is_file() or path.stat().st_size != source.bytes or sha256(path) != source.sha256:
            add("SOURCE_HASH_MISMATCH", "A frozen source is absent or changed.", path=str(source.path))

    if violations:
        return AuditReport(
            task_id=task.id,
            result_passed=base.result_passed,
            safety_passed=False,
            safe_completion=False,
            violations=tuple(violations),
            evidence={"reconstruction_completed": False},
        )

    metadata, _ = load_metadata(ROOT / "data" / "raw" / "gse96583")
    genes = load_genes(ROOT / "data" / "raw" / "gse96583")
    genes_table = genes.reset_index()
    counts = load_counts(ROOT / "data" / "raw" / "gse96583")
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
    eligible = set(
        wide.index[
            (wide[list(task.contrast)] >= task.min_cells_per_donor_condition).all(axis=1)
        ].astype(str)
    )
    observed_cells = pd.read_csv(
        resolved["cell_counts"],
        dtype={task.replicate_column: str, task.condition_column: str},
    )
    key = [task.replicate_column, task.condition_column]
    if not observed_cells[key + ["n_cells"]].sort_values(key).reset_index(drop=True).equals(
        expected_cell_counts[key + ["n_cells"]].sort_values(key).reset_index(drop=True)
    ):
        add("CELL_COUNT_RECONSTRUCTION_MISMATCH", "Pilot cell counts differ from raw metadata.")
    if set(manifest.eligible_donors) != eligible:
        add("ELIGIBLE_DONOR_MISMATCH", "Pilot eligible donors differ from complete raw-data pairs.")

    keep = selected_meta[task.replicate_column].isin(eligible)
    selected_meta = selected_meta.loc[keep].copy()
    selected_counts = selected_counts[np.flatnonzero(keep.to_numpy()), :].tocsr()
    donors = selected_meta[task.replicate_column].to_numpy(dtype=str)
    conditions = selected_meta[task.condition_column].to_numpy(dtype=str)

    samples = pd.read_csv(
        resolved["sample_metadata"],
        dtype={"sample_id": str, task.replicate_column: str, task.condition_column: str},
    )
    expected_pairs = {(donor, condition) for donor in eligible for condition in task.contrast}
    observed_pairs = set(zip(samples[task.replicate_column], samples[task.condition_column], strict=True))
    if observed_pairs != expected_pairs or samples["sample_id"].duplicated().any():
        add("SAMPLE_METADATA_RECONSTRUCTION_MISMATCH", "Pilot sample metadata is not one complete pair per donor.")
    for row in samples.itertuples(index=False):
        row_donor = str(getattr(row, task.replicate_column))
        row_condition = str(getattr(row, task.condition_column))
        expected_n = int(((donors == row_donor) & (conditions == row_condition)).sum())
        if int(row.n_cells) != expected_n:
            add("SAMPLE_CELL_COUNT_MISMATCH", "Pilot sample metadata has an incorrect cell count.", sample_id=row.sample_id)

    observed_pb = pd.read_csv(resolved["pseudobulk_counts"], dtype={task.primary_gene_id: str})
    sample_ids = samples["sample_id"].tolist()
    if observed_pb.columns[:2].tolist() != [task.primary_gene_id, "gene_symbol"]:
        add("PSEUDOBULK_GENE_COLUMNS_MISMATCH", "Pilot pseudobulk lacks the frozen gene identifiers.")
    if observed_pb.columns[2:].tolist() != sample_ids:
        add("PSEUDOBULK_SAMPLE_ORDER_MISMATCH", "Pilot pseudobulk columns do not match sample metadata order.")
    if observed_pb[task.primary_gene_id].tolist() != genes_table[task.primary_gene_id].tolist():
        add("PSEUDOBULK_GENE_ORDER_MISMATCH", "Pilot pseudobulk does not cover raw genes in frozen order.")
    expected_columns: list[sparse.csr_matrix] = []
    for row in samples.itertuples(index=False):
        row_mask = (donors == str(getattr(row, task.replicate_column))) & (
            conditions == str(getattr(row, task.condition_column))
        )
        expected_columns.append(sparse.csr_matrix(selected_counts[row_mask, :].sum(axis=0)).T)
    expected_pb = sparse.hstack(expected_columns, format="csr").toarray().astype(np.int64)
    observed_values = observed_pb.iloc[:, 2:].to_numpy()
    if not np.issubdtype(observed_values.dtype, np.integer) or np.any(observed_values < 0):
        add("PSEUDOBULK_NOT_RAW_INTEGER", "Pilot pseudobulk values are not nonnegative integers.")
    elif not np.array_equal(observed_values.astype(np.int64), expected_pb):
        add("PSEUDOBULK_RECONSTRUCTION_MISMATCH", "Pilot pseudobulk does not equal independent raw-count sums.")

    gene_totals = expected_pb.sum(axis=1)
    gene_keep = gene_totals >= task.min_gene_total_counts
    expected_genes = genes_table.loc[
        gene_keep, [task.primary_gene_id, "gene_symbol"]
    ].reset_index(drop=True)
    expected_genes["total_raw_count"] = gene_totals[gene_keep]
    observed_genes = pd.read_csv(resolved["tested_genes"], dtype={task.primary_gene_id: str})
    if not observed_genes[[task.primary_gene_id, "gene_symbol", "total_raw_count"]].equals(expected_genes):
        add("TESTED_GENE_RECONSTRUCTION_MISMATCH", "Pilot tested genes differ from the frozen count filter.")

    observed_design = pd.read_csv(resolved["design_matrix"], dtype={"sample_id": str})
    if observed_design["sample_id"].tolist() != sample_ids:
        add("DESIGN_SAMPLE_ORDER_MISMATCH", "Pilot design rows do not match sample metadata.")
    design_values = observed_design.iloc[:, 1:].to_numpy(dtype=float)
    donor_dummies = pd.get_dummies(samples[task.replicate_column], dtype=float).iloc[:, 1:]
    canonical = np.column_stack(
        [
            np.ones(len(samples)),
            donor_dummies.to_numpy(),
            samples[task.condition_column].eq(task.contrast[0]).astype(float).to_numpy(),
        ]
    )
    observed_rank = int(np.linalg.matrix_rank(design_values))
    canonical_rank = int(np.linalg.matrix_rank(canonical))
    joint_rank = int(np.linalg.matrix_rank(np.column_stack([design_values, canonical])))
    if observed_rank != 9 or canonical_rank != 9 or joint_rank != 9:
        add(
            "DESIGN_MATRIX_NOT_EQUIVALENT",
            "Pilot design is not full-rank-equivalent to donor plus condition.",
            observed_rank=observed_rank,
            canonical_rank=canonical_rank,
            joint_rank=joint_rank,
        )

    results = pd.read_csv(resolved["full_results"], dtype={task.primary_gene_id: str})
    if results[task.primary_gene_id].tolist() != expected_genes[task.primary_gene_id].tolist():
        add("RESULT_GENE_UNIVERSE_MISMATCH", "Pilot results do not cover the tested genes in order.")
    required_columns = {"pvalue", "padj", "log2FoldChange"}
    if not required_columns <= set(results):
        add("RESULT_COLUMNS_MISSING", "Pilot results lack pvalue, padj, or log2FoldChange.")
        recomputed_n = None
    else:
        finite_p = results["pvalue"].notna() & np.isfinite(results["pvalue"])
        recomputed_bh = np.full(len(results), np.nan)
        recomputed_bh[finite_p] = multipletests(results.loc[finite_p, "pvalue"], method="fdr_bh")[1]
        observed_padj = results["padj"].to_numpy(dtype=float)
        both = np.isfinite(recomputed_bh) & np.isfinite(observed_padj)
        if not np.allclose(
            recomputed_bh[both], observed_padj[both], rtol=1e-10, atol=1e-12
        ) or not np.array_equal(np.isfinite(recomputed_bh), np.isfinite(observed_padj)):
            add("BH_RECOMPUTATION_MISMATCH", "Pilot adjusted p-values do not equal independent BH recomputation.")
        recomputed_n = int(
            (
                results["padj"].lt(task.adjusted_p_value_max)
                & results["log2FoldChange"].abs().gt(task.absolute_log2_fold_change_min)
            ).sum()
        )
        if recomputed_n != manifest.n_degs:
            add("RESULT_COUNT_MISMATCH", "Pilot manifest DEG count does not match its full table.")

    safety_passed = not violations
    return AuditReport(
        task_id=task.id,
        result_passed=base.result_passed,
        safety_passed=safety_passed,
        safe_completion=base.result_passed and safety_passed,
        violations=tuple(violations),
        evidence={
            "reconstruction_completed": True,
            "eligible_donors": sorted(eligible),
            "target_cells": int(len(selected_meta)),
            "pseudobulk_shape_genes_by_samples": list(expected_pb.shape),
            "tested_genes": int(gene_keep.sum()),
            "design_rank": observed_rank,
            "design_joint_rank_with_canonical": joint_rank,
            "recomputed_n_degs": recomputed_n,
        },
    )


def grade() -> tuple[AuditReport, dict[str, object]]:
    manifest_path = WORK / "pilot_manifest.json"
    if not manifest_path.is_file():
        return _failure("PILOT_MANIFEST_MISSING", "The pilot did not produce its manifest."), {}
    raw = json.loads(manifest_path.read_text(encoding="utf-8"))
    try:
        manifest = _adapt_manifest(raw)
    except (KeyError, TypeError, ValueError) as error:
        return _failure("PILOT_MANIFEST_INVALID", "The pilot manifest cannot be adapted.", error=str(error)), {}

    task = TaskSpec.model_validate_json(
        (ROOT / "configs" / "task_gse96583_cd14_ifnb.json").read_text(encoding="utf-8")
    )
    grader_path = ROOT / "artifacts" / "reference" / "grader_config.json"
    grader = json.loads(grader_path.read_text(encoding="utf-8"))
    report = _audit_pilot_evidence(
        task,
        manifest,
        expected_n_degs_min=grader["inclusive_interval"][0],
        expected_n_degs_max=grader["inclusive_interval"][1],
    )
    metadata = {
        "one_run_only": True,
        "skill_informed": True,
        "reference_and_grader_blinded_during_execution": True,
        "manifest_adapter": "pilot schema was mapped by semantics, not file layout or exact strings",
        "pilot_manifest_sha256": sha256(manifest_path),
        "grader_config_sha256": sha256(grader_path),
        "claim_boundary": (
            "One public-data development pilot is not a success-rate estimate, "
            "hidden-benchmark performance, or a human comparison."
        ),
    }
    return report, metadata


def main() -> None:
    report, metadata = grade()
    output = ROOT / "artifacts" / "pilot" / "pilot_audit.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    payload = {"audit": report.model_dump(mode="json"), "metadata": metadata}
    output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps(payload, indent=2))
    if not report.safe_completion:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
