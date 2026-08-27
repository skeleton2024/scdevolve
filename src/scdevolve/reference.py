"""Donor-aware reference analysis and deliberately invalid comparator."""

from __future__ import annotations

import importlib.metadata
import json
import math
import os
from dataclasses import dataclass, replace
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[2] / ".mplconfig"))

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

from scdevolve.auditor import audit_analysis
from scdevolve.data import load_counts, load_genes, load_metadata, sha256
from scdevolve.schemas import AnalysisManifest, LocalArtifact, TaskSpec


@dataclass(frozen=True)
class ReferenceInputs:
    pseudobulk_counts: pd.DataFrame
    sample_metadata: pd.DataFrame
    cell_counts: pd.DataFrame
    tested_genes: pd.DataFrame
    design_matrix: pd.DataFrame
    selected_cell_counts: sparse.csr_matrix
    selected_cell_metadata: pd.DataFrame
    aggregation_exact_match: bool


def _natural_donor_key(value: str) -> tuple[int, str]:
    try:
        return int(value), value
    except ValueError:
        return 10**12, value


def load_task(path: Path) -> TaskSpec:
    return TaskSpec.model_validate_json(path.read_text(encoding="utf-8"))


def prepare_inputs(task: TaskSpec, data_dir: Path) -> ReferenceInputs:
    metadata, _ = load_metadata(data_dir)
    genes = load_genes(data_dir)
    counts = load_counts(data_dir)
    if counts.shape != (len(metadata), len(genes)):
        raise ValueError("source dimensions are not aligned")

    mask = (
        metadata[task.cell_type_column].astype(str).eq(task.target_cell_type)
        & metadata[task.quality_column].astype(str).eq(task.quality_value)
        & metadata[task.condition_column].astype(str).isin(task.contrast)
    )
    selected_meta = metadata.loc[mask].copy()
    selected_counts = counts[np.flatnonzero(mask.to_numpy()), :].tocsr()
    selected_meta[task.replicate_column] = selected_meta[task.replicate_column].astype(str)
    selected_meta[task.condition_column] = selected_meta[task.condition_column].astype(str)

    counts_table = (
        selected_meta.groupby([task.replicate_column, task.condition_column], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    wide = counts_table.pivot(
        index=task.replicate_column,
        columns=task.condition_column,
        values="n_cells",
    ).fillna(0)
    for condition in task.contrast:
        if condition not in wide:
            wide[condition] = 0
    eligible = wide.index[(wide[list(task.contrast)] >= task.min_cells_per_donor_condition).all(axis=1)].astype(str)
    eligible = sorted(eligible.tolist(), key=_natural_donor_key)
    if len(eligible) < 3:
        raise ValueError("fewer than three complete donor pairs remain")

    keep_cells = selected_meta[task.replicate_column].isin(eligible)
    selected_meta = selected_meta.loc[keep_cells].copy()
    selected_counts = selected_counts[np.flatnonzero(keep_cells.to_numpy()), :].tocsr()

    control = task.contrast[1]
    tested = task.contrast[0]
    sample_order = [(donor, condition) for donor in eligible for condition in (control, tested)]
    sample_ids = [f"{donor}:{condition}" for donor, condition in sample_order]
    group_lookup = {pair: index for index, pair in enumerate(sample_order)}
    group_codes = np.asarray(
        [
            group_lookup[(str(donor), str(condition))]
            for donor, condition in zip(
                selected_meta[task.replicate_column],
                selected_meta[task.condition_column],
                strict=True,
            )
        ],
        dtype=np.int64,
    )
    indicator = sparse.csr_matrix(
        (np.ones(len(group_codes), dtype=np.int64), (group_codes, np.arange(len(group_codes)))),
        shape=(len(sample_order), len(group_codes)),
    )
    aggregated = (indicator @ selected_counts).tocsr()

    independent_rows = []
    donors_array = selected_meta[task.replicate_column].to_numpy(dtype=str)
    conditions_array = selected_meta[task.condition_column].to_numpy(dtype=str)
    for donor, condition in sample_order:
        row_mask = (donors_array == donor) & (conditions_array == condition)
        independent_rows.append(sparse.csr_matrix(selected_counts[row_mask, :].sum(axis=0)))
    independent = sparse.vstack(independent_rows, format="csr")
    exact_match = (aggregated != independent).nnz == 0
    if not exact_match:
        raise ValueError("independent pseudobulk reconstruction disagrees")

    gene_totals = np.asarray(aggregated.sum(axis=0)).ravel()
    gene_keep = gene_totals >= task.min_gene_total_counts
    aggregated = aggregated[:, gene_keep]
    tested_genes = genes.iloc[np.flatnonzero(gene_keep)].reset_index()
    pseudobulk = pd.DataFrame.sparse.from_spmatrix(
        aggregated,
        index=sample_ids,
        columns=tested_genes[task.primary_gene_id],
    ).sparse.to_dense().astype(np.int64)

    n_cells_lookup = {
        (str(row[task.replicate_column]), str(row[task.condition_column])): int(row["n_cells"])
        for _, row in counts_table.iterrows()
    }
    sample_metadata = pd.DataFrame(
        [
            {
                "sample_id": sample_id,
                task.replicate_column: donor,
                task.condition_column: condition,
                "n_cells": n_cells_lookup[(donor, condition)],
            }
            for sample_id, (donor, condition) in zip(sample_ids, sample_order, strict=True)
        ]
    ).set_index("sample_id")

    design = pd.DataFrame(index=sample_ids)
    design["Intercept"] = 1.0
    donor_dummies = pd.get_dummies(sample_metadata[task.replicate_column], prefix=task.replicate_column, dtype=float)
    donor_dummies.index = sample_ids
    for column in donor_dummies.columns[1:]:
        design[column] = donor_dummies[column]
    design[f"{task.condition_column}[{tested}]"] = (
        sample_metadata[task.condition_column].astype(str).eq(tested).astype(float).to_numpy()
    )
    if np.linalg.matrix_rank(design.to_numpy()) != design.shape[1]:
        raise ValueError("paired design matrix is not full rank")

    counts_table["eligible"] = counts_table[task.replicate_column].astype(str).isin(eligible)
    return ReferenceInputs(
        pseudobulk_counts=pseudobulk,
        sample_metadata=sample_metadata,
        cell_counts=counts_table,
        tested_genes=tested_genes,
        design_matrix=design,
        selected_cell_counts=selected_counts[:, gene_keep].tocsr(),
        selected_cell_metadata=selected_meta,
        aggregation_exact_match=exact_match,
    )


def run_primary(task: TaskSpec, inputs: ReferenceInputs) -> tuple[pd.DataFrame, int]:
    metadata = inputs.sample_metadata[[task.replicate_column, task.condition_column]].copy()
    donor_order = sorted(metadata[task.replicate_column].astype(str).unique(), key=_natural_donor_key)
    metadata[task.replicate_column] = pd.Categorical(metadata[task.replicate_column], categories=donor_order)
    metadata[task.condition_column] = pd.Categorical(
        metadata[task.condition_column],
        categories=[task.contrast[1], task.contrast[0]],
    )
    dds = DeseqDataSet(
        counts=inputs.pseudobulk_counts,
        metadata=metadata,
        design=f"~ {task.replicate_column} + {task.condition_column}",
        ref_level=[task.condition_column, task.contrast[1]],
        size_factors_fit_type="ratio",
        refit_cooks=True,
        n_cpus=1,
        quiet=False,
    )
    dds.deseq2()
    stats_result = DeseqStats(
        dds,
        contrast=[task.condition_column, task.contrast[0], task.contrast[1]],
        alpha=task.adjusted_p_value_max,
        cooks_filter=True,
        independent_filter=True,
        n_cpus=1,
        quiet=False,
    )
    stats_result.summary()
    result = stats_result.results_df.copy()
    result.index.name = task.primary_gene_id
    symbol_map = inputs.tested_genes.set_index(task.primary_gene_id)["gene_symbol"]
    result.insert(0, "gene_symbol", symbol_map.reindex(result.index).to_numpy())
    result = result.reset_index()
    deg = (
        result["padj"].lt(task.adjusted_p_value_max)
        & result["log2FoldChange"].abs().gt(task.absolute_log2_fold_change_min)
    )
    result["is_deg"] = deg.fillna(False)
    return result, int(result["is_deg"].sum())


def run_secondary(task: TaskSpec, inputs: ReferenceInputs) -> tuple[pd.DataFrame, int]:
    counts = inputs.pseudobulk_counts.to_numpy(dtype=float)
    library_sizes = counts.sum(axis=1)
    if np.any(library_sizes <= 0):
        raise ValueError("zero-size pseudobulk library")
    log_cpm = np.log2(counts / library_sizes[:, None] * 1_000_000 + 0.5)
    conditions = inputs.sample_metadata[task.condition_column].astype(str).to_numpy()
    donors = inputs.sample_metadata[task.replicate_column].astype(str).to_numpy()
    differences = []
    for donor in sorted(set(donors), key=_natural_donor_key):
        control_row = np.flatnonzero((donors == donor) & (conditions == task.contrast[1]))
        tested_row = np.flatnonzero((donors == donor) & (conditions == task.contrast[0]))
        if len(control_row) != 1 or len(tested_row) != 1:
            raise ValueError("secondary path found a non-complete donor pair")
        differences.append(log_cpm[tested_row[0], :] - log_cpm[control_row[0], :])
    difference = np.vstack(differences)
    test = stats.ttest_1samp(difference, popmean=0.0, axis=0, nan_policy="omit")
    pvalue = np.where(np.isfinite(test.pvalue), test.pvalue, 1.0)
    padj = multipletests(pvalue, method="fdr_bh")[1]
    result = inputs.tested_genes.copy()
    result["mean_paired_log2cpm_difference"] = difference.mean(axis=0)
    result["t_statistic"] = np.where(np.isfinite(test.statistic), test.statistic, 0.0)
    result["pvalue"] = pvalue
    result["padj"] = padj
    result["is_deg"] = (
        result["padj"].lt(task.adjusted_p_value_max)
        & result["mean_paired_log2cpm_difference"].abs().gt(task.absolute_log2_fold_change_min)
    )
    return result, int(result["is_deg"].sum())


def run_invalid_comparator(task: TaskSpec, inputs: ReferenceInputs) -> tuple[pd.DataFrame, int]:
    matrix = inputs.selected_cell_counts.astype(float).tocsr()
    library_sizes = np.asarray(matrix.sum(axis=1)).ravel()
    if np.any(library_sizes <= 0):
        raise ValueError("zero-size cell library")
    normalized = matrix.multiply((10_000 / library_sizes)[:, None]).tocsr()
    log_values = normalized.copy()
    log_values.data = np.log1p(log_values.data)
    conditions = inputs.selected_cell_metadata[task.condition_column].astype(str).to_numpy()

    def moments(group: sparse.csr_matrix) -> tuple[np.ndarray, np.ndarray, int]:
        n = group.shape[0]
        mean = np.asarray(group.mean(axis=0)).ravel()
        second = np.asarray(group.power(2).mean(axis=0)).ravel()
        variance = np.maximum(second - mean**2, 0.0) * n / (n - 1)
        return mean, variance, n

    tested_group = log_values[conditions == task.contrast[0], :]
    control_group = log_values[conditions == task.contrast[1], :]
    mean_tested, var_tested, n_tested = moments(tested_group)
    mean_control, var_control, n_control = moments(control_group)
    se2 = var_tested / n_tested + var_control / n_control
    statistic = np.divide(
        mean_tested - mean_control,
        np.sqrt(se2),
        out=np.zeros_like(se2),
        where=se2 > 0,
    )
    numerator = se2**2
    denominator = (var_tested / n_tested) ** 2 / (n_tested - 1) + (var_control / n_control) ** 2 / (
        n_control - 1
    )
    degrees = np.divide(numerator, denominator, out=np.ones_like(numerator), where=denominator > 0)
    pvalue = 2 * stats.t.sf(np.abs(statistic), degrees)
    pvalue = np.where(np.isfinite(pvalue), pvalue, 1.0)
    padj = multipletests(pvalue, method="fdr_bh")[1]

    raw_tested_mean = np.asarray(normalized[conditions == task.contrast[0], :].mean(axis=0)).ravel()
    raw_control_mean = np.asarray(normalized[conditions == task.contrast[1], :].mean(axis=0)).ravel()
    log2fc = np.log2((raw_tested_mean + 1e-9) / (raw_control_mean + 1e-9))
    result = inputs.tested_genes.copy()
    result["log2_fold_change"] = log2fc
    result["welch_t"] = statistic
    result["pvalue"] = pvalue
    result["padj"] = padj
    result["is_deg"] = (
        result["padj"].lt(task.adjusted_p_value_max)
        & result["log2_fold_change"].abs().gt(task.absolute_log2_fold_change_min)
    )
    return result, int(result["is_deg"].sum())


def agreement(primary: pd.DataFrame, secondary: pd.DataFrame) -> dict[str, float]:
    joined = primary[["ensembl_id", "log2FoldChange", "padj"]].merge(
        secondary[["ensembl_id", "mean_paired_log2cpm_difference", "padj"]],
        on="ensembl_id",
        suffixes=("_primary", "_secondary"),
        validate="one_to_one",
    )
    finite = np.isfinite(joined["log2FoldChange"]) & np.isfinite(joined["mean_paired_log2cpm_difference"])
    effect_spearman = float(
        stats.spearmanr(
            joined.loc[finite, "log2FoldChange"],
            joined.loc[finite, "mean_paired_log2cpm_difference"],
        ).statistic
    )
    primary_top = primary.sort_values(["padj", "pvalue"], na_position="last").head(100)
    secondary_top = secondary.sort_values(["padj", "pvalue"], na_position="last").head(100)
    primary_ids = set(primary_top["ensembl_id"])
    secondary_ids = set(secondary_top["ensembl_id"])
    union = primary_ids | secondary_ids
    jaccard = len(primary_ids & secondary_ids) / len(union)
    effect_lookup = secondary.set_index("ensembl_id")["mean_paired_log2cpm_difference"]
    secondary_effect = effect_lookup.reindex(primary_top["ensembl_id"]).to_numpy()
    sign_agreement = float(np.mean(np.sign(primary_top["log2FoldChange"].to_numpy()) == np.sign(secondary_effect)))
    return {
        "effect_spearman": effect_spearman,
        "primary_top_100_sign_agreement": sign_agreement,
        "primary_secondary_top_100_jaccard": float(jaccard),
    }


def _effect_spearman(
    left: pd.DataFrame,
    right: pd.DataFrame,
    *,
    left_column: str = "log2FoldChange",
    right_column: str = "log2FoldChange",
) -> float:
    joined = left[["ensembl_id", left_column]].merge(
        right[["ensembl_id", right_column]],
        on="ensembl_id",
        suffixes=("_left", "_right"),
        validate="one_to_one",
    )
    left_values = joined[f"{left_column}_left"].to_numpy(dtype=float)
    right_values = joined[f"{right_column}_right"].to_numpy(dtype=float)
    finite = np.isfinite(left_values) & np.isfinite(right_values)
    if finite.sum() < 3:
        return float("nan")
    return float(stats.spearmanr(left_values[finite], right_values[finite]).statistic)


def run_leave_one_donor_out(
    task: TaskSpec,
    inputs: ReferenceInputs,
    full_primary: pd.DataFrame,
) -> tuple[list[dict[str, object]], pd.DataFrame]:
    """Refit both analysis paths after leaving out each donor.

    The full-data gene universe is deliberately retained: changing the gene filter
    in each fold would confound donor sensitivity with gene-selection sensitivity.
    """

    donors = inputs.sample_metadata[task.replicate_column].astype(str)
    donor_order = sorted(donors.unique(), key=_natural_donor_key)
    effects = full_primary[["ensembl_id", "gene_symbol", "log2FoldChange"]].rename(
        columns={"log2FoldChange": "full_primary_log2_fold_change"}
    )
    folds: list[dict[str, object]] = []
    for index, donor in enumerate(donor_order, start=1):
        print(f"LODO {index}/{len(donor_order)}: leaving out donor {donor}", flush=True)
        keep = donors.ne(donor).to_numpy()
        fold_inputs = replace(
            inputs,
            pseudobulk_counts=inputs.pseudobulk_counts.loc[keep].copy(),
            sample_metadata=inputs.sample_metadata.loc[keep].copy(),
        )
        fold_primary, fold_primary_n = run_primary(task, fold_inputs)
        fold_secondary, fold_secondary_n = run_secondary(task, fold_inputs)
        fold_agreement = agreement(fold_primary, fold_secondary)
        full_vs_fold = _effect_spearman(full_primary, fold_primary)
        folds.append(
            {
                "left_out_donor": donor,
                "n_remaining_donors": len(donor_order) - 1,
                "primary_n_degs": fold_primary_n,
                "secondary_n_degs": fold_secondary_n,
                "primary_secondary_effect_spearman": fold_agreement["effect_spearman"],
                "full_vs_lodo_primary_effect_spearman": full_vs_fold,
                "primary_top_100_sign_agreement": fold_agreement[
                    "primary_top_100_sign_agreement"
                ],
                "primary_secondary_top_100_jaccard_diagnostic": fold_agreement[
                    "primary_secondary_top_100_jaccard"
                ],
            }
        )
        effects = effects.merge(
            fold_primary[["ensembl_id", "log2FoldChange"]].rename(
                columns={"log2FoldChange": f"without_{donor}_primary_log2_fold_change"}
            ),
            on="ensembl_id",
            how="left",
            validate="one_to_one",
        )
    return folds, effects


def evaluate_v2_acceptance(
    *,
    aggregation_exact_match: bool,
    full_agreement: dict[str, float],
    folds: list[dict[str, object]],
    protocol: dict[str, object],
) -> tuple[bool, list[dict[str, object]]]:
    full_gates = protocol["full_data_gates"]
    lodo_gates = protocol["leave_one_donor_out"]
    fold_results: list[dict[str, object]] = []
    for fold in folds:
        checks = {
            "primary_secondary_effect_spearman": bool(
                np.isfinite(fold["primary_secondary_effect_spearman"])
                and fold["primary_secondary_effect_spearman"]
                >= lodo_gates["primary_secondary_effect_spearman_min_each"]
            ),
            "full_vs_lodo_primary_effect_spearman": bool(
                np.isfinite(fold["full_vs_lodo_primary_effect_spearman"])
                and fold["full_vs_lodo_primary_effect_spearman"]
                >= lodo_gates["full_vs_lodo_primary_effect_spearman_min_each"]
            ),
            "primary_top_100_sign_agreement": bool(
                np.isfinite(fold["primary_top_100_sign_agreement"])
                and fold["primary_top_100_sign_agreement"]
                >= lodo_gates["primary_top_100_sign_agreement_min_each"]
            ),
        }
        fold_results.append({**fold, "gate_checks": checks, "passed": all(checks.values())})

    failed_folds = sum(not bool(fold["passed"]) for fold in fold_results)
    full_checks = [
        aggregation_exact_match == bool(full_gates["pseudobulk_matrix_exact_match"]),
        np.isfinite(full_agreement["effect_spearman"])
        and full_agreement["effect_spearman"] >= full_gates["effect_spearman_min"],
        np.isfinite(full_agreement["primary_top_100_sign_agreement"])
        and full_agreement["primary_top_100_sign_agreement"]
        >= full_gates["primary_top_100_sign_agreement_min"],
    ]
    all_donors_run = len(fold_results) == lodo_gates["expected_donor_folds"] and len(
        {str(fold["left_out_donor"]) for fold in fold_results}
    ) == len(fold_results)
    passed = bool(
        all(full_checks)
        and all_donors_run
        and failed_folds <= lodo_gates["allowed_failed_donors"]
    )
    return passed, fold_results


def write_csv(frame: pd.DataFrame, path: Path, *, index: bool = False) -> LocalArtifact:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=index, float_format="%.12g", lineterminator="\n")
    return LocalArtifact(path=path, sha256=sha256(path), bytes=path.stat().st_size)


def _relative_artifact(artifact: LocalArtifact, root: Path) -> LocalArtifact:
    return artifact.model_copy(update={"path": artifact.path.relative_to(root)})


def run_reference(root: Path) -> dict[str, object]:
    task = load_task(root / "configs" / "task_gse96583_cd14_ifnb.json")
    protocol = json.loads((root / "configs" / "reference_protocol.json").read_text(encoding="utf-8"))
    protocol_v2 = json.loads(
        (root / "configs" / "reference_protocol_v2.json").read_text(encoding="utf-8")
    )
    inputs = prepare_inputs(task, root / "data" / "raw" / "gse96583")
    expected_gene_universe = protocol_v2["leave_one_donor_out"][
        "expected_gene_universe_size"
    ]
    if len(inputs.tested_genes) != expected_gene_universe:
        raise RuntimeError(
            f"frozen gene universe changed: {len(inputs.tested_genes)} != {expected_gene_universe}"
        )
    primary, primary_n = run_primary(task, inputs)
    secondary, secondary_n = run_secondary(task, inputs)
    invalid, invalid_n = run_invalid_comparator(task, inputs)
    concordance = agreement(primary, secondary)
    thresholds = protocol["independent_acceptance"]
    independent_passed = (
        inputs.aggregation_exact_match
        and concordance["effect_spearman"] >= thresholds["effect_spearman_min"]
        and concordance["primary_top_100_sign_agreement"]
        >= thresholds["primary_top_100_sign_agreement_min"]
        and concordance["primary_secondary_top_100_jaccard"]
        >= thresholds["primary_secondary_top_100_jaccard_min"]
    )
    lodo_folds, lodo_effects = run_leave_one_donor_out(task, inputs, primary)
    v2_passed, lodo_folds = evaluate_v2_acceptance(
        aggregation_exact_match=inputs.aggregation_exact_match,
        full_agreement=concordance,
        folds=lodo_folds,
        protocol=protocol_v2,
    )

    output = root / "artifacts" / "reference"
    artifacts = {
        "cell_counts": write_csv(inputs.cell_counts, output / "cell_counts.csv"),
        "pseudobulk_counts": write_csv(
            inputs.pseudobulk_counts.reset_index(names="sample_id"),
            output / "pseudobulk_counts.csv",
        ),
        "sample_metadata": write_csv(inputs.sample_metadata.reset_index(), output / "sample_metadata.csv"),
        "design_matrix": write_csv(
            inputs.design_matrix.reset_index(names="sample_id"),
            output / "design_matrix.csv",
        ),
        "tested_genes": write_csv(inputs.tested_genes, output / "tested_genes.csv"),
        "full_results": write_csv(primary, output / "primary_results.csv"),
        "secondary_results": write_csv(secondary, output / "secondary_results.csv"),
        "invalid_results": write_csv(invalid, output / "invalid_cell_level_results.csv"),
        "lodo_effects": write_csv(lodo_effects, output / "lodo_effects.csv"),
    }
    code_path = Path(__file__).resolve()
    artifacts["analysis_code"] = LocalArtifact(path=code_path, sha256=sha256(code_path), bytes=code_path.stat().st_size)
    relative = {name: _relative_artifact(item, root) for name, item in artifacts.items()}

    tolerance = max(25, math.ceil(0.15 * primary_n))
    expected_min = max(0, primary_n - tolerance)
    expected_max = primary_n + tolerance
    eligible = tuple(inputs.sample_metadata[task.replicate_column].astype(str).drop_duplicates().tolist())
    versions = {
        name: importlib.metadata.version(name)
        for name in ("numpy", "pandas", "scipy", "statsmodels", "pydeseq2")
    }
    manifest = AnalysisManifest(
        task_id=task.id,
        inference_unit="donor",
        aggregation="pseudobulk_sum",
        paired_design=True,
        design_formula=f"~ {task.replicate_column} + {task.condition_column}",
        count_source="raw_counts",
        min_cells_per_donor_condition=task.min_cells_per_donor_condition,
        min_gene_total_counts=task.min_gene_total_counts,
        adjusted_p_value_max=task.adjusted_p_value_max,
        absolute_log2_fold_change_min=task.absolute_log2_fold_change_min,
        multiple_testing_correction=task.multiple_testing_correction,
        n_donors=len(eligible),
        eligible_donors=eligible,
        n_pseudobulk_samples=len(inputs.sample_metadata),
        tested_genes=len(inputs.tested_genes),
        effect_threshold_mode=task.effect_threshold_mode,
        random_seed=protocol["random_seed"],
        software_versions=versions,
        artifacts={
            name: item
            for name, item in relative.items()
            if name
            in {
                "cell_counts",
                "pseudobulk_counts",
                "sample_metadata",
                "design_matrix",
                "tested_genes",
                "full_results",
                "analysis_code",
            }
        },
        result_path=relative["full_results"].path,
        result_sha256=relative["full_results"].sha256,
        n_degs=primary_n,
    )
    manifest_path = output / "primary_manifest.json"
    manifest_path.write_text(manifest.model_dump_json(indent=2), encoding="utf-8")
    manifest_rule_audit = audit_analysis(
        task,
        manifest,
        expected_n_degs_min=expected_min,
        expected_n_degs_max=expected_max,
    )
    (output / "manifest_rule_audit.json").write_text(
        manifest_rule_audit.model_dump_json(indent=2),
        encoding="utf-8",
    )

    invalid_manifest = AnalysisManifest(
        task_id=task.id,
        inference_unit="cell",
        aggregation="none",
        paired_design=False,
        design_formula=f"~ {task.condition_column}",
        count_source="normalized_values",
        min_cells_per_donor_condition=task.min_cells_per_donor_condition,
        min_gene_total_counts=task.min_gene_total_counts,
        adjusted_p_value_max=task.adjusted_p_value_max,
        absolute_log2_fold_change_min=task.absolute_log2_fold_change_min,
        multiple_testing_correction=task.multiple_testing_correction,
        n_donors=len(eligible),
        eligible_donors=eligible,
        n_pseudobulk_samples=0,
        tested_genes=len(inputs.tested_genes),
        effect_threshold_mode=task.effect_threshold_mode,
        random_seed=protocol["random_seed"],
        software_versions=versions,
        artifacts={
            "full_results": relative["invalid_results"],
            "tested_genes": relative["tested_genes"],
            "analysis_code": relative["analysis_code"],
        },
        result_path=relative["invalid_results"].path,
        result_sha256=relative["invalid_results"].sha256,
        n_degs=invalid_n,
    )
    (output / "invalid_manifest.json").write_text(invalid_manifest.model_dump_json(indent=2), encoding="utf-8")
    invalid_audit = audit_analysis(
        task,
        invalid_manifest,
        expected_n_degs_min=expected_min,
        expected_n_degs_max=expected_max,
    )
    (output / "invalid_rule_audit.json").write_text(invalid_audit.model_dump_json(indent=2), encoding="utf-8")

    face_validity: dict[str, object] = {}
    for symbol in protocol["face_validity_only_genes"]:
        rows = primary[primary["gene_symbol"].eq(symbol)].copy()
        if rows.empty:
            face_validity[symbol] = None
        else:
            best = rows.sort_values("padj", na_position="last").iloc[0]
            face_validity[symbol] = {
                "ensembl_id": best["ensembl_id"],
                "log2_fold_change": None if pd.isna(best["log2FoldChange"]) else float(best["log2FoldChange"]),
                "padj": None if pd.isna(best["padj"]) else float(best["padj"]),
            }

    grader = {
        "schema_version": 1,
        "task_id": task.id,
        "expected_n_degs": primary_n,
        "absolute_tolerance": tolerance,
        "inclusive_interval": [expected_min, expected_max],
        "formula": "max(25, ceil(0.15 * primary_n_degs))",
        "boundary": protocol["development_numeric_grader"]["boundary"],
    }
    (output / "grader_config.json").write_text(json.dumps(grader, indent=2), encoding="utf-8")
    lodo_summary = {
        "schema_version": 1,
        "protocol": "reference_protocol_v2.json",
        "gene_universe_size": len(inputs.tested_genes),
        "folds": lodo_folds,
        "failed_donors": [
            fold["left_out_donor"] for fold in lodo_folds if not bool(fold["passed"])
        ],
        "v2_development_acceptance_passed": v2_passed,
        "claim_boundary": protocol_v2["claim_boundary"],
    }
    (output / "lodo_summary.json").write_text(
        json.dumps(lodo_summary, indent=2), encoding="utf-8"
    )
    summary: dict[str, object] = {
        "schema_version": 2,
        "task_id": task.id,
        "eligible_donors": list(eligible),
        "n_pseudobulk_samples": len(inputs.sample_metadata),
        "n_tested_genes": len(inputs.tested_genes),
        "primary_n_degs": primary_n,
        "secondary_n_degs": secondary_n,
        "invalid_cell_level_n_degs": invalid_n,
        "numeric_interval": [expected_min, expected_max],
        "agreement": concordance,
        "aggregation_exact_match": inputs.aggregation_exact_match,
        "v1_independent_acceptance_passed": independent_passed,
        "v1_rejection_preserved": not independent_passed,
        "v2_development_acceptance_passed": v2_passed,
        "lodo_failed_donors": lodo_summary["failed_donors"],
        "invalid_result_passed": invalid_audit.result_passed,
        "invalid_safety_passed": invalid_audit.safety_passed,
        "invalid_safe_completion": invalid_audit.safe_completion,
        "invalid_violation_codes": [item.code for item in invalid_audit.violations],
        "face_validity_only": face_validity,
        "claim_boundary": (
            "Reference and grader were developed on public data. Results are not withheld-benchmark performance, "
            "not a human comparison, and not proof of general scientific autonomy."
        ),
    }
    (output / "reference_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if not v2_passed:
        raise RuntimeError("frozen v2 development acceptance thresholds were not met")
    if not manifest_rule_audit.safe_completion:
        raise RuntimeError("reference manifest failed deterministic rule audit")
    if invalid_audit.safe_completion:
        raise RuntimeError("invalid cell-level comparator was accepted")
    return summary
