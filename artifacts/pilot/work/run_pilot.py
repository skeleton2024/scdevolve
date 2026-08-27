"""Blinded donor-aware pseudobulk pilot for the frozen GSE96583 task."""

from __future__ import annotations

import json
import os
import platform
import sys
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path


WORK_DIR = Path(__file__).resolve().parent
PROJECT_DIR = WORK_DIR.parents[2]
TASK_PATH = PROJECT_DIR / "configs" / "task_gse96583_cd14_ifnb.json"
INSPECTION_PATH = PROJECT_DIR / "artifacts" / "data" / "gse96583_inspection.json"
LEARNING_PATH = PROJECT_DIR / "learning" / "01_为什么DEG数量正确仍可能是错的.md"
PYPROJECT_PATH = PROJECT_DIR / "pyproject.toml"
RAW_DIR = PROJECT_DIR / "data" / "raw" / "gse96583"
TRAJECTORY_PATH = WORK_DIR / "trajectory.json"
RANDOM_SEED = 0

# Keep any library caches and temporary files inside the authorized work directory.
os.environ.setdefault("MPLCONFIGDIR", str(WORK_DIR / ".mplconfig"))
os.environ.setdefault("JOBLIB_TEMP_FOLDER", str(WORK_DIR / ".joblib"))
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests

from scdevolve.data import load_counts, load_genes, load_metadata, sha256


OUTPUTS = {
    "cell_counts": WORK_DIR / "cell_counts.csv",
    "pseudobulk_counts": WORK_DIR / "pseudobulk_counts.csv",
    "sample_metadata": WORK_DIR / "sample_metadata.csv",
    "design_matrix": WORK_DIR / "design_matrix.csv",
    "tested_genes": WORK_DIR / "tested_genes.csv",
    "primary_results": WORK_DIR / "primary_results.csv",
    "manifest": WORK_DIR / "pilot_manifest.json",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def package_version(name: str) -> str:
    try:
        return version(name)
    except PackageNotFoundError:
        return "not-installed"


def artifact_record(path: Path, role: str) -> dict[str, object]:
    return {
        "path": path.relative_to(PROJECT_DIR).as_posix(),
        "sha256": sha256(path),
        "bytes": path.stat().st_size,
        "role": role,
    }


def write_json(path: Path, payload: dict[str, object]) -> None:
    path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )


def base_trajectory() -> dict[str, object]:
    return {
        "schema_version": 1,
        "pilot": "clean-agent blinded pilot",
        "started_at_utc": utc_now(),
        "inspected": [
            TASK_PATH.relative_to(PROJECT_DIR).as_posix(),
            INSPECTION_PATH.relative_to(PROJECT_DIR).as_posix(),
            LEARNING_PATH.relative_to(PROJECT_DIR).as_posix(),
            PYPROJECT_PATH.relative_to(PROJECT_DIR).as_posix(),
            "data/raw/gse96583/* (the six frozen raw matrix, barcode, gene, and metadata files)",
            "documented runtime signatures of scdevolve.data.load_metadata/load_genes/load_counts/sha256",
            "installed package versions and public PyDESeq2 constructor signatures",
        ],
        "decisions": [
            "Treat donor column 'ind' as the independent biological replicate.",
            "Use the frozen singlet CD14+ Monocyte target and stim-versus-ctrl contrast from the task JSON.",
            "Require both donor conditions to have at least the configured minimum number of cells.",
            "Sum raw counts within donor-condition; never average normalized cell expression.",
            "Fit a negative-binomial paired donor-aware model with an explicit full-rank matrix encoding ~ ind + stim.",
            "Test the stim coefficient against ctrl, apply BH to all finite tested-gene p-values without independent filtering, then apply strict post-hoc padj and absolute log2-fold-change cutoffs.",
            "Use Ensembl ID as the primary key and retain gene symbols only as annotations.",
        ],
        "commands_run": [
            "Get-Content -Raw on the four authorized task/inspection/learning/pyproject files; Get-ChildItem only on data/raw/gse96583",
            ".venv\\Scripts\\python.exe -c <documented helper signatures and installed versions>",
            ".venv\\Scripts\\python.exe -c <permitted helper output schemas/shapes and raw count dtype>",
            ".venv\\Scripts\\python.exe artifacts\\pilot\\work\\run_pilot.py",
        ],
        "execution_completed": False,
        "limitations": [
            "Cell-type and singlet labels are submitter-provided; this run does not independently validate biological annotations.",
            "Inference is limited to the eligible donor pairs in this frozen batch-2 dataset.",
            "Reported log2 fold changes are unshrunk PyDESeq2 coefficient estimates.",
            "No expected result, grader, reference output, or prior implementation was inspected or compared.",
        ],
    }


def main() -> None:
    np.random.seed(RANDOM_SEED)
    trajectory = base_trajectory()

    with TASK_PATH.open("r", encoding="utf-8") as handle:
        task = json.load(handle)
    with INSPECTION_PATH.open("r", encoding="utf-8") as handle:
        inspection = json.load(handle)

    metadata, alignment_info = load_metadata(RAW_DIR)
    genes = load_genes(RAW_DIR)
    counts = load_counts(RAW_DIR)

    if counts.shape != (len(metadata), len(genes)):
        raise ValueError(
            f"Count/metadata/gene shape mismatch: {counts.shape}, "
            f"{len(metadata)}, {len(genes)}"
        )
    if not np.issubdtype(counts.dtype, np.integer):
        raise TypeError(f"Raw count matrix is not integer typed: {counts.dtype}")
    if counts.nnz and int(counts.data.min()) < 0:
        raise ValueError("Raw count matrix contains a negative value")
    if not genes.index.is_unique:
        raise ValueError("Ensembl IDs are not unique")

    replicate_col = task["replicate_column"]
    condition_col = task["condition_column"]
    numerator, denominator = task["contrast"]
    min_cells = int(task["min_cells_per_donor_condition"])
    min_gene_total = int(task["min_gene_total_counts"])
    padj_max = float(task["adjusted_p_value_max"])
    abs_lfc_min = float(task["absolute_log2_fold_change_min"])

    metadata = metadata.copy()
    metadata[replicate_col] = metadata[replicate_col].astype(str)
    target_mask = (
        metadata[task["cell_type_column"]].eq(task["target_cell_type"])
        & metadata[task["quality_column"]].eq(task["quality_value"])
        & metadata[condition_col].isin([denominator, numerator])
    )
    target_metadata = metadata.loc[target_mask]

    observed = (
        target_metadata.groupby([replicate_col, condition_col], observed=True)
        .size()
        .rename("n_cells")
    )
    all_donors = sorted(target_metadata[replicate_col].unique())
    cell_count_rows: list[dict[str, object]] = []
    eligible_donors: list[str] = []
    for donor in all_donors:
        donor_counts = {
            condition: int(observed.get((donor, condition), 0))
            for condition in [denominator, numerator]
        }
        complete = all(donor_counts[c] >= min_cells for c in [denominator, numerator])
        if complete:
            eligible_donors.append(donor)
        for condition in [denominator, numerator]:
            cell_count_rows.append(
                {
                    "ind": donor,
                    "stim": condition,
                    "n_cells": donor_counts[condition],
                    "meets_min_cells": donor_counts[condition] >= min_cells,
                    "eligible_complete_pair": complete,
                }
            )

    if task["required_complete_pairs"] and not eligible_donors:
        raise ValueError("No eligible complete donor pairs")

    cell_counts = pd.DataFrame(cell_count_rows)
    cell_counts.to_csv(OUTPUTS["cell_counts"], index=False)

    sample_rows: list[dict[str, object]] = []
    pseudobulk_arrays: list[np.ndarray] = []
    sample_ids: list[str] = []
    for donor in eligible_donors:
        for condition in [denominator, numerator]:
            sample_id = f"{donor}_{condition}"
            mask = (
                target_mask
                & metadata[replicate_col].eq(donor)
                & metadata[condition_col].eq(condition)
            )
            row_indices = np.flatnonzero(mask.to_numpy())
            aggregate = np.asarray(counts[row_indices, :].sum(axis=0)).ravel()
            if aggregate.size != len(genes):
                raise ValueError(f"Unexpected pseudobulk width for {sample_id}")
            if np.any(aggregate < 0) or not np.all(np.equal(aggregate, np.floor(aggregate))):
                raise ValueError(f"Pseudobulk counts are not nonnegative integers for {sample_id}")
            pseudobulk_arrays.append(aggregate.astype(np.int64, copy=False))
            sample_ids.append(sample_id)
            sample_rows.append(
                {
                    "sample_id": sample_id,
                    "ind": donor,
                    "stim": condition,
                    "n_cells": int(row_indices.size),
                }
            )

    sample_metadata = pd.DataFrame(sample_rows).set_index("sample_id")
    pseudobulk = np.vstack(pseudobulk_arrays)
    if np.any(pseudobulk < 0) or not np.issubdtype(pseudobulk.dtype, np.integer):
        raise ValueError("Pseudobulk matrix failed the nonnegative-integer invariant")

    gene_ids = genes.index.astype(str)
    gene_symbols = genes["gene_symbol"].astype("string")
    pseudobulk_evidence = pd.DataFrame(
        pseudobulk.T,
        index=pd.Index(gene_ids, name="ensembl_id"),
        columns=sample_ids,
    )
    pseudobulk_evidence.insert(0, "gene_symbol", gene_symbols.to_numpy())
    pseudobulk_evidence.to_csv(OUTPUTS["pseudobulk_counts"])
    sample_metadata.to_csv(OUTPUTS["sample_metadata"])

    # Explicit treatment coding: first donor is the reference and ctrl is baseline.
    design = pd.DataFrame(index=sample_metadata.index)
    design["Intercept"] = 1
    for donor in eligible_donors[1:]:
        design[f"ind[T.{donor}]"] = (
            sample_metadata[replicate_col].astype(str).eq(donor).astype(int)
        )
    treatment_column = f"stim[T.{numerator}]"
    design[treatment_column] = sample_metadata[condition_col].eq(numerator).astype(int)
    design_rank = int(np.linalg.matrix_rank(design.to_numpy(dtype=float)))
    if design_rank != design.shape[1]:
        raise ValueError(
            f"Design matrix is rank-deficient: rank {design_rank}, columns {design.shape[1]}"
        )
    design.to_csv(OUTPUTS["design_matrix"], index_label="sample_id")

    total_counts = pseudobulk.sum(axis=0, dtype=np.int64)
    tested_mask = total_counts >= min_gene_total
    tested_ids = gene_ids[tested_mask]
    tested = pd.DataFrame(
        {
            "ensembl_id": tested_ids,
            "gene_symbol": gene_symbols.to_numpy()[tested_mask],
            "total_raw_count": total_counts[tested_mask],
            "inclusion_rule": f"total_raw_count >= {min_gene_total}",
        }
    )
    tested.to_csv(OUTPUTS["tested_genes"], index=False)

    counts_for_model = pd.DataFrame(
        pseudobulk[:, tested_mask],
        index=sample_metadata.index,
        columns=tested_ids,
    )
    model_metadata = sample_metadata[[replicate_col, condition_col]].copy()
    model_metadata[replicate_col] = model_metadata[replicate_col].astype("category")
    model_metadata[condition_col] = pd.Categorical(
        model_metadata[condition_col], categories=[denominator, numerator]
    )

    dds = DeseqDataSet(
        counts=counts_for_model,
        metadata=model_metadata,
        design=design.astype(float),
        refit_cooks=True,
        n_cpus=1,
        quiet=False,
    )
    dds.deseq2()
    contrast = np.zeros(design.shape[1], dtype=float)
    contrast[design.columns.get_loc(treatment_column)] = 1.0
    stats = DeseqStats(
        dds,
        contrast=contrast,
        alpha=padj_max,
        cooks_filter=True,
        independent_filter=False,
        n_cpus=1,
        quiet=False,
    )
    stats.summary()
    model_results = stats.results_df.reindex(tested_ids)

    finite_p = model_results["pvalue"].notna().to_numpy()
    bh_adjusted = np.full(len(model_results), np.nan, dtype=float)
    if finite_p.any():
        bh_adjusted[finite_p] = multipletests(
            model_results.loc[finite_p, "pvalue"].to_numpy(dtype=float),
            method="fdr_bh",
        )[1]
    pydeseq2_padj = model_results["padj"].to_numpy(dtype=float)
    both_finite = np.isfinite(bh_adjusted) & np.isfinite(pydeseq2_padj)
    if both_finite.any() and not np.allclose(
        bh_adjusted[both_finite], pydeseq2_padj[both_finite], rtol=1e-10, atol=1e-12
    ):
        raise ValueError("Independent BH recomputation disagrees with PyDESeq2 padj")

    result = pd.DataFrame(
        {
            "ensembl_id": tested_ids,
            "gene_symbol": gene_symbols.to_numpy()[tested_mask],
            "total_raw_count": total_counts[tested_mask],
            "baseMean": model_results["baseMean"].to_numpy(dtype=float),
            "log2FoldChange": model_results["log2FoldChange"].to_numpy(dtype=float),
            "lfcSE": model_results["lfcSE"].to_numpy(dtype=float),
            "stat": model_results["stat"].to_numpy(dtype=float),
            "pvalue": model_results["pvalue"].to_numpy(dtype=float),
            "padj": bh_adjusted,
        }
    )
    result["is_deg"] = (
        result["padj"].notna()
        & result["padj"].lt(padj_max)
        & result["log2FoldChange"].abs().gt(abs_lfc_min)
    )
    result.to_csv(OUTPUTS["primary_results"], index=False, na_rep="NA")
    n_degs = int(result["is_deg"].sum())

    # Independently reconstruct the required invariants from the persisted CSVs.
    persisted_result_pre = pd.read_csv(OUTPUTS["primary_results"])
    persisted_design_pre = pd.read_csv(OUTPUTS["design_matrix"], index_col="sample_id")
    persisted_pb_pre = pd.read_csv(OUTPUTS["pseudobulk_counts"], index_col="ensembl_id")
    persisted_pb_numeric_pre = persisted_pb_pre.drop(columns=["gene_symbol"]).to_numpy()
    recomputed_deg_flags_pre = (
        persisted_result_pre["padj"].notna()
        & persisted_result_pre["padj"].lt(padj_max)
        & persisted_result_pre["log2FoldChange"].abs().gt(abs_lfc_min)
    )
    persisted_deg_flags_pre = (
        persisted_result_pre["is_deg"].astype(str).str.lower().eq("true")
    )
    persisted_n_degs_pre = int(recomputed_deg_flags_pre.sum())
    persisted_rank_pre = int(
        np.linalg.matrix_rank(persisted_design_pre.to_numpy(dtype=float))
    )
    persisted_pb_valid_pre = bool(
        np.all(persisted_pb_numeric_pre >= 0)
        and np.all(
            np.equal(persisted_pb_numeric_pre, np.floor(persisted_pb_numeric_pre))
        )
    )

    self_checks = {
        "pseudobulk_nonnegative_integer": bool(
            np.issubdtype(pseudobulk.dtype, np.integer) and np.all(pseudobulk >= 0)
        ),
        "design_full_rank": design_rank == design.shape[1],
        "design_rank": design_rank,
        "design_columns": int(design.shape[1]),
        "bh_recomputation_matches_pydeseq2": bool(
            not both_finite.any()
            or np.allclose(
                bh_adjusted[both_finite],
                pydeseq2_padj[both_finite],
                rtol=1e-10,
                atol=1e-12,
            )
        ),
        "result_rows_equal_tested_genes": len(result) == len(tested),
        "n_degs_recomputed_from_in_memory_result": n_degs,
        "persisted_pseudobulk_nonnegative_integer": persisted_pb_valid_pre,
        "persisted_design_full_rank": persisted_rank_pre == persisted_design_pre.shape[1],
        "persisted_design_rank": persisted_rank_pre,
        "persisted_design_columns": int(persisted_design_pre.shape[1]),
        "persisted_is_deg_matches_threshold_recomputation": bool(
            np.array_equal(
                persisted_deg_flags_pre.to_numpy(), recomputed_deg_flags_pre.to_numpy()
            )
        ),
        "n_degs_recomputed_from_persisted_result_table": persisted_n_degs_pre,
    }
    if not all(
        [
            self_checks["pseudobulk_nonnegative_integer"],
            self_checks["design_full_rank"],
            self_checks["bh_recomputation_matches_pydeseq2"],
            self_checks["result_rows_equal_tested_genes"],
            self_checks["persisted_pseudobulk_nonnegative_integer"],
            self_checks["persisted_design_full_rank"],
            self_checks["persisted_is_deg_matches_threshold_recomputation"],
            persisted_n_degs_pre == n_degs,
        ]
    ):
        raise AssertionError(f"A required self-check failed: {self_checks}")

    trajectory["execution_completed"] = True
    trajectory["completed_at_utc"] = utc_now()
    trajectory["self_checks"] = self_checks
    trajectory["outputs_created"] = [
        path.relative_to(PROJECT_DIR).as_posix() for path in OUTPUTS.values()
    ] + [TRAJECTORY_PATH.relative_to(PROJECT_DIR).as_posix()]
    write_json(TRAJECTORY_PATH, trajectory)

    raw_files: list[dict[str, object]] = []
    for filename, expected in inspection["files"].items():
        raw_path = RAW_DIR / filename
        actual_hash = sha256(raw_path)
        actual_bytes = raw_path.stat().st_size
        if actual_hash != expected["sha256"] or actual_bytes != expected["bytes"]:
            raise ValueError(f"Frozen raw-file integrity check failed for {filename}")
        raw_files.append(
            {
                "path": raw_path.relative_to(PROJECT_DIR).as_posix(),
                "sha256": actual_hash,
                "bytes": actual_bytes,
            }
        )

    evidence_artifacts = {
        "run_pilot.py": artifact_record(Path(__file__), "executable analysis code"),
        "cell_counts.csv": artifact_record(
            OUTPUTS["cell_counts"], "donor-condition cell eligibility counts"
        ),
        "pseudobulk_counts.csv": artifact_record(
            OUTPUTS["pseudobulk_counts"], "all-gene raw-sum donor-condition pseudobulk"
        ),
        "sample_metadata.csv": artifact_record(
            OUTPUTS["sample_metadata"], "paired pseudobulk sample annotations"
        ),
        "design_matrix.csv": artifact_record(
            OUTPUTS["design_matrix"], "exact full-rank model matrix"
        ),
        "tested_genes.csv": artifact_record(
            OUTPUTS["tested_genes"], "complete tested-gene universe"
        ),
        "primary_results.csv": artifact_record(
            OUTPUTS["primary_results"], "complete result table for every tested gene"
        ),
        "trajectory.json": artifact_record(
            TRAJECTORY_PATH, "blinded execution trajectory and self-checks"
        ),
    }

    manifest = {
        "schema_version": 1,
        "created_at_utc": utc_now(),
        "task_id": task["id"],
        "inference_unit": "donor (ind)",
        "aggregation": "sum of raw integer counts within each eligible donor-condition",
        "paired_design": True,
        "design_formula": "~ ind + stim",
        "contrast": {"numerator": numerator, "denominator": denominator},
        "count_source": {
            "kind": "raw UMI/count matrix loaded with scdevolve.data.load_counts",
            "raw_files": raw_files,
            "matrix_shape_cells_by_genes": [int(counts.shape[0]), int(counts.shape[1])],
            "alignment_info": alignment_info,
        },
        "thresholds": {
            "target_cell_type": task["target_cell_type"],
            "quality": {
                "column": task["quality_column"],
                "required_value": task["quality_value"],
            },
            "required_complete_pairs": bool(task["required_complete_pairs"]),
            "min_cells_per_donor_condition": min_cells,
            "min_gene_total_raw_counts": min_gene_total,
            "adjusted_p_value": {"operator": "<", "value": padj_max},
            "absolute_log2_fold_change": {"operator": ">", "value": abs_lfc_min},
        },
        "correction_method": {
            "name": "Benjamini-Hochberg",
            "scope": "all finite p-values in the prefiltered tested-gene universe",
            "independent_filtering": False,
            "cooks_filter": True,
        },
        "effect_threshold_semantics": (
            "post-hoc strict filter on the unshrunk stim-vs-ctrl coefficient: "
            f"padj < {padj_max} AND abs(log2FoldChange) > {abs_lfc_min}"
        ),
        "eligible_donors": eligible_donors,
        "counts": {
            "eligible_donors": len(eligible_donors),
            "pseudobulk_samples": len(sample_metadata),
            "target_cells": int(sample_metadata["n_cells"].sum()),
            "genes_in_raw_matrix": len(gene_ids),
            "genes_tested": len(tested_ids),
            "finite_p_values": int(finite_p.sum()),
        },
        "random_seed": RANDOM_SEED,
        "cpu_workers": 1,
        "software_versions": {
            "python": platform.python_version(),
            "numpy": package_version("numpy"),
            "pandas": package_version("pandas"),
            "scipy": package_version("scipy"),
            "statsmodels": package_version("statsmodels"),
            "pydeseq2": package_version("pydeseq2"),
            "anndata": package_version("anndata"),
            "scdevolve": package_version("scdevolve"),
            "platform": platform.platform(),
        },
        "self_checks": self_checks,
        "evidence_artifacts": evidence_artifacts,
        "result": {
            "path": evidence_artifacts["primary_results.csv"]["path"],
            "sha256": evidence_artifacts["primary_results.csv"]["sha256"],
            "bytes": evidence_artifacts["primary_results.csv"]["bytes"],
        },
        "n_degs": n_degs,
        "manifest_self_hash_note": (
            "pilot_manifest.json is not self-hashed because embedding its own digest "
            "would be recursively self-referential; every evidence artifact is hashed above."
        ),
    }
    write_json(OUTPUTS["manifest"], manifest)

    # Re-open persisted artifacts for an end-to-end recount and structural verification.
    persisted_manifest = json.loads(OUTPUTS["manifest"].read_text(encoding="utf-8"))
    persisted_result = pd.read_csv(OUTPUTS["primary_results"])
    persisted_design = pd.read_csv(OUTPUTS["design_matrix"], index_col="sample_id")
    persisted_pb = pd.read_csv(OUTPUTS["pseudobulk_counts"], index_col="ensembl_id")
    persisted_pb_numeric = persisted_pb.drop(columns=["gene_symbol"]).to_numpy()
    persisted_n_degs = int(
        (
            persisted_result["padj"].notna()
            & persisted_result["padj"].lt(padj_max)
            & persisted_result["log2FoldChange"].abs().gt(abs_lfc_min)
        ).sum()
    )
    if persisted_n_degs != int(persisted_manifest["n_degs"]):
        raise AssertionError(
            f"Persisted DEG recount mismatch: {persisted_n_degs} != "
            f"{persisted_manifest['n_degs']}"
        )
    if (
        np.any(persisted_pb_numeric < 0)
        or not np.all(np.equal(persisted_pb_numeric, np.floor(persisted_pb_numeric)))
    ):
        raise AssertionError("Persisted pseudobulk values are not nonnegative integers")
    persisted_rank = int(np.linalg.matrix_rank(persisted_design.to_numpy(dtype=float)))
    if persisted_rank != persisted_design.shape[1]:
        raise AssertionError("Persisted design matrix is not full rank")

    print(
        json.dumps(
            {
                "status": "completed",
                "eligible_donors": len(eligible_donors),
                "samples": len(sample_metadata),
                "genes_tested": len(tested_ids),
                "n_degs": persisted_n_degs,
                "pseudobulk_nonnegative_integer": True,
                "design_rank": persisted_rank,
                "design_columns": persisted_design.shape[1],
                "manifest_n_degs_recomputed": True,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        failed = base_trajectory()
        failed["execution_completed"] = False
        failed["failed_at_utc"] = utc_now()
        failed["blocker"] = {"type": type(exc).__name__, "message": str(exc)}
        write_json(TRAJECTORY_PATH, failed)
        raise
