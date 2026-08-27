"""Validated loading and inspection for the frozen GSE96583 batch-2 files."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread


CONTROL_MATRIX = "GSM2560248_2.1.mtx.gz"
CONTROL_BARCODES = "GSM2560248_barcodes.tsv.gz"
STIM_MATRIX = "GSM2560249_2.2.mtx.gz"
STIM_BARCODES = "GSM2560249_barcodes.tsv.gz"
GENES = "GSE96583_batch2.genes.tsv.gz"
METADATA = "GSE96583_batch2.total.tsne.df.tsv.gz"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_barcodes(path: Path) -> list[str]:
    with gzip.open(path, "rt") as handle:
        return [line.rstrip("\n") for line in handle]


def load_metadata(data_dir: Path) -> tuple[pd.DataFrame, dict[str, object]]:
    metadata = pd.read_csv(data_dir / METADATA, sep="\t", index_col=0)
    control_barcodes = read_barcodes(data_dir / CONTROL_BARCODES)
    stim_barcodes = read_barcodes(data_dir / STIM_BARCODES)
    n_control = len(control_barcodes)
    n_stim = len(stim_barcodes)
    if len(metadata) != n_control + n_stim:
        raise ValueError("metadata rows do not equal the two barcode-file lengths")

    control_rows = metadata.iloc[:n_control]
    stim_rows = metadata.iloc[n_control:]
    if control_rows.index.tolist() != control_barcodes:
        raise ValueError("control barcode order does not match metadata")
    if set(control_rows["stim"].astype(str)) != {"ctrl"}:
        raise ValueError("control matrix block is not entirely labelled ctrl")
    if set(stim_rows["stim"].astype(str)) != {"stim"}:
        raise ValueError("stim matrix block is not entirely labelled stim")

    stim_geo_names = stim_rows.index.to_numpy(dtype=str)
    stim_raw_names = np.asarray(stim_barcodes, dtype=str)
    mismatched = np.flatnonzero(stim_geo_names != stim_raw_names)
    shared = set(control_barcodes) & set(stim_barcodes)
    if not np.all(stim_geo_names[mismatched] == np.char.add(stim_raw_names[mismatched], "1")):
        raise ValueError("unexpected stim barcode renaming rule")
    if set(stim_raw_names[mismatched]) != shared:
        raise ValueError("renamed stim barcodes do not equal the cross-condition duplicates")

    metadata = metadata.copy()
    metadata["geo_row_name"] = metadata.index.astype(str)
    metadata["source_barcode"] = [*control_barcodes, *stim_barcodes]
    metadata.index = [
        *[f"ctrl:{barcode}" for barcode in control_barcodes],
        *[f"stim:{barcode}" for barcode in stim_barcodes],
    ]
    metadata.index.name = "cell_id"
    evidence: dict[str, object] = {
        "metadata_rows": len(metadata),
        "control_cells": n_control,
        "stim_cells": n_stim,
        "shared_raw_barcodes": len(shared),
        "stim_geo_renamed_barcodes": len(mismatched),
        "barcode_order_validated": True,
        "condition_blocks_validated": True,
    }
    return metadata, evidence


def load_genes(data_dir: Path) -> pd.DataFrame:
    genes = pd.read_csv(
        data_dir / GENES,
        sep="\t",
        header=None,
        names=["ensembl_id", "gene_symbol"],
    )
    if genes["ensembl_id"].duplicated().any():
        raise ValueError("Ensembl IDs are not unique")
    genes = genes.set_index("ensembl_id", drop=True)
    return genes


def load_counts(data_dir: Path) -> sparse.csr_matrix:
    control = mmread(data_dir / CONTROL_MATRIX, spmatrix=True).tocsr()
    stim = mmread(data_dir / STIM_MATRIX, spmatrix=True).tocsr()
    if control.shape[0] != stim.shape[0]:
        raise ValueError("control and stim gene dimensions differ")
    for label, matrix in (("control", control), ("stim", stim)):
        if matrix.nnz and (matrix.data.min() < 0 or not np.all(matrix.data == np.floor(matrix.data))):
            raise ValueError(f"{label} matrix is not non-negative integer count data")
    return sparse.hstack((control, stim), format="csr").T.astype(np.int64)


def inspect_dataset(data_dir: Path) -> dict[str, object]:
    metadata, barcode_evidence = load_metadata(data_dir)
    genes = load_genes(data_dir)
    counts = load_counts(data_dir)
    if counts.shape != (len(metadata), len(genes)):
        raise ValueError("count matrix, metadata, and gene table dimensions do not align")

    singlets = metadata[metadata["multiplets"].astype(str) == "singlet"]
    target = singlets[singlets["cell"].astype(str) == "CD14+ Monocytes"]
    donor_condition = pd.crosstab(target["ind"].astype(str), target["stim"].astype(str))
    files: dict[str, object] = {}
    for name in (CONTROL_MATRIX, CONTROL_BARCODES, STIM_MATRIX, STIM_BARCODES, GENES, METADATA):
        path = data_dir / name
        files[name] = {"bytes": path.stat().st_size, "sha256": sha256(path)}

    return {
        "schema_version": 1,
        "dataset": "GSE96583 batch 2",
        "matrix_shape_cells_by_genes": list(counts.shape),
        "matrix_nnz": int(counts.nnz),
        "raw_nonnegative_integer_counts": True,
        "gene_identifier": "Ensembl ID",
        "unique_ensembl_ids": int(genes.index.nunique()),
        "duplicated_gene_symbols": int(genes["gene_symbol"].duplicated().sum()),
        "metadata_columns": metadata.columns.tolist(),
        "donors": sorted(metadata["ind"].astype(str).unique().tolist()),
        "conditions": sorted(metadata["stim"].astype(str).unique().tolist()),
        "cell_types": metadata["cell"].astype(str).value_counts().sort_index().to_dict(),
        "multiplets": metadata["multiplets"].astype(str).value_counts().sort_index().to_dict(),
        "target_filter": {"cell": "CD14+ Monocytes", "multiplets": "singlet"},
        "target_singlet_donor_condition_counts": {
            str(donor): {str(condition): int(value) for condition, value in row.items()}
            for donor, row in donor_condition.iterrows()
        },
        "eligible_donors_at_min_5_cells_per_condition": sorted(
            donor_condition.index[(donor_condition >= 5).all(axis=1)].astype(str).tolist()
        ),
        "barcode_alignment": barcode_evidence,
        "files": files,
        "claim_boundary": (
            "Cell-type and singlet labels are submitter-provided processed metadata; "
            "this inspection validates alignment and structure, not annotation accuracy."
        ),
    }


def write_inspection(data_dir: Path, output: Path) -> dict[str, object]:
    report = inspect_dataset(data_dir)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report
