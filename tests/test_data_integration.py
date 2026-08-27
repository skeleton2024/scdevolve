from pathlib import Path

import pytest

from scdevolve.data import inspect_dataset


DATA = Path(__file__).resolve().parents[1] / "data" / "raw" / "gse96583"


@pytest.mark.skipif(not (DATA / "GSE96583_batch2.total.tsne.df.tsv.gz").exists(), reason="public data not downloaded")
def test_frozen_gse96583_files_align() -> None:
    report = inspect_dataset(DATA)
    assert report["matrix_shape_cells_by_genes"] == [29065, 35635]
    assert report["barcode_alignment"]["shared_raw_barcodes"] == 313
    assert report["barcode_alignment"]["stim_geo_renamed_barcodes"] == 313
    assert len(report["eligible_donors_at_min_5_cells_per_condition"]) == 8
