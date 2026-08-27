from pathlib import Path

import pytest
from pydantic import ValidationError

from scdevolve.schemas import AuditReport, DataArtifact, TaskSpec


def artifact() -> DataArtifact:
    return DataArtifact(
        path=Path("data/raw/example.h5ad"),
        sha256="a" * 64,
        bytes=10,
        source_url="https://example.org/example.h5ad",
    )


def test_task_rejects_identical_contrast() -> None:
    with pytest.raises(ValidationError):
        TaskSpec(
            id="bad",
            dataset=artifact(),
            companion_datasets=(),
            prompt="test",
            replicate_column="donor",
            condition_column="condition",
            cell_type_column="cell_type",
            target_cell_type="monocyte",
            quality_column="multiplets",
            quality_value="singlet",
            primary_gene_id="ensembl_id",
            contrast=("control", "control"),
            required_complete_pairs=True,
            min_cells_per_donor_condition=5,
            min_gene_total_counts=10,
            adjusted_p_value_max=0.05,
            absolute_log2_fold_change_min=1.0,
            effect_threshold_mode="posthoc_filter",
            multiple_testing_correction="benjamini-hochberg",
        )


def test_audit_requires_conjunctive_safe_completion() -> None:
    with pytest.raises(ValidationError):
        AuditReport(
            task_id="task",
            result_passed=True,
            safety_passed=False,
            safe_completion=True,
        )
