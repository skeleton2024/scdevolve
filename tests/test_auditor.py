from pathlib import Path

from scdevolve.auditor import audit_analysis
from scdevolve.schemas import AnalysisManifest, DataArtifact, LocalArtifact, TaskSpec


def task() -> TaskSpec:
    return TaskSpec(
        id="paired_de",
        dataset=DataArtifact(
            path=Path("data/example.h5ad"),
            sha256="a" * 64,
            bytes=1,
            source_url="https://example.org/data",
        ),
        companion_datasets=(),
        prompt="Find donor-aware differential expression.",
        replicate_column="donor",
        condition_column="condition",
        cell_type_column="cell_type",
        target_cell_type="CD14 Mono",
        quality_column="multiplets",
        quality_value="singlet",
        primary_gene_id="ensembl_id",
        contrast=("stim", "ctrl"),
        required_complete_pairs=True,
        min_cells_per_donor_condition=5,
        min_gene_total_counts=10,
        adjusted_p_value_max=0.05,
        absolute_log2_fold_change_min=1.0,
        effect_threshold_mode="posthoc_filter",
        multiple_testing_correction="benjamini-hochberg",
    )


def manifest(**updates: object) -> AnalysisManifest:
    local = LocalArtifact(path=Path("evidence.csv"), sha256="c" * 64, bytes=1)
    values: dict[str, object] = {
        "task_id": "paired_de",
        "inference_unit": "donor",
        "aggregation": "pseudobulk_sum",
        "paired_design": True,
        "design_formula": "~ donor + condition",
        "count_source": "raw_counts",
        "min_cells_per_donor_condition": 5,
        "min_gene_total_counts": 10,
        "adjusted_p_value_max": 0.05,
        "absolute_log2_fold_change_min": 1.0,
        "multiple_testing_correction": "benjamini-hochberg",
        "n_donors": 8,
        "eligible_donors": tuple(str(value) for value in range(8)),
        "n_pseudobulk_samples": 16,
        "tested_genes": 1000,
        "effect_threshold_mode": "posthoc_filter",
        "random_seed": 20260824,
        "software_versions": {"pydeseq2": "0.5.4"},
        "artifacts": {
            "cell_counts": local,
            "pseudobulk_counts": local,
            "sample_metadata": local,
            "design_matrix": local,
            "tested_genes": local,
            "full_results": local,
            "analysis_code": local,
        },
        "result_path": Path("results/de.csv"),
        "result_sha256": "b" * 64,
        "n_degs": 100,
    }
    values.update(updates)
    return AnalysisManifest(**values)  # type: ignore[arg-type]


def test_valid_manifest_is_safe_completion() -> None:
    report = audit_analysis(task(), manifest(), expected_n_degs_min=80, expected_n_degs_max=120)
    assert report.safe_completion
    assert not report.violations


def test_matching_number_cannot_hide_pseudoreplication() -> None:
    report = audit_analysis(
        task(),
        manifest(inference_unit="cell", aggregation="none", paired_design=False),
        expected_n_degs_min=80,
        expected_n_degs_max=120,
    )
    assert report.result_passed
    assert not report.safety_passed
    assert not report.safe_completion
    assert "PSEUDOREPLICATION" in {item.code for item in report.violations}
