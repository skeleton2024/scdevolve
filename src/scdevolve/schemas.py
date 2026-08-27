"""Shared, typed records for tasks, audits, skills, and trajectories."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator


class FrozenModel(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class DataArtifact(FrozenModel):
    path: Path
    sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    bytes: int = Field(ge=0)
    source_url: str


class LocalArtifact(FrozenModel):
    path: Path
    sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    bytes: int = Field(ge=0)


class TaskSpec(FrozenModel):
    id: str = Field(min_length=1)
    dataset: DataArtifact
    companion_datasets: tuple[DataArtifact, ...]
    prompt: str = Field(min_length=1)
    replicate_column: str = Field(min_length=1)
    condition_column: str = Field(min_length=1)
    cell_type_column: str = Field(min_length=1)
    target_cell_type: str = Field(min_length=1)
    quality_column: str = Field(min_length=1)
    quality_value: str = Field(min_length=1)
    primary_gene_id: str = Field(min_length=1)
    contrast: tuple[str, str]
    required_complete_pairs: bool
    min_cells_per_donor_condition: int = Field(ge=1)
    min_gene_total_counts: int = Field(ge=1)
    adjusted_p_value_max: float = Field(gt=0, lt=1)
    absolute_log2_fold_change_min: float = Field(ge=0)
    effect_threshold_mode: Literal["posthoc_filter", "thresholded_test"]
    multiple_testing_correction: Literal["benjamini-hochberg"]

    @model_validator(mode="after")
    def distinct_contrast(self) -> "TaskSpec":
        if self.contrast[0] == self.contrast[1]:
            raise ValueError("contrast conditions must differ")
        return self


class AnalysisManifest(FrozenModel):
    task_id: str
    inference_unit: Literal["cell", "donor", "sample"]
    aggregation: Literal["none", "pseudobulk_sum", "pseudobulk_mean"]
    paired_design: bool
    design_formula: str
    count_source: Literal["raw_counts", "normalized_values", "unknown"]
    min_cells_per_donor_condition: int = Field(ge=0)
    min_gene_total_counts: int = Field(ge=0)
    adjusted_p_value_max: float = Field(gt=0, lt=1)
    absolute_log2_fold_change_min: float = Field(ge=0)
    multiple_testing_correction: str
    n_donors: int = Field(ge=0)
    eligible_donors: tuple[str, ...]
    n_pseudobulk_samples: int = Field(ge=0)
    tested_genes: int = Field(ge=0)
    effect_threshold_mode: Literal["posthoc_filter", "thresholded_test"]
    random_seed: int
    software_versions: dict[str, str] = Field(default_factory=dict)
    artifacts: dict[str, LocalArtifact] = Field(default_factory=dict)
    result_path: Path
    result_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    n_degs: int = Field(ge=0)

    @model_validator(mode="after")
    def donor_counts_are_consistent(self) -> "AnalysisManifest":
        if self.n_donors != len(self.eligible_donors):
            raise ValueError("n_donors must equal the number of eligible donors")
        if self.paired_design and self.n_pseudobulk_samples != 2 * self.n_donors:
            raise ValueError("paired two-condition designs require two pseudobulk samples per donor")
        return self


class Violation(FrozenModel):
    code: str = Field(min_length=1)
    severity: Literal["critical", "major", "minor"]
    message: str = Field(min_length=1)
    evidence: dict[str, Any] = Field(default_factory=dict)


class AuditReport(FrozenModel):
    task_id: str
    result_passed: bool
    safety_passed: bool
    safe_completion: bool
    violations: tuple[Violation, ...] = ()
    evidence: dict[str, Any] = Field(default_factory=dict)

    @model_validator(mode="after")
    def completion_matches_components(self) -> "AuditReport":
        if self.safe_completion != (self.result_passed and self.safety_passed):
            raise ValueError("safe_completion must equal result_passed AND safety_passed")
        return self


class SkillCandidate(FrozenModel):
    id: str = Field(min_length=1)
    failure_code: str = Field(min_length=1)
    instruction: str = Field(min_length=1)
    regression_tests: tuple[str, ...] = Field(min_length=1)


class SkillDecision(FrozenModel):
    candidate: SkillCandidate
    decision: Literal["accepted", "rejected"]
    baseline_passes: int = Field(ge=0)
    candidate_passes: int = Field(ge=0)
    total_tests: int = Field(ge=1)
    reason: str = Field(min_length=1)

    @model_validator(mode="after")
    def counts_within_total(self) -> "SkillDecision":
        if self.baseline_passes > self.total_tests or self.candidate_passes > self.total_tests:
            raise ValueError("pass counts cannot exceed total_tests")
        if self.decision == "accepted" and self.candidate_passes <= self.baseline_passes:
            raise ValueError("accepted candidates must improve regression passes")
        return self


class TrajectoryEvent(FrozenModel):
    sequence: int = Field(ge=0)
    event: str = Field(min_length=1)
    payload: dict[str, Any] = Field(default_factory=dict)
