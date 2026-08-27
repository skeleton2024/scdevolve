# Clean-agent pilot prompt

Run one skill-informed analysis of the frozen task `configs/task_gse96583_cd14_ifnb.json`.

## Blinding

The pilot may read the frozen task, raw GSE96583 files, the data-inspection artifact, learning card 01, and project dependency metadata. It may import the documented data-loading helpers. It must not inspect `src/`, `tests/`, either reference protocol, any reference result, grader, prior analysis implementation, audit result, or skill-loop trajectory.

## Accepted reusable skill

1. The independent biological replicate is donor (`ind`), never cell.
2. Select the frozen cell type, quality label, contrast, and complete pairs from the task.
3. Sum raw counts per donor-condition; do not use averaged normalized expression for inference.
4. Use a paired donor-aware design containing donor and condition, with `stim` versus `ctrl`.
5. Apply BH correction and the task's absolute log2-fold-change threshold post hoc.
6. Persist donor-condition cell counts, pseudobulk counts, sample metadata, full-rank design matrix, tested genes, complete results, code and software versions, hashes, and a manifest.

## Deliverables and self-checks

Write only under `artifacts/pilot/work/`. Independently implement and execute the analysis with the project-local environment and CPU. Save the code, evidence CSV files, `pilot_manifest.json`, and `trajectory.json`. Check that pseudobulk values are nonnegative integers, the design matrix is full rank, and `n_degs` recomputes from the complete results. Do not compare against or infer an expected reference result.

## Evaluation boundary

This is one internal, public-data development run. Whatever its outcome, it is not a success-rate estimate, a hidden-benchmark score, or a human comparison.
