# scDEvolve

scDEvolve is an audited MVP for failure-driven iteration on donor-aware single-cell differential-expression tasks. It asks a narrow AI4Science question: can a research agent turn a statistical failure into a reusable skill, pass a no-regression gate, and then complete a real task with evidence that can be reconstructed from raw data?

Phase 1 is complete locally. It supports one successful skill-informed clean-agent development run. It does **not** support a success-rate estimate, improvement over an unskilled agent, generalization, human parity, or performance on a withheld scBench benchmark.

## Why this exists

The public scBench DE example grades only a reported DEG count. An audit of its public trajectories found a cell-level pseudoreplicated analysis that still passed that numeric check. scDEvolve therefore uses a conjunctive endpoint:

`safe_completion = result_passed AND statistical_safety_passed`

For this paired task, safety requires donor-level inference, raw-count pseudobulk sums, complete donor pairs, a donor-aware design, BH correction, frozen threshold semantics, artifact hashes, and independently reconstructable evidence.

## Phase 1 task and result

The frozen task uses public [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) batch-2 PBMC data: singlet CD14+ Monocytes from eight donors, comparing six-hour IFN-β stimulation with control.

| Check | Outcome |
|---|---:|
| Raw data | 29,065 cells × 35,635 genes |
| Reference pseudobulk | 8 donors × 2 conditions, 10,030 tested genes |
| Donor-aware reference | 2,113 DEGs |
| Reference v1 | Failed and preserved: top-100 Jaccard 0.1976 < frozen 0.30 |
| Development protocol v2 | Passed all 8 leave-one-donor-out folds |
| Invalid cell-level comparator | Rejected with six critical safety violations |
| Failure-memory regression fixture | 1/2 → 2/2 classifications, no regression |
| Blinded skill-informed pilot | 2,084 DEGs; result and safety audit both passed |

The reference and pilot were built on the same public development dataset. Post-unblinding agreement is diagnostic only: effect Spearman 0.99999998 and DEG Jaccard 0.98534.

## Reproduce locally

Python 3.12 is currently used. From this directory:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e ".[dev,de]"
.\.venv\Scripts\python.exe tools\download_gse96583.py
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m scdevolve.run_reference
.\.venv\Scripts\python.exe -m scdevolve.verify_reference
.\.venv\Scripts\python.exe -m scdevolve.grade_pilot
.\.venv\Scripts\python.exe -m scdevolve.verify
```

The frozen data script downloads from official NCBI URLs, safely extracts four archive members, and checks byte sizes and SHA-256 values before use. Raw files, the virtual environment, and the vendored scBench inspection clone are intentionally excluded from Git.

`run_reference` performs eight full leave-one-donor-out refits and can take several minutes on CPU.

## Repository map

- `configs/`: frozen task, research contract, and v1/v2 reference protocols.
- `src/scdevolve/`: data loading, reference analysis, safety/evidence graders, and skill loop.
- `artifacts/reference/`: full results, evidence, invalid comparator, v1 failure and v2 stability outputs.
- `artifacts/pilot/`: blinded prompt, isolated agent trajectory, manifest, grader decision, and summary.
- `learning/`: Chinese learning cards that explain each material result.
- `report/`: Phase 1 report and honest interview/contribution guidance.
- `vendor/scbench/`: local inspection clone, excluded from Git; exact upstream commit is frozen in `upstream/scbench.json`.

## AI contribution disclosure

Most implementation and documentation were produced through Codex-assisted development. The project owner set the research direction and authorization boundary and is expected to rerun, study, critique, and modify the project before presenting it as personal work. See `report/面试讲法与个人贡献边界.md`.

## Upstream and license

The task style is inspired by [latchbio/scbench](https://github.com/latchbio/scbench), inspected at the commit recorded in `upstream/scbench.json` and licensed upstream under Apache-2.0. scDEvolve's original code is released under the MIT License; no vendored scBench source is included in the project commit.
