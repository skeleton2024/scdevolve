"""Global deterministic Phase 1 verification entry point."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(relative: str) -> dict[str, object]:
    return json.loads((ROOT / relative).read_text(encoding="utf-8"))


def check(name: str, passed: bool, evidence: object) -> dict[str, object]:
    return {"name": name, "pass": bool(passed), "evidence": evidence}


def verify_phase_1() -> list[dict[str, object]]:
    checks: list[dict[str, object]] = []
    contract = read_json("configs/research_contract.json")
    upstream = read_json("upstream/scbench.json")
    task = read_json("configs/task_gse96583_cd14_ifnb.json")
    inspection = read_json("artifacts/data/gse96583_inspection.json")
    skill = read_json("artifacts/agent/skill_iteration_demo.json")
    reference = read_json("artifacts/reference/reference_summary.json")
    lodo = read_json("artifacts/reference/lodo_summary.json")
    evidence = read_json("artifacts/reference/evidence_audit.json")
    invalid = read_json("artifacts/reference/invalid_rule_audit.json")
    pilot = read_json("artifacts/pilot/pilot_audit.json")
    pilot_summary = read_json("artifacts/pilot/pilot_summary.json")

    checks.append(check("contract_schema", contract["schema_version"] == 1, contract["primary_endpoint"]))
    checks.append(
        check(
            "claim_boundary",
            "human parity" in str(contract["evaluation_boundary"])
            and "hidden-benchmark" in str(contract["evaluation_boundary"]),
            contract["evaluation_boundary"],
        )
    )
    checks.append(check("upstream_commit", len(upstream["commit"]) == 40, upstream["commit"]))
    checks.append(check("upstream_license", upstream["license"] == "Apache-2.0", upstream["license"]))

    source_results = []
    for item in [task["dataset"], *task["companion_datasets"]]:
        path = ROOT / item["path"]
        passed = (
            path.is_file()
            and path.stat().st_size == item["bytes"]
            and sha256(path) == item["sha256"]
        )
        source_results.append({"path": item["path"], "pass": passed})
    checks.append(check("frozen_source_hashes", all(item["pass"] for item in source_results), source_results))

    checks.append(
        check(
            "data_inspection",
            inspection["matrix_shape_cells_by_genes"] == [29065, 35635]
            and inspection["raw_nonnegative_integer_counts"] is True
            and len(inspection["eligible_donors_at_min_5_cells_per_condition"]) == 8,
            {
                "shape": inspection["matrix_shape_cells_by_genes"],
                "eligible_donors": inspection[
                    "eligible_donors_at_min_5_cells_per_condition"
                ],
            },
        )
    )

    decision = skill["decision"]
    checks.append(
        check(
            "skill_regression_gate",
            decision["decision"] == "accepted"
            and decision["baseline_passes"] == 1
            and decision["candidate_passes"] == 2
            and decision["total_tests"] == 2,
            decision,
        )
    )

    checks.append(
        check(
            "reference_outcomes",
            reference["primary_n_degs"] == 2113
            and reference["v1_independent_acceptance_passed"] is False
            and reference["v1_rejection_preserved"] is True
            and reference["v2_development_acceptance_passed"] is True,
            {
                "primary_n_degs": reference["primary_n_degs"],
                "v1_pass": reference["v1_independent_acceptance_passed"],
                "v2_pass": reference["v2_development_acceptance_passed"],
            },
        )
    )
    checks.append(
        check(
            "lodo_stability",
            len(lodo["folds"]) == 8
            and all(fold["passed"] for fold in lodo["folds"])
            and lodo["failed_donors"] == [],
            {"folds": len(lodo["folds"]), "failed_donors": lodo["failed_donors"]},
        )
    )
    checks.append(
        check(
            "reference_raw_reconstruction",
            evidence["safe_completion"] is True
            and evidence["evidence"]["pseudobulk_shape"] == [16, 10030]
            and evidence["evidence"]["design_rank"] == 9
            and evidence["evidence"]["recomputed_n_degs"] == 2113,
            evidence["evidence"],
        )
    )
    invalid_codes = {item["code"] for item in invalid["violations"]}
    checks.append(
        check(
            "invalid_comparator_rejected",
            invalid["safe_completion"] is False
            and "PSEUDOREPLICATION" in invalid_codes
            and "REPLICATE_MISSING_FROM_DESIGN" in invalid_codes,
            {"n_violations": len(invalid_codes), "codes": sorted(invalid_codes)},
        )
    )

    pilot_audit = pilot["audit"]
    checks.append(
        check(
            "blinded_pilot_safe_completion",
            pilot_audit["safe_completion"] is True
            and pilot_audit["violations"] == []
            and pilot_audit["evidence"]["recomputed_n_degs"] == 2084
            and pilot["metadata"]["reference_and_grader_blinded_during_execution"] is True,
            {
                "n_degs": pilot_audit["evidence"]["recomputed_n_degs"],
                "blinded": pilot["metadata"]["reference_and_grader_blinded_during_execution"],
            },
        )
    )
    checks.append(
        check(
            "pilot_claim_boundary",
            pilot_summary["pilot_type"] == "single skill-informed clean internal-agent run"
            and "does not estimate a success rate" in pilot_summary["claim_boundary"],
            pilot_summary["claim_boundary"],
        )
    )

    learning_cards = sorted(path.name for path in (ROOT / "learning").glob("*.md"))
    reports = [
        ROOT / "report" / "Phase1_结果报告.md",
        ROOT / "report" / "面试讲法与个人贡献边界.md",
    ]
    checks.append(check("learning_cards", len(learning_cards) >= 4, learning_cards))
    checks.append(check("reports_present", all(path.is_file() for path in reports), [path.name for path in reports]))
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    checks.append(
        check(
            "readme_disclosure",
            "Most implementation and documentation were produced through Codex-assisted development"
            in readme
            and "does **not** support a success-rate estimate" in readme,
            "AI contribution and claim boundaries are explicit",
        )
    )
    ignored = (ROOT / ".gitignore").read_text(encoding="utf-8").splitlines()
    checks.append(
        check(
            "large_local_inputs_ignored",
            all(item in ignored for item in (".venv/", "vendor/scbench/", "data/raw/")),
            ignored,
        )
    )
    return checks


def main() -> None:
    try:
        checks = verify_phase_1()
    except (FileNotFoundError, KeyError, TypeError, json.JSONDecodeError) as error:
        checks = [check("verification_execution", False, repr(error))]
    report = {
        "schema_version": 2,
        "decision": "PASS" if all(item["pass"] for item in checks) else "FAIL",
        "checks": checks,
        "claim_boundary": (
            "Phase 1 verifies one public-data development workflow and one skill-informed pilot only; "
            "it does not establish a success rate, generalization, hidden-benchmark performance, or human parity."
        ),
    }
    output = ROOT / "artifacts" / "verification" / "verification.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    if report["decision"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
