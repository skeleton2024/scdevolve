from scdevolve.auditor import audit_analysis
from scdevolve.skill_loop import (
    RegressionFixture,
    SafetyPolicy,
    classify_failure,
    gate_candidate,
    propose_skill,
)

from test_auditor import manifest, task


def test_failure_drives_no_regression_skill_acceptance() -> None:
    frozen_task = task()
    invalid = manifest(inference_unit="cell", aggregation="none", paired_design=False)
    report = audit_analysis(frozen_task, invalid, expected_n_degs_min=80, expected_n_degs_max=120)
    assert classify_failure(report) == "PSEUDOREPLICATION"

    rule, candidate = propose_skill("PSEUDOREPLICATION")
    fixtures = (
        RegressionFixture("valid_donor_aware", manifest(), True),
        RegressionFixture(
            "invalid_pseudoreplication",
            invalid.model_copy(update={"aggregation": "pseudobulk_sum", "paired_design": True}),
            False,
        ),
    )
    revised, decision = gate_candidate(SafetyPolicy(), rule, candidate, frozen_task, fixtures)

    assert decision.decision == "accepted"
    assert decision.baseline_passes == 1
    assert decision.candidate_passes == 2
    assert rule in revised.rules
