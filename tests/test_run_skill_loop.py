from scdevolve.run_skill_loop import run


def test_demo_persists_accepted_no_regression_decision(tmp_path) -> None:
    output = tmp_path / "iteration.json"
    report = run(output)
    assert output.exists()
    assert report["decision"]["decision"] == "accepted"
    assert report["decision"]["baseline_passes"] == 1
    assert report["decision"]["candidate_passes"] == 2
    assert "not evidence" in report["claim_boundary"]
