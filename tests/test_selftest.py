# SPDX-License-Identifier: MIT
"""``aipe-thermal self-test`` and the quick default of ``aipe-thermal dab-case``."""

import json

from aipe_thermal import cli, selftest


def test_self_test_passes_and_reports_every_check_with_expected_and_obtained(capsys):
    assert cli.main(["self-test"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["schema"] == "aipe-thermal-self-test/0.1" and result["passed"] is True and result["duration_s"] < 2.0
    assert [c["name"] for c in result["checks"]] == ["network", "heat_sink_correlation", "electrothermal_loop", "ripple_solver"]
    for check in result["checks"]:
        assert check["passed"] and check["max_deviation"] <= check["tolerance_abs"] and set(check["expected"]) == set(check["obtained"])
    assert "does not show that any correlation matches hardware" in result["scope"]
    assert "available" in result["optional"]["aipe_core"]


def test_self_test_fails_with_exit_code_1_when_a_value_is_wrong_or_a_check_raises(monkeypatch, capsys):
    monkeypatch.setitem(selftest.CHECKS, "network", lambda: ({"t_j_C": 80.0}, {"t_j_C": 77.4791538}, 1e-9, "tampered"))
    monkeypatch.setitem(selftest.CHECKS, "ripple_solver", lambda: 1 / 0)
    assert cli.main(["self-test"]) == 1
    result = json.loads(capsys.readouterr().out)
    by_name = {c["name"]: c for c in result["checks"]}
    assert result["passed"] is False and by_name["network"]["passed"] is False and by_name["network"]["max_deviation"] > 2
    assert "ZeroDivisionError" in by_name["ripple_solver"]["error"] and by_name["heat_sink_correlation"]["passed"] is True


def test_dab_case_is_quick_by_default_and_reports_progress_on_stderr(monkeypatch, capsys):
    from aipe_thermal.cases import dab_10kw

    calls = []

    def fake(quick, output_dir, progress):
        calls.append(quick)
        progress("stage")
        return {"loss_estimates": {}, "cooling_comparison": {}, "heat_sink_stage_a": {}}

    monkeypatch.setattr(dab_10kw, "run_dab_case", fake)
    assert cli.main(["dab-case"]) == 0 and cli.main(["dab-case", "--quick"]) == 0 and cli.main(["dab-case", "--full"]) == 0
    assert calls == [True, True, False]
    captured = capsys.readouterr()
    assert captured.err.count("dab-case: stage") == 3 and "dab-case:" not in captured.out


def test_run_dab_case_names_its_stages():
    from aipe_thermal.cases import dab_10kw

    lines = []
    result = dab_10kw.run_dab_case(quick=True, progress=lines.append)
    assert result["quick_mode"] is True and len(lines) == 4
    assert sum("Stage A heat-sink screening" in line for line in lines) == 2


def test_help_states_the_duration_of_the_full_run(capsys):
    import pytest

    with pytest.raises(SystemExit):
        cli.main(["dab-case", "--help"])
    text = capsys.readouterr().out
    assert "about 10 s" in text and "--full" in text and "7 min" in text
