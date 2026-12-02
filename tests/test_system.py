# SPDX-License-Identifier: MIT
"""Topology-independent entry point (aipe_thermal.system), the Core adapter and the two worked cases."""

import json
import math
from pathlib import Path

import pytest

from aipe_thermal import cli
from aipe_thermal import cooling as cl
from aipe_thermal import network as net
from aipe_thermal import screening as sc
from aipe_thermal import stress as st
from aipe_thermal import system as sy
from aipe_thermal.cases import dab_10kw as dc
from aipe_thermal.cases import inverter_100kw as inv

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / "examples" / "core-0.2.0"
OUTPUT_KEYS = {"thermal_resistance_K_per_W", "sink_to_fluid_K_per_W", "volume_m3", "mass_kg", "pressure_drop_Pa",
               "fan_or_pump_power_W", "volumetric_flow_m3_per_s", "cost", "cost_note", "notes"}


def fixed_position(name="Q1", loss=None, **kwargs):
    return sy.SwitchPosition(name, "sink", loss or sy.DeviceLoss.constant(10.0), r_jc=1.0, r_cs=0.2, **kwargs)


# ---------------------------------------------------------------- DAB: same numbers through the entry point


@pytest.mark.parametrize("bridge", ["primary", "secondary"])
def test_dab_case_through_the_entry_point_equals_the_cooling_comparison_exactly(bridge):
    options = dc.cooling_options()
    reference = cl.compare_cooling_options(dc.build_devices(bridge), options, dc.TI_AMBIENT_C, electrothermal=True)
    for option, expected in zip(options, reference["results"]):
        sink = sy.evaluate_system(dc.positions(bridge), {bridge: option}, dc.TI_AMBIENT_C)["sinks"][bridge]
        assert sink["tj_max_mean_C"] == expected["tj_max_C"]  # exact: the same devices, loss callables and solver
        assert sink["total_power_W"] == expected["total_power_W"] and sink["t_sink_C"] == expected["t_sink_C"]
        assert sink["electrothermal"]["iterations"] == expected["electrothermal"]["iterations"] == 4
        assert sink["optimiser_outputs"] == expected["optimiser_outputs"]


def test_dab_case_reproduces_the_recorded_junction_temperatures():
    # recorded by the AIPE DAB run of 2026-10-21 (docs/validation.md): natural / forced / liquid, electrothermal closure
    recorded = {"primary": (86.396, 71.076, 70.574), "secondary": (87.392, 69.541, 66.911)}
    for bridge, values in recorded.items():
        for option, value in zip(dc.cooling_options(), values):
            sink = sy.evaluate_system(dc.positions(bridge), {bridge: option}, dc.TI_AMBIENT_C)["sinks"][bridge]
            assert sink["tj_max_mean_C"] == pytest.approx(value, abs=5e-4)
            assert sink["devices"][0]["ripple"]["computed"] is False  # the DAB loss is flat over its period


def test_dab_from_the_core_document_differs_only_by_the_document_currents():
    document = st.load_component_stress(CORE / "dab-10kw" / "component-stress.json")
    positions = dc.positions_from_document(document)
    assert [p.sink for p in positions] == ["primary-bridge"] * 4 + ["secondary-bridge"] * 4
    forced = dc.cooling_options()[1]
    sinks = sy.evaluate_system(positions, {"primary-bridge": forced, "secondary-bridge": forced}, 40.0)["sinks"]
    # analytical 9.6715 A against the simulated 9.67 A: +0.005 K; analytical 19.343 A against 19.75 A: -0.88 K
    assert sinks["primary-bridge"]["tj_max_mean_C"] == pytest.approx(71.081, abs=2e-3)
    assert sinks["secondary-bridge"]["tj_max_mean_C"] == pytest.approx(68.661, abs=2e-3)
    assert positions[0].loss.losses(125.0)["switching_W"] == pytest.approx(6.75)


# ---------------------------------------------------------------- loss forms and the network


def test_fixed_sink_matches_hand_calculation_and_parallel_devices_are_named():
    positions = [fixed_position("Q1", n_parallel=2, tj_design_C=125.0), fixed_position("Q2", sy.DeviceLoss.constant(5.0))]
    result = sy.evaluate_system(positions, {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0)
    sink = result["sinks"]["sink"]
    assert [d["name"] for d in sink["devices"]] == ["Q1/1", "Q1/2", "Q2"]
    assert sink["t_sink_C"] == pytest.approx(40 + 25 * 0.5) and sink["tj_max_mean_C"] == pytest.approx(52.5 + 10 * 1.2)
    assert sink["validity"]["assessed"] is False and sink["validity"]["inside_stated_ranges"] is None
    assert sink["optimiser_outputs"]["cost"] is None and "not modelled" in sink["optimiser_outputs"]["cost_note"]
    assert sink["electrothermal"] == {"performed": False, "reason": "no loss on this sink depends on junction temperature"}


def test_loss_as_function_of_temperature_closes_the_loop_to_the_fixed_point():
    # P = 10 (1 + 0.01 (Tj - 25)), Tj = 40 + 1.7 P  ->  Tj = (40 + 17 - 4.25) / (1 - 0.17)
    loss = sy.DeviceLoss.function(lambda tj: 10.0 * (1 + 0.01 * (tj - 25.0)))
    sink = sy.evaluate_system([fixed_position(loss=loss)], {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0)["sinks"]["sink"]
    assert sink["electrothermal"]["converged"] and sink["tj_max_mean_C"] == pytest.approx(52.75 / 0.83, abs=0.02)
    table = sy.DeviceLoss.table([(25.0, 10.0), (125.0, 20.0)])
    same = sy.evaluate_system([fixed_position(loss=table)], {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0)["sinks"]["sink"]
    assert same["tj_max_mean_C"] == pytest.approx(sink["tj_max_mean_C"], abs=0.02)


def test_loss_table_clamping_is_reported():
    table = sy.DeviceLoss.table([(25.0, 100.0), (50.0, 110.0)])
    sink = sy.evaluate_system([fixed_position(loss=table)], {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0)["sinks"]["sink"]
    assert any("outside the loss table" in note for note in sink["validity"]["notes"])


def test_heat_load_warms_the_shared_sink_and_input_errors_are_named():
    base = sy.evaluate_system([fixed_position()], {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0)
    loaded = sy.evaluate_system([fixed_position()], {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0, [sy.HeatLoad("inductor", "sink", 20.0)])
    assert loaded["summary"]["tj_max_mean_C"] - base["summary"]["tj_max_mean_C"] == pytest.approx(10.0)
    assert [d["kind"] for d in loaded["sinks"]["sink"]["devices"]] == ["switch", "heat_load"]
    with pytest.raises(ValueError, match="no entry in cooling"):
        sy.evaluate_system([fixed_position()], {}, 40.0)
    with pytest.raises(ValueError, match="footprint_area_m2"):
        sy.evaluate_system([fixed_position()], {"sink": dc.cooling_options()[0]}, 40.0)
    with pytest.raises(ValueError, match="exactly one of"):
        sy.DeviceLoss.from_dict({"power_W": 1.0, "profile": {"period_s": 1.0, "power_W": [1.0]}})


# ---------------------------------------------------------------- ripple


def test_periodic_rise_of_one_stage_matches_the_closed_form():
    r, tau, period = 0.1, 0.05, 0.02
    rise = sy.periodic_rise([(r, tau)], sy.LossProfile(period, (200.0, 0.0)), samples_per_window=16)
    a = math.exp(-period / 2 / tau)
    peak = r * 200.0 * (1 - a) / (1 - a * a)
    assert rise["max_K"] == pytest.approx(peak, rel=1e-12) and rise["min_K"] == pytest.approx(peak * a, rel=1e-12)
    assert rise["mean_K"] == pytest.approx(r * 100.0)


def test_periodic_rise_matches_brute_force_integration_of_a_four_stage_network():
    stages = [(s.resistance, s.time_constant) for s in inv.ZTH_JC.stages]
    profile = sy.LossProfile(0.02, (150.0, 180.0, 90.0, 10.0, 0.0, 0.0, 5.0, 60.0))
    rise = sy.periodic_rise(stages, profile, samples_per_window=32)
    # independent check: explicit Euler over 120 periods (2.4 s, twelve time constants of the slowest stage)
    steps_per_window, dt = 500, 0.02 / 8 / 500
    state, trace = [0.0] * 4, []
    for period in range(120):
        for power in profile.power_W:
            for _ in range(steps_per_window):
                state = [x + dt / tau * (res * power - x) for x, (res, tau) in zip(state, stages)]
                if period == 119:
                    trace.append(sum(state))
    assert rise["max_K"] == pytest.approx(max(trace), rel=2e-3) and rise["min_K"] == pytest.approx(min(trace), rel=2e-3)


def test_cauer_ladder_gives_the_same_ripple_as_its_foster_form():
    foster = net.FosterNetwork.from_pairs([(0.05, 0.001), (0.2, 0.02), (0.15, 0.3)])
    flat = lambda stages: [x for pair in sorted(stages) for x in pair]  # noqa: E731
    assert flat(sy.foster_equivalent(foster.to_cauer())) == pytest.approx(flat(sy.foster_equivalent(foster)), rel=1e-9)
    profile = sy.LossProfile(0.02, (100.0, 0.0, 0.0, 0.0))
    results = []
    for zth in (foster, foster.to_cauer()):
        position = sy.SwitchPosition("Q", "sink", sy.DeviceLoss.from_profile(profile), r_jc=0.4, zth_jc=zth, tj_max_C=175.0)
        results.append(sy.evaluate_system([position], {"sink": net.SharedHeatSink(0.1, 40.0)}, 40.0)["sinks"]["sink"]["devices"][0])
    a, b = (r["ripple"] for r in results)
    assert a["computed"] and a["ripple_peak_to_peak_K"] == pytest.approx(b["ripple_peak_to_peak_K"], rel=1e-9)
    assert results[0]["t_j_C"] == pytest.approx(40 + 25 * 0.1 + 25 * 0.4)  # the mean is the steady-state value
    assert a["tj_peak_C"] > results[0]["t_j_C"] and a["margin_to_tj_max_at_peak_K"] == pytest.approx(175.0 - a["tj_peak_C"])


def test_profile_without_impedance_states_why_no_ripple_and_gives_the_bound():
    profile = sy.LossProfile(0.02, (100.0, 0.0))
    position = sy.SwitchPosition("Q", "sink", sy.DeviceLoss.from_profile(profile), r_jc=0.4)
    ripple = sy.evaluate_system([position], {"sink": net.SharedHeatSink(0.1, 40.0)}, 40.0)["sinks"]["sink"]["devices"][0]["ripple"]
    assert ripple["computed"] is False and "zth_jc" in ripple["reason"] and "20.000 K" in ripple["reason"]


# ---------------------------------------------------------------- inverter case and the Core adapter


@pytest.fixture(scope="module")
def inverter():
    return inv.run_inverter_case()


def test_inverter_case_reports_the_50_hz_ripple_the_steady_state_model_misses(inverter):
    head = inverter["headline"]
    assert head["ripple_frequency_Hz"] == pytest.approx(50.0) and head["devices"] == 12
    assert head["tj_mean_C"] == pytest.approx(72.67, abs=0.02) and head["tj_peak_C"] == pytest.approx(78.52, abs=0.02)
    assert head["ripple_peak_to_peak_K"] == pytest.approx(9.80, abs=0.02)
    assert head["steady_state_model_misses_K"] == pytest.approx(head["tj_peak_C"] - head["tj_mean_C"])
    sink = inverter["system_evaluation"]["sinks"]["bridge"]
    assert sink["kind"] == "liquid" and sink["validity"]["inside_stated_ranges"] is True
    assert sink["optimiser_outputs"]["pressure_drop_Pa"] > 0 and sink["optimiser_outputs"]["fan_or_pump_power_W"] > 0
    # six positions of one symmetry class, two devices each: equal means, equal peaks (the stress is only time-shifted)
    means = {round(d["t_j_C"], 6) for d in sink["devices"]}
    assert len(means) == 1 and all("PLACEHOLDER" in a or "placeholder" in a.lower() for a in inverter["assumptions"][2:5])


def test_parallel_devices_split_the_position_current():
    document = st.load_component_stress(inv.DOCUMENT, validate=False)
    _, stress = next(iter(document.switches()))
    one = st.device_loss_from_stress(stress, 1, inv.SWITCH.conduction, inv.SWITCH.energy, None)
    two = st.device_loss_from_stress(stress, 2, inv.SWITCH.conduction, inv.SWITCH.energy, 12)
    # resistive conduction: (i/2)^2 R per device = a quarter; switching energy linear in current: a half
    assert two.losses(100.0)["conduction_W"] == pytest.approx(one.losses(100.0)["conduction_W"] / 4, rel=1e-12)
    assert two.losses(100.0)["switching_W"] == pytest.approx(one.losses(100.0)["switching_W"] / 2, rel=1e-12)
    assert two.profile(100.0).mean_W == pytest.approx(two.mean_W(100.0), rel=1e-9) and not one.has_profile


def test_the_same_code_path_takes_the_dab_document_and_never_reads_the_topology(inverter):
    dab = st.load_component_stress(CORE / "dab-10kw" / "component-stress.json")
    positions = inv.positions(dab)  # the inverter's placeholder part on the DAB stress: only the document changes
    result = sy.evaluate_system(positions, {s: inv.cold_plate() for s in {p.sink for p in positions}}, 40.0)
    assert set(result["sinks"]) == {"primary-bridge", "secondary-bridge"} and result["summary"]["electrothermal_converged"]
    for module in ("system.py", "stress.py"):
        source = (ROOT / "src" / "aipe_thermal" / module).read_text(encoding="utf-8")
        assert ".topology" not in source and "dab" not in source.lower().replace("cases.dab_10kw", "")


def test_stress_set_is_sized_on_the_worst_member_and_averaged_by_weight():
    stress_set = st.load_stress_set(CORE / "dab-10kw" / "component-stress-set.json")
    part = st.PartThermal(1.1, 0.1, dc.TO247_FOOTPRINT_M2, 1, 175.0, 125.0)
    cases = st.cases_from_stress_set(stress_set, part, lambda slot, stress, data: st.device_loss_from_stress(
        stress, 1, lambda tj_K: (lambda i, gate: 0.075 * i * i), lambda tj_K: (lambda event: 0.0), None))
    forced = dc.cooling_options()[1]
    result = sy.evaluate_system_set(cases, {"primary-bridge": forced, "secondary-bridge": forced}, 40.0, stress_set.weight_basis)
    by_member = {m["id"]: m["result"]["summary"] for m in result["members"]}
    assert result["sizing"]["member"] == "member.rated" and result["weight_basis"] == "time"
    assert result["sizing"]["tj_max_peak_C"] == by_member["member.rated"]["tj_max_peak_C"] > by_member["member.half-load"]["tj_max_peak_C"]
    expected = 0.3 * by_member["member.rated"]["total_loss_W"] + 0.7 * by_member["member.half-load"]["total_loss_W"]
    assert result["weighted_mean"]["total_loss_W"] == pytest.approx(expected)
    unweighted = sy.evaluate_system_set([sy.OperatingCase("a", [fixed_position()])], {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0)
    assert unweighted["weighted_mean"]["members"] == []


# ---------------------------------------------------------------- the same outputs everywhere


def test_optimiser_outputs_have_the_same_names_in_comparison_screening_and_system():
    devices = dc.build_devices("secondary", with_loss_models=False)
    comparison = cl.compare_cooling_options(devices, dc.cooling_options(), 40.0, electrothermal=False)["results"]
    task = sc.StageATask(devices=devices, cooling="forced", flow_bounds=(0.003, 0.02), objectives=("r_th", "mass", "fan_power_W"),
                         n_weights=2, n_epsilon=0, maxiter=3, popsize=4, tj_limit_C=125.0)
    candidate = sc.run_stage_a(task)["pareto_set"][0]
    system = sy.evaluate_system(dc.positions("secondary"), {"secondary": dc.cooling_options()[1]}, 40.0)["sinks"]["secondary"]
    for outputs in [r["optimiser_outputs"] for r in comparison] + [candidate["optimiser_outputs"], system["optimiser_outputs"]]:
        assert set(outputs) == OUTPUT_KEYS and outputs["cost"] is None
    natural = comparison[0]["optimiser_outputs"]
    assert natural["pressure_drop_Pa"] is None and "buoyancy" in natural["notes"]["pressure_drop_Pa"] and natural["fan_or_pump_power_W"] == 0.0
    # the screening objectives are the same quantities under the optimiser's short names
    assert candidate["optimiser_outputs"]["mass_kg"] == pytest.approx(candidate["objectives"]["mass"])
    assert candidate["optimiser_outputs"]["thermal_resistance_K_per_W"] == pytest.approx(candidate["objectives"]["r_th"])
    assert candidate["optimiser_outputs"]["fan_or_pump_power_W"] == pytest.approx(candidate["objectives"]["fan_power_W"])


def test_validity_report_separates_range_violations_from_advisory_notes():
    report = cl.validity_report(["cold plate: ..."], ["Re_Dh = 2404 transitional; Gnielinski extrapolated below 3000",
                                                    "external loop (pump, radiator, hoses) not included: ..."])
    assert report["inside_stated_ranges"] is False and len(report["out_of_range"]) == 1 and len(report["notes"]) == 1
    assert cl.validity_report(["x"], [])["inside_stated_ranges"] is True


# ---------------------------------------------------------------- command line


def test_cli_system_runs_both_examples_and_matches_the_python_path(tmp_path, inverter):
    out = tmp_path / "inverter.json"
    assert cli.main(["system", "--input", str(ROOT / "examples" / "system" / "inverter-100kw.json"), "--output", str(out), "--traces"]) == 0
    result = json.loads(out.read_text(encoding="utf-8"))
    assert result["schema"] == "aipe-thermal-system/0.1"
    # the JSON carries the loss profiles at three temperatures (rounded to 1e-6 W); the Python path evaluates the law itself
    assert result["summary"]["tj_max_peak_C"] == pytest.approx(inverter["headline"]["tj_peak_C"], abs=1e-3)
    trace = result["sinks"]["bridge"]["devices"][0]["ripple"]["trace"]
    assert len(trace["time_s"]) == len(trace["tj_C"]) == 48 * 8 + 1
    out_set = tmp_path / "set.json"
    assert cli.main(["system", "--input", str(ROOT / "examples" / "system" / "dab-10kw-set.json"), "--output", str(out_set)]) == 0
    result = json.loads(out_set.read_text(encoding="utf-8"))
    assert result["schema"] == "aipe-thermal-system-set/0.1" and result["sizing"]["member"] == "member.rated"
    assert result["weighted_mean"]["normalised_weights"] == {"member.rated": 0.3, "member.half-load": 0.7}
