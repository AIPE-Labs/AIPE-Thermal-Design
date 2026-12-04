# SPDX-License-Identifier: MIT
"""``aipe-thermal self-test``: does this installation compute what the package is documented to compute?

Each check evaluates one part of the package and compares it with a value stored here, with a
stated tolerance. The stored values are a hand calculation, two closed forms and the regression
value of the heat-sink correlation model that the AIPE evidence records cite. The checks need
no input file and no optional dependency and take well under two seconds.

What a pass means: numpy, scipy and the package are installed and work together, and the
network, the electrothermal loop, the ripple solver and one full correlation chain give their
reference values. What it does not mean: that any correlation agrees with hardware. No check
here, and no test in the repository, compares with a measured, CFD or FEM result.
"""

from __future__ import annotations

import math
import time
from typing import Any, Callable

SCOPE = ("A pass shows that the installation computes the package's reference values. It does not show that any "
         "correlation matches hardware: nothing here is compared with a measured, CFD or FEM result.")


def _network() -> tuple[dict[str, float], dict[str, float], float, str]:
    from aipe_thermal import network as net

    paths = [net.DeviceThermalPath(f"Q{i}", 17.035979, 1.1, 0.1) for i in (1, 2)]
    result = net.solve_steady_state(paths, net.SharedHeatSink(0.5, 40.0))
    # T_sink = 40 + 2 * 17.035979 * 0.5; Tj = T_sink + 17.035979 * (1.1 + 0.1)
    return ({"t_sink_C": result["t_sink_C"], "t_j_C": result["t_j_max_C"]}, {"t_sink_C": 57.035979, "t_j_C": 77.4791538}, 1e-9,
            "shared-sink network: two devices of 17.035979 W, Rth 1.1 + 0.1 K/W, sink 0.5 K/W, 40 degC (hand calculation)")


def _heat_sink() -> tuple[dict[str, float], dict[str, float], float, str]:
    import aipe_thermal.heatsink as hm

    sink = hm.PlateFinHeatSink(0.1, 0.1, 0.05, 0.002, 0.006, 0.005, "Cu-C11000")
    perf = hm.evaluate(sink, hm.OperatingPoint(t_ambient_C=25.0, cooling="natural", delta_T_K=40.0))
    return ({"r_total_K_per_W": perf.r_total, "mass_kg": perf.mass_kg}, {"r_total_K_per_W": 1.426012, "mass_kg": 1.609200}, 1e-6,
            "heat-sink correlation chain: copper 100 x 100 x 50 mm plate-fin sink, natural convection, 40 K rise "
            "(regression value of heat-sink model 1.0.0)")


def _electrothermal() -> tuple[dict[str, float], dict[str, float], float, str]:
    from aipe_thermal import network as net
    from aipe_thermal import system as sy

    # P = 10 (1 + 0.01 (Tj - 25)) W, Tj = 40 + (0.5 + 1.0 + 0.2) P  ->  Tj = 52.75 / 0.83
    position = sy.SwitchPosition("Q", "sink", sy.DeviceLoss.function(lambda tj: 10.0 * (1.0 + 0.01 * (tj - 25.0))), r_jc=1.0, r_cs=0.2)
    result = sy.evaluate_system([position], {"sink": net.SharedHeatSink(0.5, 40.0)}, 40.0)
    return ({"t_j_C": result["summary"]["tj_max_mean_C"]}, {"t_j_C": 52.75 / 0.83}, 0.02,
            "electrothermal loop through the system entry point: linear loss law against its closed-form fixed point "
            "(tolerance = twice the loop's 0.01 K convergence criterion)")


def _ripple() -> tuple[dict[str, float], dict[str, float], float, str]:
    from aipe_thermal import system as sy

    resistance, tau, period, power = 0.1, 0.05, 0.02, 200.0
    rise = sy.periodic_rise([(resistance, tau)], sy.LossProfile(period, (power, 0.0)), samples_per_window=8)
    a = math.exp(-period / 2 / tau)
    peak = resistance * power * (1 - a) / (1 - a * a)
    return ({"max_K": rise["max_K"], "min_K": rise["min_K"], "mean_K": rise["mean_K"]},
            {"max_K": peak, "min_K": peak * a, "mean_K": resistance * power / 2}, 1e-9,
            "ripple solver: one RC stage (0.1 K/W, 50 ms) with a 200 W square-wave loss at 50 Hz against the closed form")


CHECKS: dict[str, Callable[[], tuple[dict[str, float], dict[str, float], float, str]]] = {
    "network": _network, "heat_sink_correlation": _heat_sink, "electrothermal_loop": _electrothermal, "ripple_solver": _ripple}


def run_self_test() -> dict[str, Any]:
    """Run every check; ``passed`` is true only if all of them are inside their tolerance."""
    import aipe_thermal
    import aipe_thermal.heatsink as hm

    start = time.perf_counter()
    checks = []
    for name, check in CHECKS.items():
        try:
            obtained, expected, tolerance, what = check()
            deviation = max(abs(obtained[k] - expected[k]) for k in expected)
            checks.append({"name": name, "what": what, "expected": expected, "obtained": obtained,
                           "tolerance_abs": tolerance, "max_deviation": deviation, "passed": bool(deviation <= tolerance)})
        except Exception as exc:  # a broken installation must be reported, not raised
            checks.append({"name": name, "passed": False, "error": f"{type(exc).__name__}: {exc}"})
    try:
        import aipe_core
        core = {"available": True, "version": getattr(aipe_core, "__version__", "unknown")}
    except ImportError:
        core = {"available": False, "note": 'not installed; needed only for aipe_thermal.stress and "aipe-thermal inverter-case" '
                                            '(pip install "aipe-thermal[core]")'}
    return {"schema": "aipe-thermal-self-test/0.1", "passed": all(c["passed"] for c in checks),
            "package": f"aipe-thermal {aipe_thermal.__version__}", "heatsink_model_version": hm.__version__,
            "checks": checks, "optional": {"aipe_core": core}, "duration_s": round(time.perf_counter() - start, 3), "scope": SCOPE}


__all__ = ["SCOPE", "CHECKS", "run_self_test"]
