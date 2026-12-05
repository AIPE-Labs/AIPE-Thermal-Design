# SPDX-License-Identifier: MIT
"""100 kW three-phase two-level inverter on a liquid cold plate: the second worked case of ``aipe_thermal.system``.

Input: the AIPE-Core example ``inverter-100kw/component-stress`` (shipped inside the ``aipe-core`` package from
0.2.1 on and read from there; ``aipe_thermal`` keeps no copy): six switch positions in one group,
800 V DC link, 400 V / 50 Hz, 100 kW at power factor 0.9, 10.05 kHz sine-triangle PWM, ideal switches.

EVERY device and cooling number in this module is a PLACEHOLDER chosen to exercise the code path
(see ``ASSUMPTIONS``). None is a datasheet value and no result is a prediction for a real part.
The loss law stands in for the AIPE-Semiconductor-Database evaluator, which is to supply the
loss profile once it accepts a Component Stress record.

What the case shows that the DAB case cannot: the loss of an inverter switch pulsates at the
output frequency, so the junction temperature has a 50 Hz ripple on top of the mean that the
steady-state network reports.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from aipe_thermal import network as net
from aipe_thermal.cooling import LiquidColdPlateOption
from aipe_thermal.stress import PartThermal, device_loss_from_stress, example_path, load_component_stress, positions_from_stress
from aipe_thermal.system import evaluate_system
from aipe_thermal.units import T0_K

EXAMPLE = "inverter-100kw/component-stress"  # name of the document among the examples shipped with AIPE-Core
T_AMBIENT_C = 40.0
N_PARALLEL = 2
WINDOWS = 48  # loss-profile windows per 20 ms period (0.42 ms each, about four switching periods)


@dataclass(frozen=True)
class PlaceholderSwitch:
    """Unipolar switch with a body diode. Placeholder numbers, per device; not a datasheet."""

    r_on_25C_ohm: float = 0.008
    r_on_175C_ohm: float = 0.0128  # factor 1.6, linear in between
    diode_v0_V: float = 1.5  # only for reverse current with the gate off (the fixture has no dead time, so unused there)
    diode_r_ohm: float = 0.006
    e_on_J: float = 6.0e-3  # hard turn-on at (v_ref, i_ref), 25 degC
    e_off_J: float = 3.0e-3
    e_rr_J: float = 0.5e-3
    v_ref_V: float = 600.0
    i_ref_A: float = 200.0
    e_tcoeff_per_K: float = 0.002

    def r_on(self, tj_K: float) -> float:
        return self.r_on_25C_ohm + (self.r_on_175C_ohm - self.r_on_25C_ohm) * (tj_K - T0_K - 25.0) / 150.0

    def conduction(self, tj_K: float) -> Callable[[float, str], float]:
        r_on = self.r_on(tj_K)

        def power(current: float, gate: str) -> float:
            if gate == "on" or current >= 0:
                return r_on * current * current  # the channel conducts in both directions
            return (self.diode_v0_V + self.diode_r_ohm * -current) * -current

        return power

    def energy(self, tj_K: float) -> Callable[[Any], float]:
        scale = 1.0 + self.e_tcoeff_per_K * (tj_K - T0_K - 25.0)
        reference = {"turn_on": self.e_on_J, "turn_off": self.e_off_J, "reverse_recovery": self.e_rr_J}

        def joule(event: Any) -> float:
            if event.commutation == "soft":
                return 0.0  # "unknown" is counted as hard
            return reference[event.kind] * scale * event.voltage / self.v_ref_V * abs(event.current) / self.i_ref_A

        return joule


SWITCH = PlaceholderSwitch()
ZTH_JC = net.FosterNetwork.from_pairs([(0.02, 0.5e-3), (0.06, 5e-3), (0.12, 30e-3), (0.05, 0.2)])  # sums to 0.25 K/W
PART = PartThermal(r_jc=0.25, r_cs=0.05, footprint_area_m2=0.040 * 0.030, n_parallel=N_PARALLEL, tj_max_C=175.0, tj_design_C=150.0,
                   zth_jc=ZTH_JC, note="placeholder 1200 V SiC device, two in parallel per position")

ASSUMPTIONS = [
    "Stress: AIPE-Core example document (ideal switches, no dead time, stiff DC link); see its provenance block.",
    f"Each of the six positions is realised by {N_PARALLEL} equal devices that share current and loss equally.",
    "PLACEHOLDER device: R_DS(on) 8 mOhm at 25 degC and 12.8 mOhm at 175 degC (linear), conducting in both directions "
    "with the gate on; E_on 6 mJ, E_off 3 mJ, E_rr 0.5 mJ at 600 V / 200 A, linear in voltage and current, +0.2 %/K; "
    "soft events cost nothing. To be replaced by the AIPE-Semiconductor-Database evaluator.",
    "PLACEHOLDER thermal data per device: Rth(j-c) 0.25 K/W with a four-stage Foster impedance (0.02 K/W, 0.5 ms; "
    "0.06 K/W, 5 ms; 0.12 K/W, 30 ms; 0.05 K/W, 200 ms), interface 0.05 K/W, footprint 40 x 30 mm, limits 150 degC "
    "(design) and 175 degC (absolute).",
    "PLACEHOLDER cooling: aluminium cold plate 250 x 150 mm, 20 channels 4 x 6 mm, water at 50 degC inlet, 12 L/min, "
    "pump efficiency 0.3; the external loop is not modelled.",
    f"Ambient {T_AMBIENT_C:.0f} degC (the document's operating point gives none).",
    f"Loss profile in {WINDOWS} equal windows per fundamental period: ripple faster than about 0.4 ms is averaged out.",
]


def cold_plate() -> LiquidColdPlateOption:
    return LiquidColdPlateOption(length=0.25, width=0.15, base_thickness=0.006, n_channels=20, channel_width=0.004,
                                 channel_height=0.006, wall_thickness=0.003, coolant_inlet_C=50.0, volumetric_flow=12.0 / 60000.0,
                                 name="liquid-cold-plate-Al-250x150-20-channels-water-12lpm", coolant="water", pump_efficiency=0.3)


def positions(document: Any, windows: int | None = WINDOWS) -> list[Any]:
    """Switch positions of any Component Stress document with the placeholder part of this case."""
    return positions_from_stress(
        document, PART,
        lambda slot, stress, part: device_loss_from_stress(
            stress, part.n_parallel, SWITCH.conduction, SWITCH.energy, windows,
            description="PLACEHOLDER SiC loss law (aipe_thermal.cases.inverter_100kw.PlaceholderSwitch)"))


def run_inverter_case(document_path: str | Path | None = None, output_dir: str | Path | None = None,
                      keep_traces: bool = False) -> dict[str, Any]:
    """Evaluate the inverter on the cold plate and compare the mean with the 50 Hz ripple."""
    path = Path(document_path) if document_path is not None else Path(example_path(EXAMPLE))
    document = load_component_stress(path, validate=False)
    cooling = {slot.group or slot.id: cold_plate() for slot, _ in document.switches()}
    system = evaluate_system(positions(document), cooling, T_AMBIENT_C, keep_traces=keep_traces)
    rows = [r for s in system["sinks"].values() for r in s["devices"] if r["kind"] == "switch"]
    hottest = max(rows, key=lambda r: r["ripple"]["tj_peak_C"])
    ripple = hottest["ripple"]
    result = {"schema": "aipe-inverter-thermal-case/0.1",
              "case": "100 kW three-phase two-level inverter, 800 V DC, 400 V / 50 Hz, 10.05 kHz; placeholder devices and cold plate",
              "source_document": {"id": document.id, "topology_label": document.topology, "file": path.name,
                                  "origin": "caller-supplied document" if document_path is not None else f"AIPE-Core shipped example {EXAMPLE}"},
              "assumptions": ASSUMPTIONS,
              "headline": {
                  "loss_per_device_W": hottest["losses_W"], "devices": len(rows), "total_loss_W": system["summary"]["total_loss_W"],
                  "tj_mean_C": ripple["tj_mean_C"], "tj_peak_C": ripple["tj_peak_C"], "tj_min_C": ripple["tj_min_C"],
                  "ripple_peak_to_peak_K": ripple["ripple_peak_to_peak_K"], "ripple_frequency_Hz": ripple["frequency_Hz"],
                  "steady_state_model_misses_K": ripple["peak_above_mean_K"],
                  "loss_peak_over_mean": ripple["loss_peak_W"] / ripple["loss_mean_W"],
                  "statement": "The steady-state network reports the mean junction temperature; the peak within the 50 Hz period is "
                               "higher by 'steady_state_model_misses_K'. Placeholder inputs: the numbers show the mechanism and its size "
                               "for these inputs, not a design result."},
              "system_evaluation": system,
              "disclaimer": "Placeholder device and cooling data; analytical correlations; no CFD, FEM or measured values."}
    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        result["written_to"] = str(out / "inverter-thermal-case.json")
        (out / "inverter-thermal-case.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


__all__ = ["EXAMPLE", "ASSUMPTIONS", "PlaceholderSwitch", "SWITCH", "PART", "ZTH_JC", "cold_plate", "positions", "run_inverter_case"]
