# Using `aipe-thermal` from an agent

Entry point for AI agents and scripts. Each calculation is one command: a JSON file in, a JSON document out. The
files under `examples/` are complete, runnable inputs; copy one and change the values.

```bash
pip install "aipe-thermal[core] @ git+https://github.com/AIPE-Labs/AIPE-Thermal-Design@v0.3.2"   # numpy, scipy; [core] adds aipe-core 0.2.x from PyPI
aipe-thermal self-test        # exit 0: the installation computes the package's reference values (under 2 s, no file needed)
aipe-thermal inverter-case    # a first result without any input file (0.4 s; placeholder devices)
```

The example inputs named below are in the repository, not in the installed package: clone it or copy the JSON from
this page. `self-test`, `inverter-case` and `dab-case` need no file.

## Contract

- **Input**: `--input file.json`. SI units throughout: lengths m, areas m^2, flows m^3/s, powers W, thermal
  resistances K/W, times s. Every absolute temperature is given either as `<name>_C` (degrees Celsius) or `<name>_K`
  (kelvin), never both. Values that look like the wrong unit (an ambient above 300 degC, a flow above 1 m^3/s) are
  rejected with a hint. Keys a command does not use are ignored, so `_comment` and `note` are allowed and a misspelt
  optional key silently takes its default.
- **Output**: one JSON document on stdout, or in the file given by `--output` (stdout then holds `written <path>`).
- **Exit status**: `0` success; `1` invalid input or missing file (`error: ...` on stderr); `2` command-line usage
  error (and, for `self-test`, `1` when a check fails); `3` an electrothermal iteration did not converge (the result is still written and records it).
- **What the numbers are**: analytical correlation estimates. Nothing is a CFD, FEM or measured value. Each result
  carries `validity`: `inside_stated_ranges` is `true`, `false` (see `out_of_range`) or `null` when no correlation was
  evaluated. Results outside a range are returned, not refused.
- **Cost** is not modelled; `optimiser_outputs.cost` is `null` with `cost_note`.

## The main command: `aipe-thermal system`

Use it for any converter. Describe positions, losses and cooling; the command does not need to know the topology.

```json
{
  "t_ambient_C": 40,
  "cooling": {"bridge": {"kind": "liquid", "length": 0.25, "width": 0.15, "base_thickness": 0.006, "n_channels": 20,
                         "channel_width": 0.004, "channel_height": 0.006, "wall_thickness": 0.003,
                         "coolant_inlet_C": 50, "volumetric_flow": 0.0002, "coolant": "water"}},
  "positions": [
    {"id": "switch.a-high", "sink": "bridge", "n_parallel": 2,
     "r_jc": 0.25, "r_cs": 0.05, "footprint_area_m2": 0.0012, "tj_max_C": 175, "tj_design_C": 150,
     "zth_jc": {"type": "foster", "stages": [{"resistance": 0.1, "time_constant": 0.005}, {"resistance": 0.15, "time_constant": 0.05}]},
     "loss": {"profile": {"period_s": 0.02, "power_W": [120, 150, 60, 0, 0, 0, 0, 30]}}}
  ],
  "heat_loads": [{"id": "busbar", "sink": "bridge", "power_W": 15, "footprint_area_m2": 0.002}]
}
```

| Field | Meaning |
| --- | --- |
| `cooling.<sink id>` | `kind` `natural` or `forced` (plate-fin `geometry`; forced needs `volumetric_flow` or `fan_curve`), `liquid` (cold plate, as above), or `fixed` with `r_sa` in K/W for a known sink resistance. Full examples: `examples/dab-10kw/cooling-compare-secondary.json` |
| `positions[].sink` | Which entry of `cooling` the position is mounted on. Positions with the same sink share it |
| `positions[].n_parallel` | Equal devices that realise the position (default 1). **`r_jc`, `r_cs`, `zth_jc`, `footprint_area_m2` and `loss` are those of ONE device** |
| `positions[].loss` | Exactly one of: `{"power_W": 55}`; `{"power_W_at_tj": [{"tj_C": 25, "power_W": 48}, {"tj_C": 175, "power_W": 70}]}` (linear in between, clamped outside); `{"profile": {"period_s", "power_W": [...], "edges_s"?}}` (mean loss in consecutive windows over the repetition period, equal windows unless `edges_s`); `{"profile_at_tj": {"period_s", "rows": [{"tj_C", "power_W": [...]}, ...]}}` |
| `positions[].zth_jc` | Foster stages, or `{"type": "cauer", "resistances": [...], "capacitances": [...]}`. Needed for the ripple; without it the mean is still computed |
| `heat_loads[]` | Other sources on a sink (magnetics, capacitors, busbars): fixed power |
| `members[]` | Instead of `positions`: a set of operating points, each `{"id", "role", "weight"?, "positions", "heat_loads"?}` on the same `cooling`; add `"weight_basis": "time"` or `"energy"` |
| `electrothermal`, `tj_initial_C`, `samples_per_window` | Optional: close the loss-temperature loop (default true), the temperature at which losses are first evaluated (default each position's `tj_design_C`, else 125), ripple samples per profile window (default 8) |

Result (`schema: aipe-thermal-system/0.1`):

```
summary.{total_loss_W, tj_max_mean_C, tj_max_peak_C, hottest_device, electrothermal_converged,
         all_within_design_limit, all_within_absolute_limit, inside_stated_validity_ranges, auxiliary_power_W}
sinks.<id>.{cooling, kind, fluid_inlet_C, total_power_W, t_sink_C, tj_max_mean_C, tj_max_peak_C, hottest_device}
sinks.<id>.devices[].{name, position, power_W, t_case_C, t_j_C, margin_to_tj_max_K, margin_to_tj_design_K, losses_W}
sinks.<id>.devices[].ripple.{computed, frequency_Hz, tj_mean_C, tj_peak_C, tj_min_C, ripple_peak_to_peak_K,
                             peak_above_mean_K, margin_to_tj_max_at_peak_K}      computed: false gives a reason
sinks.<id>.electrothermal.{performed, converged, iterations, losses_W}
sinks.<id>.validity.{inside_stated_ranges, assessed, statements[], out_of_range[], notes[]}
sinks.<id>.optimiser_outputs.{thermal_resistance_K_per_W, sink_to_fluid_K_per_W, volume_m3, mass_kg, pressure_drop_Pa,
                              fan_or_pump_power_W, volumetric_flow_m3_per_s, cost, cost_note, notes}
```

`t_j_C` is the mean over the repetition period (the steady-state value). `tj_peak_C` is the highest value within the
period; `all_within_*_limit` in `summary` use the peak. `--traces` adds the junction-temperature trace per device.

For a set (`schema: aipe-thermal-system-set/0.1`): `members[].result` (as above), `sizing.{member, tj_max_peak_C,
tj_max_peak_C_by_member, ...}` (the hottest member: size on it) and `weighted_mean.{total_loss_W, auxiliary_power_W,
tj_mean_C_by_device, normalised_weights}`.

## Other commands

| Command | Input (example file) | Result |
| --- | --- | --- |
| `cooling-compare --input F [--no-electrothermal]` | `t_ambient_C`, `devices[]` {`name`, `power_W`, `r_jc`, `r_cs`, `footprint_area_m2`, `tj_max_C`, `tj_design_C`}, `options[]` (`examples/dab-10kw/cooling-compare-secondary.json`) | `aipe-thermal-cooling-comparison/0.1`: `summary_table` ranked by junction temperature; each entry of `results` has `optimiser_outputs` and `validity_report` |
| `heatsink-pareto --input F` | Stage A task: `devices[]`, `cooling`, `materials`, `bounds`, `objectives`, `seed` (`examples/dab-10kw/stage-a-forced-secondary.json`, about 20 s) | `aipe-thermal-stage-a/0.1`: non-dominated candidates with junction checks, `optimiser_outputs`, `validity_report`, flagged candidates |
| `network --input F` | `sink` {`r_sa`, `t_ambient_C`}, `devices[]`, optional `transient` (`examples/dab-10kw/network-ti-reference.json`) | steady-state temperatures and margins; power-step transient when asked |
| `electrothermal --input F` | `sink`, `devices[]` with `i_rms_A`, `f_sw_Hz`, `rds_on`, optional `e_off` (`examples/dab-10kw/electrothermal-primary-ti-reference.json`) | converged losses and temperatures with the iteration record |
| `heatsink-front [options]` | flags only (`--help`) | `heatsink-pareto-front/1.0` with `--json FILE` |
| `dab-case [--full] [--output DIR]` | none | `aipe-dab-thermal-case/0.1`. About 10 s; `--full` uses the optimiser settings of the recorded study and takes about 7 min on four cores. One progress line per stage on stderr |
| `self-test` | none | `aipe-thermal-self-test/0.1`: `passed`, and per check `expected`, `obtained`, `tolerance_abs`. Four checks against stored values (network by hand calculation, one heat-sink correlation chain, electrothermal fixed point, ripple closed form). A pass shows the installation computes; it does not show that a correlation matches hardware. Exit 1 when a check fails |
| `inverter-case [--document F] [--output DIR]` | optional Component Stress document; needs the `core` extra | `aipe-inverter-thermal-case/0.1`; placeholder devices |

## From an AIPE-Core Component Stress document (Python)

```python
from aipe_thermal import stress as st, system as sy
from aipe_thermal.cases import inverter_100kw as inv          # PlaceholderSwitch: replace with a real loss law

document = st.load_component_stress(st.example_path(inv.EXAMPLE))   # or the path of your own document
part = st.PartThermal(r_jc=0.25, r_cs=0.05, footprint_area_m2=0.0012, n_parallel=2, tj_max_C=175, tj_design_C=150, zth_jc=inv.ZTH_JC)
positions = st.positions_from_stress(document, part, lambda slot, stress, part: st.device_loss_from_stress(
    stress, part.n_parallel, inv.SWITCH.conduction, inv.SWITCH.energy, windows=48))
result = sy.evaluate_system(positions, {"bridge": inv.cold_plate()}, t_ambient_C=40)
```

The slot's `group` becomes the sink id. The loss laws take kelvin (as Core does): `conduction(tj_K)` returns
`(current_A, gate) -> W` and `energy(tj_K)` returns `(event) -> J`, both for one device. A loss model that already
produces a profile hands it over with `DeviceLoss.from_profile` or `DeviceLoss.profile_table` instead.
`st.cases_from_stress_set` plus `sy.evaluate_system_set` do the same for a stress set.

## Not provided

CFD or FEM verification, measured data, device loss models (losses come from AIPE-Semiconductor-Database; the cases
here use stated placeholders), cost, and the items listed in [docs/high-power.md](docs/high-power.md): chip
cross-coupling in modules, pin-fin coolers, coolant heating along the flow path, pump curves, lifetime.
