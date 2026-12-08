# Changelog

Two numbering schemes live in this repository, on purpose:

* **Distribution version** (`aipe-thermal`, `aipe_thermal.__version__`): starts at **0.2.0** with the packaged
  release below. "0.1" was the unpackaged state consumed by the first executed AIPE DAB workflow run
  (2026-10-21): the loose `heatsink_model.py` here plus the `pea.thermal` modules inside AIPE-Electrical-Design
  (distribution `pea` 0.1.0, which located this repository through a sibling-directory lookup). 0.2.0 is the first
  version that installs, has a manifest and CI, and bundles both halves; it is a Prototype (correlations tested
  against analytic limits and recorded runs, no CFD/FEM/measurement), so it stays below 1.0.
* **Heat-sink model version** (`aipe_thermal.heatsink.__version__`, formerly `heatsink_model.__version__`): the
  correlation model keeps its own version **1.0.0** from the October 2026 refactor, because the AIPE evidence
  records of the executed workflow reference it (`tool.version` / `model.version` = 1.0.0) and the model physics did
  not change in 0.2.0.

Licensing: everything in this repository is MIT from the first tagged release (`v0.2.0`) on. The heat-sink
correlation model derives from the research script `HS_main.py` ("Heat Sink Optimization" by Dr. Fulong Li, archived
commit f9ae29a), which the author published under CC BY 4.0 from November 2025; revisions of this repository before
the relicensing commit remain available under the terms they were published with.

## 0.3.2 -- 2026-12-07 (distribution `aipe-thermal`)

Manifest and packaging only: how to start, for the AIPE-Registry 0.3.0 task index. No code path, result or number
changes.

### Added

- `aipe.yaml` `quickstart`: the one-line install (`aipe-thermal[core]` from this repository's tag), what the install
  cannot bring (Python 3.10 or later, git), `self_test: aipe-thermal self-test`, `first_command: aipe-thermal
  inverter-case`, and AGENTS.md as the documentation entry point. Each command was run in a fresh virtual
  environment from an empty directory before it was declared. The install line includes the `core` extra so that
  the first command (the inverter case, which shows the 50 Hz ripple) works; the extra adds one pure-Python package
  without dependencies.
- `aipe.yaml` `tasks`: five tasks in the words a user would use (junction temperatures of switch positions, ripple at
  the fundamental frequency, electrothermal loop, cooling-concept comparison, heat-sink sizing), each mapped to one of
  the manifest's capabilities, with the usual next step (`aipe.cad-agent` for the geometry of a sized sink,
  `aipe.field-simulation` for its verification).

### Changed

- The `core` and `dev` extras take AIPE-Core from PyPI (`aipe-core>=0.2.1,<0.3`) instead of its Git tag, so the
  install needs GitHub only for this package.
- The CI manifest job validates against AIPE-Registry v0.3.0 (was: its `main`), together with the Registry's snapshots of the
  capabilities that the tasks name as next steps, so that those ids resolve; only diagnostics about this manifest and
  the Core manifest decide the result.

## 0.3.1 -- 2026-12-04 (distribution `aipe-thermal`)

First-contact fixes. No model, result schema or number of an existing function changes.

### Changed

- **`aipe-thermal dab-case` is quick by default** (about 10 s). The former default ran the two Stage A screenings
  with the optimiser settings of the recorded study and printed nothing for about 7 minutes (measured on four cores),
  which looked like a hang. Those settings are now behind `--full`; `--quick` is still accepted. One line per stage
  goes to stderr, and `--help` states the durations. The Python function `run_dab_case(quick=False)` keeps its
  default and gained a `progress` callback. The recorded-run regression tests call the screening with explicit
  settings and are unchanged.
- **AIPE-Core 0.2.1**: the `core` and `dev` extras install it; the example Component Stress documents are read from
  the `aipe-core` package (`aipe_thermal.stress.example_path`) instead of the copies that 0.3.0 kept under
  `examples/core-0.2.0/` and as package data, which are removed (the files are byte-identical in Core 0.2.0 and
  0.2.1). `cases.inverter_100kw.DOCUMENT` is replaced by `EXAMPLE`, the name of the document in Core.
- **Manifest**: `compatibility` and the `aipe.core` dependency say `0.2.x` (the Registry schema accepts it since
  Registry 0.2.0); the CI manifest job validates against AIPE-Core v0.2.1.

### Added

- **`aipe-thermal self-test`** (`aipe_thermal.selftest.run_self_test`, schema `aipe-thermal-self-test/0.1`): four
  checks against values stored in the package, each with its tolerance: the shared-sink network against a hand
  calculation, one heat-sink correlation chain against the model's regression value (1.426012 K/W, 1.609200 kg), the
  electrothermal loop against a closed-form fixed point, the ripple solver against a closed form. Under two seconds,
  no input file, no optional dependency; exit 1 when a check fails. A pass shows that the installation computes the
  reference values; it does not show that any correlation matches hardware, and the output says so.
- README and AGENTS.md name the commands that need no file from the repository (`self-test`, `inverter-case`,
  `dab-case`) as the first things to run after an install.

## 0.3.0 -- 2026-12-01 (distribution `aipe-thermal`)

The package no longer needs to know a topology. Results of existing functions are unchanged; new keys were added to
some of them. The heat-sink correlation model stays 1.0.0.

### Added

- **`aipe_thermal.system` and `aipe-thermal system`**: topology-independent entry point. Input: switch positions
  (`SwitchPosition`: sink, devices in parallel, Rth, footprint, limits, optional Foster or Cauer `zth_jc`), the loss
  of one device in any of the forms a loss model can hand over (`DeviceLoss`: value, function or table over junction
  temperature, `DeviceLossModel`, profile over the repetition period, profile as a function or table of temperature),
  cooling per sink (an option of `aipe_thermal.cooling` or a fixed `SharedHeatSink`), optional `HeatLoad`s.
  Output (`aipe-thermal-system/0.1`): mean junction, case and sink temperatures from the existing shared-sink network
  and electrothermal loop, and the junction-temperature ripple over the repetition period (exact periodic response of
  the impedance stages to the piecewise-constant loss profile): peak, minimum, peak-to-peak, the amount the
  steady-state value misses, margins at the peak.
- **Sets of operating points**: `evaluate_system_set` / `"members"` in the JSON (`aipe-thermal-system-set/0.1`): every
  member evaluated on the same cooling, the sizing member (highest junction temperature) named, weighted means of
  loss, auxiliary power and mean junction temperatures over the members that carry a weight.
- **`aipe_thermal.stress`** (optional extra `core`, AIPE-Core 0.2.0): `positions_from_stress`,
  `device_loss_from_stress` (position current divided by the devices in parallel, loss profile in equal windows),
  `cases_from_stress_set`. Slot groups become sinks. Kelvin on the Core side, degrees Celsius here.
- **`aipe_thermal.cases.inverter_100kw` and `aipe-thermal inverter-case`**: Core's 100 kW three-phase inverter example
  with placeholder devices on a placeholder cold plate. For these inputs: 55.2 W per device, mean junction 72.7 degC,
  peak 78.5 degC, 50 Hz ripple 9.8 K peak to peak; the steady-state network alone reports the mean, 5.8 K below the
  peak. Placeholders are listed in `ASSUMPTIONS`; this is not a design result.
- **Optimiser outputs, same names everywhere**: `optimiser_outputs` in every cooling-comparison result, every Stage A
  candidate and every sink of a system result: `thermal_resistance_K_per_W`, `sink_to_fluid_K_per_W`, `volume_m3`,
  `mass_kg`, `pressure_drop_Pa`, `fan_or_pump_power_W`, `volumetric_flow_m3_per_s`, `cost` (`null`) with `cost_note`
  ("not modelled"), and `notes` for quantities a model does not have. `cooling.optimiser_outputs`.
- **Validity report**: `validity_report` / `validity` next to the existing `validity` and `warnings` lists:
  `inside_stated_ranges` (true, false, or null when no correlation was evaluated), `out_of_range`, `notes`.
  `cooling.validity_report`.
- `cases.dab_10kw.positions(bridge)` and `positions_from_document(document)`; `run_dab_case` adds
  `system_evaluation` (both bridges on the forced-air option through the entry point).
- Examples: `examples/system/inverter-100kw.json` (loss profiles at three junction temperatures),
  `examples/system/dab-10kw-set.json` (two operating points), and unchanged copies of the AIPE-Core 0.2.0 example documents
  (commit 4aaf4d2): the DAB documents and set under `examples/core-0.2.0/`, the inverter document as package data
  (`aipe_thermal/cases/data/`). Checksums in `examples/core-0.2.0/README.md`.
- `docs/high-power.md`: what a 100 kW liquid-cooled module design needs that the present models do not have.
- `.github/workflows/release.yml`: after the `tests` workflow succeeds on `main`, if `v<version>` has no tag and this
  file has a section for the version, the commit is tagged and published as a GitHub Release with that section as
  notes. Nothing happens otherwise.

### Changed

- `cases.dab_10kw` is built on the entry point: `build_devices` derives its devices from `positions`. All recorded
  numbers are reproduced: the entry point gives exactly the junction temperatures of `compare_cooling_options`
  (difference 0.0 for both bridges and all three options), which the regression tests compare with the values
  recorded on 2026-10-21 (primary 86.396 / 71.076 / 70.574 degC, secondary 87.392 / 69.541 / 66.911 degC).
- Fed from Core's analytical DAB document instead of the simulated currents, the same case gives 71.081 degC (primary,
  +0.005 K; 9.6715 A against 9.67 A) and 68.661 degC (secondary, -0.88 K; 19.343 A against the simulated 19.75 A) on
  the forced-air option. The difference is the input current, not the model.
- README and AGENTS.md rewritten around the entry point.

### Removed

- `HS_main.py` (repository-root wrapper; use `aipe-thermal heatsink-front`), `docs/legacy/` (historic HTML summary of
  the 2024 script), `requirements.txt` (use `pip install -e ".[dev]"`) and `aipe_thermal._compat` with
  `aipe_thermal.check_legacy_environment` (the `HEATSINK_OPT_DIR` deprecation warning). Nothing in the package or in
  AIPE-Workflows used them. `cases.dab_10kw._json_default` is gone; `json_default` is the name.
- Kept on purpose: the `legacy_*` functions in `aipe_thermal.heatsink.model`. They hold the formulas of the original
  script and are the evidence for the corrections listed under 1.0.0 (tested in `tests/test_heatsink_model.py`).

### For AIPE-Workflows

Nothing it calls changed name or value: `cooling.CoolingDevice`, `option_from_dict`, `compare_cooling_options`,
`screening.StageATask.from_dict`, `run_stage_a`, `cases.dab_10kw.cooling_options`, `json_default`,
`heatsink.get_material`, `PlateFinHeatSink`. New keys appear in the results (`optimiser_outputs`, `validity_report`).

### Not done

- Device loss from a real loss model: the inverter case uses a placeholder law until AIPE-Semiconductor-Database
  evaluates a Component Stress record.
- Everything in `docs/high-power.md`.
- No independent (CFD, FEM, measured) check of any correlation; the ripple solver is checked against a closed form
  and against brute-force time integration.

## 0.2.0 -- 2026-11-28 (distribution `aipe-thermal`)

First tagged release (`v0.2.0`). The packaging below was merged on 2026-10-21; the *Release preparation* items were added afterwards,
before the tag. No model equation, result schema or numerical output changed in the release preparation.

### Release preparation (2026-11)

- **Licence: MIT for the whole repository** (was `CC-BY-4.0 AND MIT`). The copyright holder of the CC BY 4.0 material
  (the original script and its October 2026 refactor, both committed from the owner's own accounts) relicensed it so
  that all AIPE code carries one licence. `LICENSE` holds the MIT text; `LICENSE.md` (CC BY 4.0 text), `LICENSE-MIT.md`
  and the per-file table `LICENSES.md` are gone; every SPDX header reads `MIT`; `pyproject.toml` and `aipe.yaml`
  declare `MIT`. `aipe_thermal.heatsink.__license__` is `"MIT"` and `__attribution__` (copied into every
  `heatsink-pareto-front/1.0` record) no longer names CC BY 4.0; it still credits the original work. This string is
  the only output that changed.
- Repository moved to the `AIPE-Labs` organisation: links in `README.md`, `pyproject.toml`, `aipe.yaml` and the CI
  workflow updated; the Core schema reference in `aipe.yaml` uses the Core 0.1.0 identifier
  (`https://raw.githubusercontent.com/AIPE-Labs/AIPE-Core/v0.1.0/schemas/...`); the CI manifest job validates against
  `AIPE-Labs/AIPE-Registry` and `AIPE-Labs/AIPE-Core` at `v0.1.0`.
- `AGENTS.md`: entry point for agents (commands, JSON inputs with the example files, result schemas, exit status).
- CLI: a missing input key is reported as `error: missing required key 'r_sa' ...` instead of `error: 'r_sa'`; an
  unknown `transient.device` gets a message instead of an empty one. Exit codes unchanged.

### Structure

- New installable package `aipe_thermal` (src layout, `pyproject.toml`, dependencies numpy >= 1.24 and scipy >= 1.10
  only, Python >= 3.10). Console script `aipe-thermal` and `python -m aipe_thermal`.
- `heatsink_model.py` moved (with history) to `src/aipe_thermal/heatsink/model.py`; `aipe_thermal.heatsink`
  re-exports every public name, so `import aipe_thermal.heatsink as hm` replaces the module that
  `pea.thermal._sibling.load_heatsink_model()` returned. `HS_main.py`'s logic moved to
  `aipe_thermal.heatsink.frontend` (also `aipe-thermal heatsink-front ...`).
- Migrated from AIPE-Electrical-Design `pea/thermal` (commit e19baaf, formerly 614ecd5 before that repository's history was rewritten on 2026-11-28; MIT): `network.py`, `electrothermal.py`,
  `cooling.py`, `heatsink_optimisation.py` -> `screening.py`, `dab_case.py` -> `cases/dab_10kw.py`,
  `__main__.py` -> `cli.py`. Imports now point at the package; `_sibling.py` (sibling-checkout locator) is gone.
- `aipe.yaml` capability manifest (`aipe.thermal-design`, validated with the AIPE-Registry validator), GitHub Actions
  (pytest on Python 3.10 / 3.11 / 3.12, documented commands, manifest validation),
  `docs/models.md`, `docs/validation.md`, `examples/dab_10kw_cooling.py` and CLI inputs under `examples/dab-10kw/`.
- The historic documentation moved to `docs/legacy/heat_sink_optimization_summary.html` and
  `docs/heat_sink_geometry.png`; the tracked `.idea/` IDE files were removed (already in `.gitignore`).

### Behaviour

- Input validation (`aipe_thermal.units`): absolute temperatures are degrees Celsius with the `_C` suffix (or
  `_K` keys in dictionaries / JSON, exactly one of the two); ambient and coolant temperatures above 300 degC and any
  absolute temperature above 600 degC are rejected with the hint that the value looks like kelvin; volumetric flows
  are m^3/s and values above 1 m^3/s are rejected with the hint to convert from L/min or CFM; geometry must be
  positive and finite. Applied to `OperatingPoint`, `SharedHeatSink`, `DeviceThermalPath`, `CoolingDevice`,
  `PlateFinGeometry`, `ForcedAirOption`, `LiquidColdPlateOption`, `StageATask`, `iterate()` and the CLI.
- `HEATSINK_OPT_DIR` and the `../HeatSinkOptimisation` directory are no longer consulted anywhere. Setting the variable
  only emits a `DeprecationWarning` (`aipe_thermal._compat.check_legacy_environment`). There is no repository-root
  `heatsink_model.py` any more: path-based loaders (the legacy `pea.thermal._sibling`) must import
  `aipe_thermal.heatsink` instead.
- Result `schema` identifiers renamed: `pea-thermal-cooling-comparison/0.1` -> `aipe-thermal-cooling-comparison/0.1`,
  `pea-thermal-stage-a/0.1` -> `aipe-thermal-stage-a/0.1` (`aipe-dab-thermal-case/0.1` and
  `heatsink-pareto-front/1.0` unchanged); `method` strings name `aipe_thermal.heatsink`. All numerical outputs are
  unchanged (see Regression below).
- CLI: new `heatsink-front` subcommand (the former `HS_main.py` options), `--version`, kelvin inputs; exit codes 0 /
  1 / 3 as before.
- `aipe_thermal.cases.dab_10kw.json_default` is public (`_json_default` kept as an alias for existing callers).

### Compatibility

- `HS_main.py` at the repository root is a thin wrapper around `aipe_thermal.heatsink.frontend`; every documented
  `python HS_main.py ...` command still runs (requires `pip install -e .`). It may be removed in 0.3.
- `requirements.txt` now just installs the package (`-e .[dev]`) plus the optional matplotlib.

### Regression against the recorded AIPE runs (all reproduced to floating-point precision)

| Quantity | Recorded (before packaging) | 0.2.0 |
| --- | --- | --- |
| Heat-sink model, L = W = 0.1 m, H = 0.05 m, t = 2 mm, b = 6 mm, t_bp = 5 mm, Cu, dT = 40 K | R = 1.426012 K/W, m = 1.609200 kg | identical |
| Cooling comparison, secondary bridge, database losses (wf-dab-10kw-first) | liquid 63.040 / forced 64.291 / natural 79.230 degC | identical (63.040292612666 / 64.290973018107 / 79.229518630824) |
| Stage A forced-air screening, secondary bridge (seed 1) | 8 candidates, 6 feasible, knee A-001: 0.4405 K/W, 0.2783 kg, 0.294 W | identical (all 8 candidates to 1e-9 relative) |
| DAB case electrothermal closure (dab-thermal-case.json) | primary 70.57 / 71.08 / 86.40 degC, secondary 66.91 / 69.54 / 87.39 degC, 4 iterations each | identical |

No migrated number differs: the modules were copied verbatim apart from imports, validation and labels, and the
seeded differential evolution reproduces bit-for-bit with the same scipy generator (1.15.3 in the recording and in the
verification environment).

### Tests

84 tests (`python -m pytest`, about 45 s): the 27 heat-sink model tests (the `HS_main` test now runs the wrapper as a
subprocess and the front end directly, +1), the 31 migrated `pea.thermal` tests (the sibling-locator test is replaced
by a bundled-model / deprecation-warning test; four CLI tests added), and new tests for units/validation (6),
recorded-run regression (11) and the manifest (4). See `docs/validation.md`.

## 1.0.0 -- 2026-10-21 (heat-sink correlation model, `heatsink_model.py`)

The original work is `HS_main.py` by Dr. Fulong Li (archived, commit f9ae29a). The 1.0.0 refactor below is a
derivative work: the corrections, the module split and the tests were made in October 2026 for the AIPE 10 kW DAB
workflow.

### Structure

- New importable module `heatsink_model.py` (SI units, docstrings with correlation
  validity ranges, JSON output). `HS_main.py` is now a thin CLI with an
  `if __name__ == "__main__"` guard; plotting is opt-in (`--plot`).
- `tests/test_heatsink_model.py` (pytest): analytic checks (fin efficiency limits,
  single-fin resistance, spreading-resistance limits, Poiseuille pressure drop,
  Bar-Cohen/TYC asymptotes, fan operating point) and a regression test that
  documents the original versus corrected objective values.
- The original formulas are kept verbatim as `legacy_thermal_resistance`,
  `legacy_heat_sink_mass` and `legacy_fitness` for regression use only.

### Corrections (file:line refer to the original `HS_main.py` at commit f9ae29a)

| # | Original defect | Location | Correction |
|---|-----------------|----------|------------|
| 1 | "Normalised" weighted objective is the identity (`Rha_norm = Rha`, `mh_norm = mh`, since commit 45004a0), so K/W and kg are summed directly | `HS_main.py:65-69` | Objectives scaled by `(f - utopia)/(nadir - utopia)` from seeded anchor runs (or user reference values) in `optimise_pareto`; weight sweep **and** epsilon-constraint; final non-dominated filter |
| 2 | `thermal_resistance()` contains only the fin-to-air convective term; base-plate conduction and spreading are absent although `t_bp` is an argument | `HS_main.py:39-53` | `heat_sink_resistance()` adds 1-D base conduction `t_bp/(k A)` and Lee-Song-Au-Moran spreading per device footprint (`spreading_resistance`, `HeatSource`) |
| 3 | Fin parameter `m = sqrt(2 h/(k t))` uses perimeter `2L` (fin thickness ignored) | `HS_main.py:28` | `fin_parameter` uses `P = 2 (L + t)`, `A_c = L t`; optional Harper-Brown tip correction |
| 4 | Material fixed to copper through default arguments (`k=K_COPPER`, `rho=RHO_COPPER`) while the README advertises Al/Cu; unexplained density fudge `8960*0.97` | `HS_main.py:16, 27, 47, 56` | `Material` table (`MATERIALS`: Al-6063-T5, Al-6061-T6, Al-pure, Cu-C11000, Cu-pure) selected per sink; sourced property values |
| 5 | Temperature rise fixed to 40 K in three places; no heat load | `HS_main.py:63, 85, 106` | `OperatingPoint(heat_W=...)` solves `dT = Q R(dT)` by damped fixed-point iteration (Brent fallback); `delta_T_K` mode kept |
| 6 | No forced-convection or pressure-drop model | -- | Teertstra-Yovanovich-Culham channel Nusselt (Gnielinski when turbulent), Kays & London entrance/exit losses, Muzychka-Yovanovich developing friction, fan curve operating point, fan power |
| 7 | `differential_evolution` unseeded | `HS_main.py:84` | Every run seeded (`ParetoSettings.seed` + run index); reproducibility tested |
| 8 | 100 repeated single-objective runs of the same scalar objective labelled "Pareto front" | `HS_main.py:82-101` | True Pareto method: anchors, weight sweep, epsilon-constraint, non-dominated filter (`pareto_filter`) |
| 9 | No `__main__` guard, no tests, no machine-readable output | whole file | Guarded CLI, pytest suite, `ParetoFront.to_json()` / `HeatSinkPerformance.to_json()` |
| 10 | Air properties fixed at one (unstated, ~320 K) temperature | `HS_main.py:7-12` | `air_properties(T)` Sutherland/ideal-gas fits evaluated at the film temperature every iteration |
| 11 | Fin count truncation leaves an unused strip of base; requested gap `b` used in the correlation regardless | `HS_main.py:33, 57` | Fins spread evenly: `gap_effective = (W - n t)/(n - 1)` used consistently for convection, pressure drop and areas |
| 12 | Elenbaas/Bar-Cohen correlation applied without stating validity | `HS_main.py:19-24` | Validity notes in every evaluation (`validity`, `warnings`): vertical isothermal plates, laminar, `b << L`, El band, fin efficiency > 0.8 |

### Regression values (documented in `tests/test_heatsink_model.py`)

Geometry L = W = 0.1 m, H = 0.05 m, t = 2 mm, b = 6 mm, t_bp = 5 mm, copper, dT = 40 K:

| Quantity | Original | Corrected (ambient 25 C) |
|----------|----------|--------------------------|
| Thermal resistance | 1.490181 K/W | 1.426012 K/W (1.424733 convective + 0.001279 base) |
| Mass | 1.564416 kg (rho 8691) | 1.609200 kg (rho 8940) |
| Weighted objective | 1.527299 (K/W + kg) | dimensionless, scaled per front |

The corrected resistance is lower mainly because the 13 fins are spread evenly
(gap 6.17 mm instead of 6 mm, higher Elenbaas number); the perimeter fix and
the base term act in the opposite direction. With four 16 x 20 mm footprints at
10 W each the corrected model reports 0.0757 K/W of spreading per footprint cell
and a solved rise of 51.84 K for 40 W.

### Not changed

- The six design variables and their default bounds (Table 7.1 of the thesis
  referenced by the original) are unchanged (`DesignBounds`).
- The Bar-Cohen & Rohsenow composite correlation is unchanged; only its inputs
  (properties, gap) and its documentation were corrected.
- No CFD or FEM results are produced; all models are analytical correlations.
