# Using `aipe-thermal` from an agent

Entry point for AI agents and scripts. Each calculation is one command: a JSON file in, a JSON
document out. The files under `examples/dab-10kw/` are complete, runnable inputs; copy one and
change the values.

```bash
pip install "git+https://github.com/AIPE-Labs/AIPE-Thermal-Design@v0.2.0"   # needs numpy and scipy
aipe-thermal --version
```

## Contract

- **Input**: `--input file.json`. SI units throughout: lengths m, areas m^2, flows m^3/s, powers W,
  thermal resistances K/W. Every absolute temperature is given either as `<name>_C` (degrees
  Celsius) or `<name>_K` (kelvin), never both. Values that look like the wrong unit (an ambient
  above 300 degC, a flow above 1 m^3/s) are rejected with a hint.
- **Output**: one JSON document on stdout, or in the file given by `--output` (stdout then holds
  the line `written <path>`).
- **Exit status**: `0` success; `1` invalid input or missing file (`error: ...` on stderr);
  `2` command-line usage error; `3` the electrothermal iteration did not converge (the JSON
  result is still written and records the non-convergence).
- **What the numbers are**: analytical correlation estimates with validity notes and warnings
  recorded in the result. Nothing here is a CFD, FEM or measured value. Results outside a
  correlation's validity range carry a warning; they are not refused, so read `warnings`.

## Commands

| Command | Input (example file) | Result |
| --- | --- | --- |
| `network --input F` | `sink` {`r_sa`, `t_ambient_C`}, `devices[]` {`name`, `power_W`, `r_jc`, `r_cs`, `r_spread`, `tj_max_C`, `tj_design_C`, optional `zth_jc`}, optional `transient` (`network-ti-reference.json`) | `steady_state`: sink, case and junction temperatures and margins per device; `transient` when asked |
| `electrothermal --input F` | `sink`, `devices[]` with `i_rms_A`, `f_sw_Hz`, `rds_on` {`r_ref_ohm`, `t_ref_C`, `r_hot_ohm`, `t_hot_C`}, optional `e_off`, `fixed_switching_W` (`electrothermal-primary-ti-reference.json`) | `electrothermal`: converged losses and junction temperatures with the iteration record; `network_at_converged_losses` |
| `cooling-compare --input F [--no-electrothermal]` | `t_ambient_C`, `devices[]` {`name`, `power_W`, `r_jc`, `r_cs`, `footprint_area_m2`, `tj_max_C`, `tj_design_C`}, `options[]` each with `kind` `natural`, `forced` or `liquid` plus its geometry (`cooling-compare-secondary.json`) | schema `aipe-thermal-cooling-comparison/0.1`: `summary_table` ranked by maximum junction temperature, per-option details, warnings and review items |
| `heatsink-pareto --input F` | Stage A task: `devices[]`, `cooling`, `materials`, `bounds` per design variable, `objectives`, `seed` and optimiser settings (`stage-a-forced-secondary.json`, about 20 s) | schema `aipe-thermal-stage-a/0.1`: non-dominated candidates with junction checks and flagged candidates |
| `heatsink-front [options]` | flags only, see `aipe-thermal heatsink-front --help` | schema `heatsink-pareto-front/1.0` (with `--json FILE`) |
| `dab-case [--quick] [--output DIR]` | none | schema `aipe-dab-thermal-case/0.1`: the AIPE 10 kW DAB case; a summary on stdout, the full result in `DIR/dab-thermal-case.json` |

`aipe-thermal --help` prints the same layouts. Keys a command does not use are ignored, so
`_comment` and `note` fields are allowed and a misspelt optional key silently takes its default.

## Worked example

```bash
aipe-thermal cooling-compare --input examples/dab-10kw/cooling-compare-secondary.json --no-electrothermal
```

Four devices at 17.45 W each on one sink at 40 degC ambient: maximum junction temperature
63.0 degC (liquid cold plate), 64.3 degC (forced air), 79.2 degC (natural convection).

## From Python

`aipe_thermal.cooling.compare_cooling_options`, `aipe_thermal.screening.run_stage_a`,
`aipe_thermal.network.solve_steady_state`, `aipe_thermal.electrothermal.iterate` and
`aipe_thermal.heatsink.evaluate` are the functions behind the commands; every input dataclass has
`from_dict`. Models, correlations and validity ranges: [docs/models.md](docs/models.md). What the
test suite does and does not establish: [docs/validation.md](docs/validation.md).

## Not provided

CFD or FEM verification (Stage B is only flagged), measured data, device loss models beyond the
datasheet-style defaults (losses should come from AIPE-Semiconductor-Database), and Core
engineering-state documents (AIPE-Workflows maps these results into them).
