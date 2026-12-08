# AIPE — Thermal Design

`aipe_thermal` computes junction, case and sink temperatures of power semiconductors and sizes their cooling with
analytical models in SI units. It is the thermal tool of the AIPE (AI for Power Engineering) ecosystem. It does not
know converter topologies: the input is a list of switch positions, the loss of each device (a value, a function of
junction temperature, or a profile over the repetition period) and the heat sink or cold plate each position sits on.
Every result is a correlation estimate with its validity recorded, never a CFD, FEM or measured value.

## Features

- **System evaluation** (`aipe-thermal system`, `aipe_thermal.system`): any number of switch positions, paralleled
  devices and shared sinks; mean temperatures from the shared-sink network with the electrothermal loop closed;
  junction-temperature ripple over the repetition period from a loss profile and a Foster or Cauer impedance; sets of
  operating points, sized on the worst and averaged by weight.
- **Cooling options**: natural convection and forced air on plate-fin heat sinks (fan-curve operating point, pressure
  drop, fin efficiency, spreading) and a liquid cold plate; the same optimiser outputs for each (thermal resistance,
  volume, mass, pressure drop, fan or pump power; cost is reported as not modelled).
- **Heat-sink optimisation**: seeded Pareto front of resistance, mass, fan power and volume, and Stage A screening
  with junction checks.
- **Validity**: every result says whether the correlations stayed inside their stated ranges.
- **AIPE-Core 0.2 Component Stress** in (`aipe_thermal.stress`): positions, groups and loss profiles straight from a
  stress document or a stress set.
- Worked cases: 10 kW dual active bridge (recorded numbers reproduced) and 100 kW three-phase inverter (placeholder
  devices; shows the 50 Hz ripple the steady-state model misses).

## Installation

```bash
pip install "aipe-thermal[core] @ git+https://github.com/AIPE-Labs/AIPE-Thermal-Design@v0.3.2"
# or, to work on it:
git clone https://github.com/AIPE-Labs/AIPE-Thermal-Design.git && cd AIPE-Thermal-Design
pip install -e ".[dev]"      # Python >= 3.10; numpy, scipy; dev adds pytest, pyyaml and aipe-core 0.2.x from PyPI
aipe-thermal self-test       # four checks against stored values, under 2 s
python -m pytest             # 112 tests, about 40 s
```

The `core` extra (`aipe-core>=0.2.1,<0.3`, from PyPI) is needed only for `aipe_thermal.stress` and the inverter case.

## Usage

```bash
aipe-thermal self-test                                                # is the installation working? needs no file
aipe-thermal system --input examples/system/inverter-100kw.json      # positions + loss profiles -> Tj mean, peak, ripple
aipe-thermal system --input examples/system/dab-10kw-set.json        # two operating points: sizing member, weighted means
aipe-thermal cooling-compare --input examples/dab-10kw/cooling-compare-secondary.json --no-electrothermal
aipe-thermal heatsink-pareto --input examples/dab-10kw/stage-a-forced-secondary.json --output stage-a.json
aipe-thermal network --input examples/dab-10kw/network-ti-reference.json
aipe-thermal electrothermal --input examples/dab-10kw/electrothermal-primary-ti-reference.json
aipe-thermal inverter-case --output out/                              # 100 kW inverter, placeholder devices
aipe-thermal dab-case --output out/                                   # 10 kW DAB case, about 10 s (--full: about 7 min)
```

```python
from aipe_thermal import network as net, system as sy

profile = sy.LossProfile(period_s=0.02, power_W=(120.0, 150.0, 60.0, 0.0, 0.0, 0.0, 0.0, 30.0))   # one device, 50 Hz
zth = net.FosterNetwork.from_pairs([(0.06, 0.005), (0.14, 0.03), (0.05, 0.2)])                     # (K/W, s)
position = sy.SwitchPosition("switch.a-high", sink="plate", loss=sy.DeviceLoss.from_profile(profile),
                             r_jc=0.25, r_cs=0.05, n_parallel=2, tj_max_C=175, tj_design_C=150, zth_jc=zth)
result = sy.evaluate_system([position], {"plate": net.SharedHeatSink(r_sa=0.05, t_ambient_C=50)}, t_ambient_C=50)
device = result["sinks"]["plate"]["devices"][0]
print(device["t_j_C"], device["ripple"]["tj_peak_C"], device["ripple"]["ripple_peak_to_peak_K"])
```

## Project Information

- Version: 0.3.2 (heat-sink correlation model 1.0.0, see CHANGELOG.md)
- Status: Prototype
- Developer: Fulong Li
- Organisation: Spirit Connect / AIPE Labs
- Repository: https://github.com/AIPE-Labs/AIPE-Thermal-Design
- License: MIT ([LICENSE](LICENSE)). The heat-sink correlation model derives from the research script
  "Heat Sink Optimization" by Dr. Fulong Li, which was published under CC BY 4.0 until November 2026.

## Documentation

- [AGENTS.md](AGENTS.md) — entry point for AI agents and scripts: commands, JSON inputs, result schemas, exit status
- [docs/models.md](docs/models.md) — every model: correlations and ranges, network, electrothermal loop, system evaluation and ripple, cases
- [docs/validation.md](docs/validation.md) — what the tests establish, regression against the recorded AIPE runs, CI and release
- [docs/high-power.md](docs/high-power.md) — what a 100 kW liquid-cooled module design needs that the models do not have
- [CHANGELOG.md](CHANGELOG.md) — release notes
- [aipe.yaml](aipe.yaml) — capability manifest
