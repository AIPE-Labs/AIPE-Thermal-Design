# What a 100 kW liquid-cooled design needs beyond the present models

`aipe_thermal` 0.3.0 evaluates switch positions on shared sinks for any topology, and its inverter case runs at
100 kW. The correlations behind it were written for discrete devices on plate-fin sinks and a simple cold plate. This
page lists, for the high-power end (power modules on a baseplate, liquid cold plate, hundreds of amperes), what the
models do, what they leave out, and how much that matters. Nothing here is implemented; it is the list to work from.

"Inside the stated ranges" in a result means only that the correlations that were used stayed inside their own
ranges. It does not mean the items below are covered.

## 1. Inside the power module

| Present model | Missing | Consequence |
| --- | --- | --- |
| One junction per device with `r_jc` and an optional `zth_jc` | Separate switch and diode chips with their own losses and resistances (IGBT modules, SiC modules with Schottky diodes) | The loss of a position must be split by element before it is handed over; today the caller has to model each element as its own position |
| Devices on a sink couple only through the common sink node and per-footprint spreading | Thermal cross-coupling between chips on one substrate and baseplate (a Zth matrix) | Neighbouring chips in a module heat each other more than the model shows; the error grows with chip density |
| Parallel devices share current and loss equally | Static and dynamic current imbalance, and the positive or negative temperature feedback on it | The hottest of several parallel chips is underestimated |
| `r_cs` is a number given by the caller | A model of the baseplate-to-cold-plate interface (TIM thickness and conductivity over a large area, bow, pump-out) | For modules this interface is often the largest single resistance and is taken on trust |

## 2. Cold plate

| Present model | Missing | Consequence |
| --- | --- | --- |
| Parallel rectangular channels, uniform flow split, laminar Shah-London or Gnielinski / Dittus-Boelter | Pin-fin and direct-cooled baseplates, jet impingement, turbulators, serpentine paths | The common automotive and traction cooler types cannot be evaluated at all |
| Coolant temperature rise enters as one caloric term for the whole plate | Position along the flow: modules downstream of others see warmer coolant | Devices in series along the coolant path all get the same temperature; at 1 to 2 kW loss and 10 L/min the difference is 1.5 to 3 K per pass and adds up over several modules |
| Flow rate is an input | Pump curve and loop pressure drop (the fan-curve intersection exists only for air), radiator, hoses | The operating point of the loop and the inlet temperature are assumptions |
| Water and 50/50 ethylene glycol tables from 20 to 67 degC, clamped outside | Properties at 65 to 85 degC inlet, other mixtures, the wall-viscosity correction | Automotive inlet temperatures are outside the property table; the result is flagged only by a note |
| Warning for 2300 < Re < 3000; entrance enhancement neglected in laminar flow | A transition model; manifold maldistribution | Results near transition are uncertain in either direction |

## 3. Time

| Present model | Missing | Consequence |
| --- | --- | --- |
| Ripple over one repetition period with case and sink at their mean temperature | Case-to-sink and sink impedance in the ripple (`SharedHeatSink.zth_sa` exists but the ripple does not use it) | Correct at 50 Hz; at low output frequency (a drive near standstill, a few hertz) the ripple is underestimated |
| Loss profile evaluated at the mean junction temperature | Temperature feedback within the period | Small at 10 K ripple; grows with ripple |
| Steady operating points and weighted sets of them | Load steps, overload, start-up, mission-profile time series | No statement about transient overload capability |
| Mean and ripple junction temperature | Power-cycling lifetime (Coffin-Manson, LESIT, CIPS) | The outputs `tj_mean_C` and `ripple_peak_to_peak_K` are the inputs of such a model; the model is not here |

## 4. Other heat and other limits

- Magnetics, DC-link capacitors and busbars enter only as `HeatLoad`: a fixed power on a sink. Their own hot-spot
  temperatures and limits (capacitor core temperature, busbar joints at several hundred amperes) are not modelled.
- Ambient inside an enclosure, and the heat the cold plate does not take (convection and radiation from the module
  top, gate drivers), are not modelled.
- Cost is not modelled; every result says so.

## 5. Evidence

No configuration has a measured, CFD or FEM reference, at any power. For the high-power end the first reference
should be a module manufacturer's thermal test report or a conjugate heat-transfer simulation of one cold plate with
one module, because items 1 and 2 above are where the present model is most likely to be optimistic.

## Suggested order

1. Loss split by element and a per-element junction (needed as soon as the semiconductor database returns switch and
   diode losses separately).
2. Coolant temperature along the flow path, with positions ordered on it.
3. A pin-fin baseplate correlation and the baseplate interface.
4. Cross-coupling inside a module (requires manufacturer data or a simulation to fit).
5. Sink impedance in the ripple, for low output frequencies.
