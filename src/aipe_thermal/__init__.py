# SPDX-License-Identifier: MIT
"""Thermal design evaluation for power semiconductors and their cooling (SI units).

Modules:

- ``aipe_thermal.system`` -- the topology-independent entry point: switch positions with
  paralleled devices on shared sinks, mean temperatures, junction-temperature ripple over
  the repetition period, sets of operating points.
- ``aipe_thermal.stress`` -- positions and losses from an AIPE-Core Component Stress document
  (optional dependency ``aipe-core``; not imported by the package).
- ``aipe_thermal.heatsink`` -- plate-fin heat-sink correlation model: natural
  (Elenbaas / Bar-Cohen-Rohsenow) and forced (Teertstra-Yovanovich-Culham,
  Gnielinski) convection, pressure drop and fan operating point, fin efficiency,
  Lee-Song-Au-Moran spreading, heat-load solve and seeded Pareto optimiser.
  Original research by Fulong Li (``heatsink_model`` 1.0.0).
- ``aipe_thermal.network`` -- steady-state junction -> case -> interface ->
  shared heat sink -> ambient networks, Foster/Cauer transient impedances.
- ``aipe_thermal.electrothermal`` -- loss(Tj) <-> Tj fixed-point iteration with
  pluggable loss callables and datasheet-based defaults.
- ``aipe_thermal.cooling`` -- natural convection, forced air and liquid cold
  plate comparison for devices sharing one sink.
- ``aipe_thermal.screening`` -- Stage A analytical Pareto screening of plate-fin
  geometries with junction checks and FEM-verification flags.
- ``aipe_thermal.cases.dab_10kw``, ``aipe_thermal.cases.inverter_100kw`` -- worked cases.
- ``aipe_thermal.units`` -- unit conventions and input validation.
- ``aipe-thermal`` / ``python -m aipe_thermal`` -- JSON command-line interface.

Results are analytical correlation estimates with stated validity; none of them
is a CFD, FEM or measured value. MIT licence (``LICENSE``).
"""

from __future__ import annotations

from aipe_thermal._version import __version__
from aipe_thermal import electrothermal, network, units  # noqa: E402  (standard library only)
from aipe_thermal import heatsink  # noqa: E402  (numpy + scipy)
from aipe_thermal import cooling, screening, system  # noqa: E402

__all__ = ["__version__", "cooling", "electrothermal", "heatsink", "network", "screening", "system", "units"]
