# SPDX-License-Identifier: MIT
"""Switch positions for :mod:`aipe_thermal.system` from an AIPE-Core Component Stress document.

Needs the optional dependency ``aipe-core`` 0.2.1 or later (``pip install "aipe-thermal[core]"``). The
rest of ``aipe_thermal`` does not import it.

A Component Stress document says what each switch *position* sees over the repetition period;
it does not name a device. The caller supplies, per slot, the thermal data of the part
(:class:`PartThermal`) and a loss law, and gets :class:`aipe_thermal.system.SwitchPosition`
objects whose sink is the slot's ``group``. No function here reads ``topology``.

Temperatures: Core and the loss-law callables use kelvin; ``aipe_thermal`` uses degrees
Celsius. The conversion happens here and nowhere else.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Callable, Sequence

from aipe_thermal import network as net
from aipe_thermal.system import DeviceLoss, LossProfile, OperatingCase, SwitchPosition
from aipe_thermal.units import T0_K

ConductionLaw = Callable[[float], Callable[[float, str], float]]
"""``tj_K -> (current_A of one device, gate "on"/"off") -> instantaneous conduction loss in W``."""
EnergyLaw = Callable[[float], Callable[[Any], float]]
"""``tj_K -> (SwitchingEvent with the current of one device) -> energy in J``."""


def _aipe_core() -> Any:
    try:
        import aipe_core
    except ImportError as exc:  # pragma: no cover - exercised only without the extra
        raise ImportError('aipe_thermal.stress needs AIPE-Core 0.2.x (0.2.1 or later): pip install "aipe-core>=0.2.1,<0.3", '
                          'or install aipe-thermal with its [core] extra') from exc
    return aipe_core


@dataclass
class PartThermal:
    """Thermal data of the part that realises a slot; resistances and impedance are those of ONE device."""

    r_jc: float
    r_cs: float = 0.0
    footprint_area_m2: float | None = None
    n_parallel: int = 1
    tj_max_C: float | None = None
    tj_design_C: float | None = None
    zth_jc: net.FosterNetwork | net.CauerNetwork | None = None
    r_spread: float = 0.0
    note: str = ""


def device_loss_from_stress(stress: Any, n_parallel: int, conduction: ConductionLaw, energy: EnergyLaw,
                            windows: int | None = 48, description: str = "", sources: Sequence[str] = ()) -> DeviceLoss:
    """Loss of ONE of ``n_parallel`` equal devices that share the stress of a switch position.

    The position current is divided by ``n_parallel`` before the laws are applied, in the
    conduction intervals and at the switching events. ``windows`` is the number of equal
    windows of the loss profile over the document's period (``None``: no profile, mean loss
    only). A profile is what makes the junction-temperature ripple visible.
    """
    if n_parallel < 1:
        raise ValueError("n_parallel must be at least 1")

    def conduction_law(tj_K: float) -> Callable[[float, str], float]:
        law = conduction(tj_K)
        return lambda current, gate: law(current / n_parallel, gate)

    def energy_law(tj_K: float) -> Callable[[Any], float]:
        law = energy(tj_K)
        return lambda event: law(replace(event, current=event.current / n_parallel))

    def profile(tj_C: float) -> LossProfile:
        tj_K = tj_C + T0_K
        return LossProfile(stress.period, tuple(stress.loss_profile(windows, conduction_law(tj_K), energy_law(tj_K))))

    return DeviceLoss.components(lambda tj_C: stress.conduction_loss(conduction_law(tj_C + T0_K)),
                                 lambda tj_C: stress.switching_loss(energy_law(tj_C + T0_K)),
                                 profile if windows else None,
                                 description or f"conduction and switching laws applied to the position stress / {n_parallel}",
                                 sources)


def positions_from_stress(document: Any, part: PartThermal | Callable[[Any], PartThermal],
                          loss: Callable[[Any, Any, PartThermal], DeviceLoss],
                          sink_of: Callable[[Any], str] | None = None) -> list[SwitchPosition]:
    """One :class:`SwitchPosition` per switch slot of a ``ComponentStress`` document.

    ``part(slot)`` gives the thermal data (or pass one ``PartThermal`` for all slots);
    ``loss(slot, switch_stress, part)`` gives the loss of one device, for example with
    :func:`device_loss_from_stress`; the stress it receives is already time-shifted for the slot.
    Positions with the same ``slot.group`` share a sink (``sink_of`` overrides the rule); a slot
    without a group gets a sink of its own, named after the slot.
    """
    positions = []
    for slot, switch_stress in document.switches():
        data = part(slot) if callable(part) else part
        sink = sink_of(slot) if sink_of is not None else (slot.group or slot.id)
        positions.append(SwitchPosition(slot.id, sink, loss(slot, switch_stress, data), data.r_jc, data.r_cs, data.footprint_area_m2,
                                        data.n_parallel, data.tj_max_C, data.tj_design_C, data.zth_jc, data.r_spread, data.note))
    return positions


def cases_from_stress_set(stress_set: Any, part: PartThermal | Callable[[Any], PartThermal],
                          loss: Callable[[Any, Any, PartThermal], DeviceLoss],
                          sink_of: Callable[[Any], str] | None = None) -> list[OperatingCase]:
    """One :class:`aipe_thermal.system.OperatingCase` per member of a Core ``StressSet`` (id, role and weight kept).

    A member whose operating point carries an ambient temperature (kelvin in Core) overrides the
    ambient of the evaluation for that member.
    """
    cases = []
    for member in stress_set.members:
        ambient_K = member.stress.operating_point.ambient_temperature
        cases.append(OperatingCase(member.id, positions_from_stress(member.stress, part, loss, sink_of), member.role, member.weight,
                                   t_ambient_C=ambient_K - T0_K if ambient_K is not None else None))
    return cases


def example_path(name: str) -> Any:
    """Path of an example document shipped with AIPE-Core (0.2.1 or later), e.g. ``"inverter-100kw/component-stress"``."""
    core = _aipe_core()
    if not hasattr(core, "example_path"):
        raise ImportError(f"aipe-core {getattr(core, '__version__', '?')} ships no example documents; install 0.2.1 or later")
    return core.example_path(name)


def load_component_stress(path: Any, validate: bool = True) -> Any:
    """``aipe_core.load_component_stress`` (validation needs ``aipe-core[validation]``)."""
    return _aipe_core().load_component_stress(path, validate=validate)


def load_stress_set(path: Any, validate: bool = True) -> Any:
    """``aipe_core.load_stress_set``."""
    return _aipe_core().load_stress_set(path, validate=validate)


__all__ = ["PartThermal", "example_path", "ConductionLaw", "EnergyLaw", "device_loss_from_stress", "positions_from_stress",
           "cases_from_stress_set", "load_component_stress", "load_stress_set"]
