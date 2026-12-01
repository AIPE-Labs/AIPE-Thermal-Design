# SPDX-License-Identifier: MIT
"""Topology-independent thermal evaluation of switch positions on shared heat sinks (SI units).

The caller describes *positions*, not a converter:

* each :class:`SwitchPosition` is one switch position realised by ``n_parallel`` equal
  devices; it names the heat sink or cold plate it is mounted on (``sink``);
* each device has a :class:`DeviceLoss`: a value, a function of junction temperature, or a
  profile over the repetition period (optionally a function of junction temperature too);
* each sink id maps to a cooling option of :mod:`aipe_thermal.cooling` (natural, forced,
  liquid) or to a fixed :class:`aipe_thermal.network.SharedHeatSink`.

:func:`evaluate_system` returns, per sink and per device, the mean junction, case and sink
temperatures from the steady-state shared-sink network with the electrothermal loop closed
where a loss depends on temperature, and, where a loss profile and a junction-to-case
thermal impedance are given, the junction-temperature ripple over the repetition period
that the steady-state model cannot see. :func:`evaluate_system_set` does this for several
operating points of one design, sizes on the worst member and reports weighted means.

Nothing here knows a topology. ``aipe_thermal.cases.dab_10kw`` and the inverter example are
callers; :mod:`aipe_thermal.stress` builds the positions from an AIPE-Core Component Stress
document.

Model limits, stated in every result: the ripple is the periodic response of the
junction-to-case impedance alone, with case and sink held at their mean temperature (their
thermal mass is assumed large against the repetition period); the loss profile is evaluated
at the mean junction temperature; parallel devices share current and loss equally.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Any, Callable, Mapping, Sequence

import numpy as np

from aipe_thermal import electrothermal as et
from aipe_thermal import network as net
from aipe_thermal.cooling import CoolingDevice, evaluate_option, optimiser_outputs, option_from_dict, validity_report
from aipe_thermal.units import temperature_C_from_mapping, validate_ambient_C, validate_temperature_C

SCHEMA = "aipe-thermal-system/0.1"
_AMBIENT_FROM_EVALUATION = "ambient taken from the evaluation"
SET_SCHEMA = "aipe-thermal-system-set/0.1"
DEFAULT_TJ_INITIAL_C = 125.0

RIPPLE_ASSUMPTIONS = [
    "Ripple = periodic steady-state response of the junction-to-case thermal impedance to the loss profile; case and "
    "sink are held at their mean temperature (thermal mass assumed large against the repetition period).",
    "The loss profile is evaluated at the mean junction temperature (no temperature feedback inside the period).",
    "Parallel devices of a position share current and loss equally.",
]


# ---------------------------------------------------------------------- losses


@dataclass(frozen=True)
class LossProfile:
    """Mean loss (W, one device) in consecutive windows that cover one repetition period.

    ``power_W[k]`` holds between ``edges_s[k]`` and ``edges_s[k + 1]``; without ``edges_s`` the
    windows are equal. This is the form AIPE-Core's ``SwitchStress.loss_profile`` returns.
    """

    period_s: float
    power_W: tuple[float, ...]
    edges_s: tuple[float, ...] | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "power_W", tuple(float(p) for p in self.power_W))
        if not self.power_W or self.period_s <= 0 or not math.isfinite(self.period_s):
            raise ValueError("LossProfile needs a positive period (s) and at least one window")
        if any(p < 0 or not math.isfinite(p) for p in self.power_W):
            raise ValueError("LossProfile powers must be finite and non-negative (W)")
        if self.edges_s is not None:
            edges = tuple(float(t) for t in self.edges_s)
            if (len(edges) != len(self.power_W) + 1 or abs(edges[0]) > 1e-12 * self.period_s
                    or abs(edges[-1] - self.period_s) > 1e-9 * self.period_s or any(b <= a for a, b in zip(edges, edges[1:]))):
                raise ValueError("edges_s must rise from 0 to period_s and have one entry more than power_W")
            object.__setattr__(self, "edges_s", edges)

    @property
    def durations_s(self) -> tuple[float, ...]:
        if self.edges_s is None:
            return (self.period_s / len(self.power_W),) * len(self.power_W)
        return tuple(b - a for a, b in zip(self.edges_s, self.edges_s[1:]))

    @property
    def mean_W(self) -> float:
        return sum(p * d for p, d in zip(self.power_W, self.durations_s)) / self.period_s

    @property
    def peak_W(self) -> float:
        return max(self.power_W)

    def to_dict(self) -> dict[str, Any]:
        d: dict[str, Any] = {"period_s": self.period_s, "power_W": list(self.power_W)}
        if self.edges_s is not None:
            d["edges_s"] = list(self.edges_s)
        return d


def _interpolate(table: Sequence[tuple[float, Any]], tj_C: float, combine: Callable[[Any, Any, float], Any]) -> Any:
    """Linear interpolation in junction temperature; clamped at the ends of the table."""
    if tj_C <= table[0][0]:
        return table[0][1]
    for (t0, v0), (t1, v1) in zip(table, table[1:]):
        if tj_C <= t1:
            return combine(v0, v1, (tj_C - t0) / (t1 - t0))
    return table[-1][1]


def _sorted_table(points: Sequence[Sequence[Any]], what: str) -> list[tuple[float, Any]]:
    table = sorted((validate_temperature_C(tj, f"{what} junction temperature"), value) for tj, value in points)
    if not table or any(b[0] <= a[0] for a, b in zip(table, table[1:])):
        raise ValueError(f"{what} needs at least one point and distinct junction temperatures")
    return table


@dataclass
class DeviceLoss:
    """Loss of ONE device of a position, in one of the forms a loss model can hand over.

    Build it with a factory: :meth:`constant`, :meth:`function`, :meth:`table`, :meth:`from_model`,
    :meth:`from_profile`, :meth:`profile_function`, :meth:`profile_table` or :meth:`components`.
    """

    description: str
    temperature_dependent: bool
    _components: Callable[[float], dict[str, float]] = field(repr=False)
    _profile: Callable[[float], LossProfile] | None = field(default=None, repr=False)
    tj_range_C: tuple[float, float] | None = None  # range of a table; outside it the loss is clamped
    sources: list[str] = field(default_factory=list)
    _model: et.DeviceLossModel | None = field(default=None, repr=False)  # kept so that the loop sees the caller's own callables

    # -- evaluation
    def losses(self, tj_C: float) -> dict[str, float]:
        """``{"total_W": ...}`` plus ``conduction_W`` / ``switching_W`` / ``extra_W`` when the model separates them."""
        out = {k: float(v) for k, v in self._components(tj_C).items()}
        if out["total_W"] < 0 or not math.isfinite(out["total_W"]):
            raise ValueError(f"loss model returned {out['total_W']!r} W at {tj_C} degC")
        return out

    def mean_W(self, tj_C: float) -> float:
        return self.losses(tj_C)["total_W"]

    def profile(self, tj_C: float) -> LossProfile | None:
        return self._profile(tj_C) if self._profile is not None else None

    @property
    def has_profile(self) -> bool:
        return self._profile is not None

    def as_model(self, name: str) -> et.DeviceLossModel:
        """The loss as the callables the electrothermal loop iterates on."""
        if self._model is not None:
            return replace(self._model, name=name)
        def part(key: str) -> et.LossFunction:
            return lambda tj_C: self.losses(tj_C).get(key, 0.0)

        def remainder(tj_C: float) -> float:
            row = self.losses(tj_C)
            return row["total_W"] - row.get("switching_W", 0.0) - row.get("extra_W", 0.0)

        return et.DeviceLossModel(name=name, conduction=remainder, switching=part("switching_W"),
                                  extra_W=self.losses(DEFAULT_TJ_INITIAL_C).get("extra_W", 0.0),
                                  description=self.description, sources=list(self.sources))

    # -- factories
    @classmethod
    def constant(cls, power_W: float, description: str = "constant loss") -> "DeviceLoss":
        power_W = float(power_W)
        return cls(description, False, lambda tj_C: {"total_W": power_W})

    @classmethod
    def function(cls, loss_W: et.LossFunction, description: str = "loss as a function of junction temperature") -> "DeviceLoss":
        """``loss_W(tj_C)`` in W, junction temperature in degrees Celsius."""
        return cls(description, True, lambda tj_C: {"total_W": loss_W(tj_C)})

    @classmethod
    def table(cls, points: Sequence[Sequence[float]], description: str = "loss table over junction temperature") -> "DeviceLoss":
        """``[(tj_C, loss_W), ...]``, linear in between, clamped outside (reported as a warning when it happens)."""
        table = _sorted_table(points, "loss table")
        return cls(description, len(table) > 1,
                   lambda tj_C: {"total_W": _interpolate(table, tj_C, lambda a, b, x: a + (b - a) * x)},
                   tj_range_C=(table[0][0], table[-1][0]))

    @classmethod
    def from_model(cls, model: et.DeviceLossModel) -> "DeviceLoss":
        """An :class:`aipe_thermal.electrothermal.DeviceLossModel` (conduction and switching callables)."""
        return cls(model.description or "DeviceLossModel", True, model.losses, sources=list(model.sources), _model=model)

    @classmethod
    def components(cls, conduction_W: et.LossFunction, switching_W: et.LossFunction,
                   profile: Callable[[float], LossProfile] | None = None, description: str = "conduction + switching",
                   sources: Sequence[str] = ()) -> "DeviceLoss":
        def rows(tj_C: float) -> dict[str, float]:
            cond, sw = float(conduction_W(tj_C)), float(switching_W(tj_C))
            return {"conduction_W": cond, "switching_W": sw, "total_W": cond + sw}

        return cls(description, True, rows, profile, sources=list(sources))

    @classmethod
    def from_profile(cls, profile: LossProfile, description: str = "loss profile over the repetition period") -> "DeviceLoss":
        return cls(description, False, lambda tj_C: {"total_W": profile.mean_W}, lambda tj_C: profile)

    @classmethod
    def profile_function(cls, profile: Callable[[float], LossProfile],
                         description: str = "loss profile as a function of junction temperature") -> "DeviceLoss":
        return cls(description, True, lambda tj_C: {"total_W": profile(tj_C).mean_W}, profile)

    @classmethod
    def profile_table(cls, period_s: float, points: Sequence[Sequence[Any]], edges_s: Sequence[float] | None = None,
                      description: str = "loss profile table over junction temperature") -> "DeviceLoss":
        """``[(tj_C, [W per window]), ...]``; each window is interpolated linearly in junction temperature."""
        table = _sorted_table([(tj, tuple(float(p) for p in powers)) for tj, powers in points], "loss profile table")
        if len({len(powers) for _, powers in table}) != 1:
            raise ValueError("every row of a loss profile table needs the same number of windows")
        edges = tuple(edges_s) if edges_s is not None else None

        def profile(tj_C: float) -> LossProfile:
            powers = _interpolate(table, tj_C, lambda a, b, x: tuple(p + (q - p) * x for p, q in zip(a, b)))
            return LossProfile(period_s, powers, edges)

        return cls(description, len(table) > 1, lambda tj_C: {"total_W": profile(tj_C).mean_W}, profile,
                   tj_range_C=(table[0][0], table[-1][0]))

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "DeviceLoss":
        """JSON form: exactly one of ``power_W``, ``power_W_at_tj``, ``profile``, ``profile_at_tj`` (see AGENTS.md)."""
        given = [k for k in ("power_W", "power_W_at_tj", "profile", "profile_at_tj") if d.get(k) is not None]
        if len(given) != 1:
            raise ValueError(f"a loss needs exactly one of power_W, power_W_at_tj, profile, profile_at_tj; got {given or 'none'}")
        note = str(d.get("description", "")) or None
        kwargs = {"description": note} if note else {}
        if given[0] == "power_W":
            return cls.constant(d["power_W"], **kwargs)
        if given[0] == "power_W_at_tj":
            return cls.table([(_row_tj_C(row), row["power_W"]) for row in d["power_W_at_tj"]], **kwargs)
        if given[0] == "profile":
            p = d["profile"]
            return cls.from_profile(LossProfile(float(p["period_s"]), tuple(p["power_W"]), p.get("edges_s")), **kwargs)
        p = d["profile_at_tj"]
        return cls.profile_table(float(p["period_s"]), [(_row_tj_C(row), row["power_W"]) for row in p["rows"]],
                                 p.get("edges_s"), **kwargs)


def _row_tj_C(row: Mapping[str, Any]) -> float:
    return temperature_C_from_mapping(row, "tj")


# ------------------------------------------------------------------- positions


@dataclass
class SwitchPosition:
    """One switch position: ``n_parallel`` equal devices mounted on the sink ``sink``.

    ``loss`` is the loss of ONE device. A loss model that works on the whole position (the
    AIPE-Core stress belongs to the position) divides by ``n_parallel`` before handing over;
    :func:`aipe_thermal.stress.device_loss_from_stress` does that. Resistances in K/W per device.
    """

    id: str
    sink: str
    loss: DeviceLoss
    r_jc: float
    r_cs: float = 0.0
    footprint_area_m2: float | None = None  # contact area of one device; needed for a cooling option, unused for a fixed sink
    n_parallel: int = 1
    tj_max_C: float | None = None
    tj_design_C: float | None = None
    zth_jc: net.FosterNetwork | net.CauerNetwork | None = None  # junction-to-case impedance of one device, for the ripple
    r_spread: float = 0.0  # base spreading resistance of one device; used with a fixed sink only
    note: str = ""

    def __post_init__(self) -> None:
        if self.n_parallel < 1 or int(self.n_parallel) != self.n_parallel:
            raise ValueError(f"{self.id}: n_parallel must be a positive integer")
        if self.r_jc < 0 or self.r_cs < 0 or self.r_spread < 0:
            raise ValueError(f"{self.id}: thermal resistances must be non-negative (K/W)")
        if self.tj_max_C is not None:
            self.tj_max_C = validate_temperature_C(self.tj_max_C, "tj_max_C")
        if self.tj_design_C is not None:
            self.tj_design_C = validate_temperature_C(self.tj_design_C, "tj_design_C")

    @property
    def device_names(self) -> list[str]:
        if self.n_parallel == 1:
            return [self.id]
        return [f"{self.id}/{k + 1}" for k in range(self.n_parallel)]

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "SwitchPosition":
        zth = net.DeviceThermalPath.from_dict({"name": "z", "power_W": 0.0, "r_jc": 0.0, "zth_jc": d["zth_jc"]}).zth_jc if d.get("zth_jc") else None
        area = d.get("footprint_area_m2")
        return cls(id=str(d["id"]), sink=str(d["sink"]), loss=DeviceLoss.from_dict(d["loss"]), r_jc=float(d["r_jc"]),
                   r_cs=float(d.get("r_cs", 0.0)), footprint_area_m2=float(area) if area is not None else None,
                   n_parallel=int(d.get("n_parallel", 1)), tj_max_C=temperature_C_from_mapping(d, "tj_max", required=False),
                   tj_design_C=temperature_C_from_mapping(d, "tj_design", required=False), zth_jc=zth,
                   r_spread=float(d.get("r_spread", 0.0)), note=str(d.get("note", "")))


@dataclass
class HeatLoad:
    """Another heat source on a sink (a magnetic component, a capacitor bank, a busbar): a fixed power in W."""

    id: str
    sink: str
    power_W: float
    footprint_area_m2: float | None = None

    def __post_init__(self) -> None:
        if self.power_W < 0:
            raise ValueError(f"{self.id}: power must be non-negative (W)")

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "HeatLoad":
        area = d.get("footprint_area_m2")
        return cls(str(d["id"]), str(d["sink"]), float(d["power_W"]), float(area) if area is not None else None)


def cooling_from_dict(d: Mapping[str, Any]) -> Any:
    """A cooling option (``kind`` natural / forced / liquid) or a fixed sink (``kind: fixed`` with ``r_sa`` in K/W)."""
    if d.get("kind") == "fixed":
        ambient = temperature_C_from_mapping(d, "t_ambient", required=False)
        return net.SharedHeatSink(float(d["r_sa"]), ambient if ambient is not None else 0.0, str(d.get("name", "fixed-sink")),
                                  note="" if ambient is not None else _AMBIENT_FROM_EVALUATION)
    return option_from_dict(dict(d))


# ---------------------------------------------------------------------- ripple


def foster_equivalent(zth: net.FosterNetwork | net.CauerNetwork) -> list[tuple[float, float]]:
    """``[(R_i, tau_i), ...]`` of the driving-point impedance; exact for both ladder forms.

    A Cauer ladder is converted through the eigenvalues of its symmetrised conductance
    matrix, which is the partial-fraction expansion of the junction impedance.
    """
    if isinstance(zth, net.FosterNetwork):
        return [(s.resistance, s.time_constant) for s in zth.stages]
    r, c = np.asarray(zth.resistances, float), np.asarray(zth.capacitances, float)
    n = len(r)
    g = 1.0 / r
    conductance = np.zeros((n, n))
    for i in range(n):
        conductance[i, i] = g[i] + (g[i - 1] if i > 0 else 0.0)
        if i + 1 < n:
            conductance[i, i + 1] = conductance[i + 1, i] = -g[i]
    scale = 1.0 / np.sqrt(c)
    eigenvalues, vectors = np.linalg.eigh(conductance * scale[:, None] * scale[None, :])
    return [(float(vectors[0, k] ** 2 / (c[0] * eigenvalues[k])), float(1.0 / eigenvalues[k])) for k in range(n)]


def periodic_rise(stages: Sequence[tuple[float, float]], profile: LossProfile, samples_per_window: int = 8) -> dict[str, Any]:
    """Periodic steady-state temperature rise (K) across ``stages`` for a repeating loss profile.

    Each first-order stage is solved exactly: the state at the start of the period is the
    fixed point of one pass. Returns the samples in time order with their mean, maximum and minimum.
    """
    if samples_per_window < 1:
        raise ValueError("samples_per_window must be at least 1")
    steps = [(duration / samples_per_window, power) for power, duration in zip(profile.power_W, profile.durations_s)
             for _ in range(samples_per_window)]
    total = np.zeros(len(steps) + 1)
    for resistance, tau in stages:
        if resistance <= 0:
            continue
        decays = [math.exp(-dt / tau) for dt, _ in steps]
        state, product = 0.0, 1.0
        for (dt, power), a in zip(steps, decays):
            state = state * a + resistance * power * (1.0 - a)
            product *= a
        state = state / (1.0 - product) if product < 1.0 else resistance * profile.mean_W
        trace = [state]
        for (dt, power), a in zip(steps, decays):
            state = state * a + resistance * power * (1.0 - a)
            trace.append(state)
        total += np.asarray(trace)
    times = np.concatenate(([0.0], np.cumsum([dt for dt, _ in steps])))
    # time-weighted mean of the piecewise-exponential trace equals R_static * mean power exactly; use that identity
    mean = sum(r for r, _ in stages if r > 0) * profile.mean_W
    return {"time_s": times.tolist(), "rise_K": total.tolist(), "mean_K": float(mean),
            "max_K": float(total.max()), "min_K": float(total.min())}


def _ripple(position: SwitchPosition, tj_mean_C: float, samples_per_window: int, keep_trace: bool) -> dict[str, Any]:
    profile = position.loss.profile(tj_mean_C)
    if profile is None:
        return {"computed": False, "reason": "the loss has no profile over the repetition period: a constant loss gives no ripple in this model"}
    base = {"profile_period_s": profile.period_s, "profile_windows": len(profile.power_W),
            "loss_mean_W": profile.mean_W, "loss_peak_W": profile.peak_W}
    if position.zth_jc is None:
        return {"computed": False, **base,
                "reason": "no junction-to-case thermal impedance (zth_jc) was given: the ripple cannot be computed; with the "
                          "static r_jc alone the peak junction rise would follow the instantaneous loss, an upper bound of "
                          f"{position.r_jc * (profile.peak_W - profile.mean_W):.3f} K above the mean"}
    stages = foster_equivalent(position.zth_jc)
    rise = periodic_rise(stages, profile, samples_per_window)
    r_static = sum(r for r, _ in stages)
    out = {"computed": True, **base, "frequency_Hz": 1.0 / profile.period_s,
           "tj_mean_C": tj_mean_C, "tj_peak_C": tj_mean_C + rise["max_K"] - rise["mean_K"],
           "tj_min_C": tj_mean_C + rise["min_K"] - rise["mean_K"], "ripple_peak_to_peak_K": rise["max_K"] - rise["min_K"],
           "peak_above_mean_K": rise["max_K"] - rise["mean_K"], "zth_jc_static_K_per_W": r_static,
           "margin_to_tj_max_at_peak_K": (position.tj_max_C - (tj_mean_C + rise["max_K"] - rise["mean_K"])) if position.tj_max_C is not None else None,
           "margin_to_tj_design_at_peak_K": (position.tj_design_C - (tj_mean_C + rise["max_K"] - rise["mean_K"])) if position.tj_design_C is not None else None,
           "warnings": []}
    if position.r_jc > 0 and abs(r_static - position.r_jc) > 0.02 * position.r_jc:
        out["warnings"].append(f"zth_jc sums to {r_static:.4g} K/W but r_jc is {position.r_jc:.4g} K/W: the mean uses r_jc, the ripple shape uses zth_jc")
    if keep_trace:
        out["trace"] = {"time_s": rise["time_s"], "tj_C": [tj_mean_C + x - rise["mean_K"] for x in rise["rise_K"]]}
    return out


# ------------------------------------------------------------------ evaluation


def _fixed_sink_result(sink: net.SharedHeatSink, devices: Sequence[CoolingDevice], spreads: Mapping[str, float],
                       electrothermal: bool, settings: et.ElectrothermalSettings | None) -> dict[str, Any]:
    paths = [net.DeviceThermalPath(d.name, d.power_W, d.r_jc, d.r_cs, spreads.get(d.name, 0.0), d.tj_max_C, d.tj_design_C) for d in devices]
    network = net.solve_steady_state(paths, sink)
    summary = None
    if electrothermal and all(d.loss_model is not None for d in devices):
        result = et.iterate([d.loss_model for d in devices], net.make_network_solver(paths, sink),
                            {r["name"]: r["t_j_C"] for r in network["devices"]}, settings)
        if result.converged:
            network = net.solve_steady_state(paths, sink, {n: v["total_W"] for n, v in result.losses_W.items()})
        summary = {"converged": result.converged, "iterations": result.iterations, "reason": result.reason,
                   "tj_C": result.tj_C, "losses_W": result.losses_W, "total_loss_W": result.total_loss_W}
    p_tot = network["total_power_W"]
    hottest_rise = max(r["t_base_local_C"] for r in network["devices"]) - sink.t_ambient_C
    return {"option_name": sink.name, "kind": "fixed", "fluid_inlet_C": sink.t_ambient_C, "total_power_W": p_tot,
            "r_sink_to_fluid": sink.r_sa, "r_hottest_total": hottest_rise / p_tot if p_tot > 0 else sink.r_sa,
            "t_sink_C": network["t_sink_C"], "tj_max_C": network["t_j_max_C"], "hottest_device": network["hottest_device"],
            "devices": network["devices"], "mass_kg": None, "volume_m3": None, "auxiliary_power_W": None, "pressure_drop_Pa": None,
            "volumetric_flow": None, "electrothermal": summary, "validity": [], "warnings": [],
            "all_within_design_limit": network["all_within_design_limit"],
            "all_within_absolute_limit": network["all_within_absolute_limit"]}


def _cooling_devices(members: Sequence[SwitchPosition], loads: Sequence[HeatLoad], electrothermal: bool,
                     tj_initial_C: float | None, option_name: str | None) -> tuple[list[CoolingDevice], dict[str, SwitchPosition], dict[str, float]]:
    """One ``CoolingDevice`` per paralleled device and per heat load of a sink (``option_name`` None: fixed sink, no footprints needed)."""
    dependent = electrothermal and any(p.loss.temperature_dependent for p in members)
    devices: list[CoolingDevice] = []
    owner: dict[str, SwitchPosition] = {}
    spreads: dict[str, float] = {}
    for p in members:
        if option_name is not None and p.footprint_area_m2 is None:
            raise ValueError(f"{p.id}: footprint_area_m2 is needed to place the device on cooling option {option_name!r}")
        tj0 = tj_initial_C if tj_initial_C is not None else (p.tj_design_C if p.tj_design_C is not None else DEFAULT_TJ_INITIAL_C)
        for name in p.device_names:
            devices.append(CoolingDevice(name, p.loss.mean_W(tj0), p.r_jc, p.r_cs, p.footprint_area_m2 or 1.0, p.tj_max_C, p.tj_design_C,
                                         p.loss.as_model(name) if dependent else None, note=p.note))
            owner[name], spreads[name] = p, p.r_spread
    for h in loads:
        if option_name is not None and h.footprint_area_m2 is None:
            raise ValueError(f"{h.id}: footprint_area_m2 is needed to place the heat load on cooling option {option_name!r}")
        devices.append(CoolingDevice(h.id, h.power_W, 0.0, 0.0, h.footprint_area_m2 or 1.0, None, None,
                                     DeviceLoss.constant(h.power_W, "heat load").as_model(h.id) if dependent else None, note="heat load"))
    return devices, owner, spreads


def cooling_devices(positions: Sequence[SwitchPosition], heat_loads: Sequence[HeatLoad] = (), electrothermal: bool = True,
                    tj_initial_C: float | None = None) -> list[CoolingDevice]:
    """The positions of ONE sink as the ``CoolingDevice`` list that :mod:`aipe_thermal.cooling` and
    :mod:`aipe_thermal.screening` take (``compare_cooling_options``, ``StageATask``)."""
    if len({p.sink for p in positions}) > 1:
        raise ValueError("cooling_devices takes the positions of one sink")
    return _cooling_devices(positions, heat_loads, electrothermal, tj_initial_C, "a cooling option")[0]


def evaluate_system(positions: Sequence[SwitchPosition], cooling: Mapping[str, Any], t_ambient_C: float,
                    heat_loads: Sequence[HeatLoad] = (), electrothermal: bool = True,
                    et_settings: et.ElectrothermalSettings | None = None, tj_initial_C: float | None = None,
                    samples_per_window: int = 8, keep_traces: bool = False) -> dict[str, Any]:
    """Junction, case and sink temperatures of every device, sink by sink.

    ``cooling`` maps each sink id used by a position to a cooling option of
    :mod:`aipe_thermal.cooling` or to a :class:`aipe_thermal.network.SharedHeatSink`.
    ``tj_initial_C`` is the junction temperature at which temperature-dependent losses are
    first evaluated (default: the position's ``tj_design_C``, else 125 degC); the electrothermal
    loop starts from the temperatures that follow from those losses.
    """
    t_ambient_C = validate_ambient_C(t_ambient_C, "t_ambient_C")
    positions = list(positions)
    if not positions:
        raise ValueError("at least one switch position is required")
    ids = [p.id for p in positions] + [h.id for h in heat_loads]
    if len(set(ids)) != len(ids):
        raise ValueError("position and heat-load ids must be unique")
    sink_ids = list(dict.fromkeys(p.sink for p in positions))
    for item in list(positions) + list(heat_loads):
        if item.sink not in cooling:
            raise ValueError(f"{item.id} is mounted on sink {item.sink!r}, which has no entry in cooling ({sorted(cooling)})")
        if item.sink not in sink_ids:
            raise ValueError(f"heat load {item.id} is on sink {item.sink!r}, which carries no switch position")
    sinks_out: dict[str, Any] = {}
    for sink_id in sink_ids:
        option = cooling[sink_id]
        fixed = isinstance(option, net.SharedHeatSink)
        members = [p for p in positions if p.sink == sink_id]
        loads = [h for h in heat_loads if h.sink == sink_id]
        devices, owner, spreads = _cooling_devices(members, loads, electrothermal, tj_initial_C, None if fixed else option.name)
        if fixed:
            sink = replace(option, t_ambient_C=t_ambient_C) if option.note == _AMBIENT_FROM_EVALUATION else option
            raw = _fixed_sink_result(sink, devices, spreads, electrothermal, et_settings)
            report = {"inside_stated_ranges": None, "assessed": False,
                      "statements": ["fixed sink-to-ambient resistance given by the caller: no correlation was evaluated"],
                      "out_of_range": [], "notes": []}
        else:
            raw = evaluate_option(option, devices, t_ambient_C, electrothermal, et_settings).to_dict()
            report = validity_report(raw["validity"], raw["warnings"])
        rows, tj_peak_max = [], None
        for row in raw["devices"]:
            p = owner.get(row["name"])
            entry = dict(row)
            if p is None:
                entry.update({"position": None, "kind": "heat_load"})
            else:
                tj = row["t_j_C"]
                entry.update({"position": p.id, "kind": "switch", "n_parallel": p.n_parallel, "losses_W": p.loss.losses(tj),
                              "loss_description": p.loss.description,
                              "ripple": _ripple(p, tj, samples_per_window, keep_traces)})
                if p.loss.tj_range_C and not (p.loss.tj_range_C[0] - 1e-9 <= tj <= p.loss.tj_range_C[1] + 1e-9):
                    report["notes"].append(f"{row['name']}: junction temperature {tj:.1f} degC is outside the loss table "
                                           f"({p.loss.tj_range_C[0]:g} to {p.loss.tj_range_C[1]:g} degC); the loss was clamped")
                peak = entry["ripple"].get("tj_peak_C", tj)
                tj_peak_max = peak if tj_peak_max is None else max(tj_peak_max, peak)
            rows.append(entry)
        et_summary = raw["electrothermal"]
        if et_summary is None:
            et_summary = {"performed": False, "reason": "no loss on this sink depends on junction temperature" if electrothermal
                          else "disabled by the caller"}
        else:
            et_summary = {"performed": True, **{k: v for k, v in et_summary.items() if k != "history"}}
        sinks_out[sink_id] = {
            "cooling": raw["option_name"], "kind": raw["kind"], "fluid_inlet_C": raw["fluid_inlet_C"],
            "total_power_W": raw["total_power_W"], "t_sink_C": raw["t_sink_C"], "tj_max_mean_C": raw["tj_max_C"],
            "tj_max_peak_C": tj_peak_max, "hottest_device": raw["hottest_device"],
            "all_within_design_limit": raw["all_within_design_limit"], "all_within_absolute_limit": raw["all_within_absolute_limit"],
            "all_within_design_limit_at_peak": all(r.get("ripple", {}).get("margin_to_tj_design_at_peak_K") is None
                                                   or r["ripple"]["margin_to_tj_design_at_peak_K"] >= 0 for r in rows) and raw["all_within_design_limit"],
            "all_within_absolute_limit_at_peak": all(r.get("ripple", {}).get("margin_to_tj_max_at_peak_K") is None
                                                     or r["ripple"]["margin_to_tj_max_at_peak_K"] >= 0 for r in rows) and raw["all_within_absolute_limit"],
            "devices": rows, "electrothermal": et_summary, "validity": report,
            "optimiser_outputs": optimiser_outputs(raw["kind"], raw["r_hottest_total"], raw["r_sink_to_fluid"], raw["volume_m3"],
                                                   raw["mass_kg"], raw["pressure_drop_Pa"], raw["auxiliary_power_W"], raw["volumetric_flow"]),
        }
    all_rows = [r for s in sinks_out.values() for r in s["devices"] if r["kind"] == "switch"]
    hottest = max(all_rows, key=lambda r: r["ripple"].get("tj_peak_C", r["t_j_C"]))
    converged = all(s["electrothermal"].get("converged", True) for s in sinks_out.values())
    return {"schema": SCHEMA, "t_ambient_C": t_ambient_C,
            "units": {"temperature": "degC (absolute), K (differences)", "power": "W", "thermal_resistance": "K/W",
                      "volume": "m^3", "mass": "kg", "pressure": "Pa", "flow": "m^3/s", "time": "s"},
            "sinks": sinks_out,
            "summary": {"total_loss_W": sum(s["total_power_W"] for s in sinks_out.values()),
                        "tj_max_mean_C": max(s["tj_max_mean_C"] for s in sinks_out.values()),
                        "tj_max_peak_C": hottest["ripple"].get("tj_peak_C", hottest["t_j_C"]), "hottest_device": hottest["name"],
                        "electrothermal_converged": converged,
                        "all_within_design_limit": all(s["all_within_design_limit_at_peak"] for s in sinks_out.values()),
                        "all_within_absolute_limit": all(s["all_within_absolute_limit_at_peak"] for s in sinks_out.values()),
                        "inside_stated_validity_ranges": _all_inside([s["validity"]["inside_stated_ranges"] for s in sinks_out.values()]),
                        "auxiliary_power_W": _sum_known([s["optimiser_outputs"]["fan_or_pump_power_W"] for s in sinks_out.values()])},
            "assumptions": ["Steady-state shared-sink network per sink: T_sink = T_fluid + sum(P) R_sink; each device adds "
                            "P (R_spread + R_cs + R_jc).", *RIPPLE_ASSUMPTIONS],
            "disclaimer": "Analytical screening estimates with the validity statements recorded per sink; not CFD, FEM or measured results."}


def _all_inside(flags: Sequence[bool | None]) -> bool | None:
    if any(f is False for f in flags):
        return False
    return None if any(f is None for f in flags) else True


def _sum_known(values: Sequence[float | None]) -> float | None:
    known = [v for v in values if v is not None]
    return sum(known) if len(known) == len(values) else None


# ------------------------------------------------------------- operating sets


@dataclass
class OperatingCase:
    """One operating point of the design: the same positions with the losses of that point."""

    id: str
    positions: Sequence[SwitchPosition]
    role: str = "rated"
    weight: float | None = None  # share of time or energy; None: sizing only
    heat_loads: Sequence[HeatLoad] = ()
    t_ambient_C: float | None = None  # overrides the set's ambient for this member


def evaluate_system_set(cases: Sequence[OperatingCase], cooling: Mapping[str, Any], t_ambient_C: float,
                        weight_basis: str | None = None, **kwargs: Any) -> dict[str, Any]:
    """Evaluate every operating case on the same cooling; size on the worst, score on the weighted mean.

    The sizing member is the one with the highest junction temperature (peak, where a ripple
    was computed). Weighted means use the members that carry a weight, normalised to 1.
    """
    cases = list(cases)
    if not cases or len({c.id for c in cases}) != len(cases):
        raise ValueError("at least one operating case with a unique id is required")
    results = {c.id: evaluate_system(c.positions, cooling, c.t_ambient_C if c.t_ambient_C is not None else t_ambient_C,
                                     c.heat_loads, **kwargs) for c in cases}
    worst = max(cases, key=lambda c: results[c.id]["summary"]["tj_max_peak_C"])
    weighted = [c for c in cases if c.weight]
    total_weight = sum(c.weight for c in weighted)
    means: dict[str, Any] | None = None
    if total_weight > 0:
        def mean(value: Callable[[dict[str, Any]], float | None]) -> float | None:
            values = [value(results[c.id]) for c in weighted]
            return None if any(v is None for v in values) else sum(c.weight * v for c, v in zip(weighted, values)) / total_weight

        junctions: dict[str, float] = {}
        for name in [r["name"] for s in results[weighted[0].id]["sinks"].values() for r in s["devices"]]:
            value = mean(lambda res, n=name: next((r["t_j_C"] for s in res["sinks"].values() for r in s["devices"] if r["name"] == n), None))
            if value is not None:
                junctions[name] = value
        means = {"members": [c.id for c in weighted], "normalised_weights": {c.id: c.weight / total_weight for c in weighted},
                 "total_loss_W": mean(lambda res: res["summary"]["total_loss_W"]),
                 "auxiliary_power_W": mean(lambda res: res["summary"]["auxiliary_power_W"]),
                 "tj_mean_C_by_device": junctions,
                 "note": "weighted means matter for energy and lifetime; limits are checked on the sizing member, never on a mean"}
    summary = results[worst.id]["summary"]
    return {"schema": SET_SCHEMA, "weight_basis": weight_basis,
            "members": [{"id": c.id, "role": c.role, "weight": c.weight, "result": results[c.id]} for c in cases],
            "sizing": {"member": worst.id, "role": worst.role, "criterion": "highest junction temperature (peak where a ripple was computed)",
                       "tj_max_peak_C": summary["tj_max_peak_C"], "tj_max_mean_C": summary["tj_max_mean_C"],
                       "hottest_device": summary["hottest_device"], "all_within_design_limit": summary["all_within_design_limit"],
                       "all_within_absolute_limit": summary["all_within_absolute_limit"],
                       "tj_max_peak_C_by_member": {c.id: results[c.id]["summary"]["tj_max_peak_C"] for c in cases}},
            "weighted_mean": means if means is not None else {"members": [], "note": "no member carries a weight: nothing to average"},
            "all_members_within_design_limit": all(r["summary"]["all_within_design_limit"] for r in results.values()),
            "all_members_within_absolute_limit": all(r["summary"]["all_within_absolute_limit"] for r in results.values())}


# ----------------------------------------------------------------- JSON entry


def evaluate_from_dict(spec: Mapping[str, Any], keep_traces: bool = False) -> dict[str, Any]:
    """Run :func:`evaluate_system` (``positions``) or :func:`evaluate_system_set` (``members``) from the JSON layout in AGENTS.md."""
    cooling = {str(k): cooling_from_dict(v) for k, v in spec["cooling"].items()}
    t_ambient_C = temperature_C_from_mapping(spec, "t_ambient")
    kwargs: dict[str, Any] = {"electrothermal": bool(spec.get("electrothermal", True)), "keep_traces": keep_traces,
                              "samples_per_window": int(spec.get("samples_per_window", 8))}
    if spec.get("tj_initial_C") is not None or spec.get("tj_initial_K") is not None:
        kwargs["tj_initial_C"] = temperature_C_from_mapping(spec, "tj_initial")
    if ("members" in spec) == ("positions" in spec):
        raise ValueError("give exactly one of 'positions' (one operating point) or 'members' (a set of operating points)")
    if "positions" in spec:
        return evaluate_system([SwitchPosition.from_dict(p) for p in spec["positions"]], cooling, t_ambient_C,
                               [HeatLoad.from_dict(h) for h in spec.get("heat_loads", [])], **kwargs)
    cases = [OperatingCase(str(m["id"]), [SwitchPosition.from_dict(p) for p in m["positions"]], str(m.get("role", "other")),
                           float(m["weight"]) if m.get("weight") is not None else None,
                           [HeatLoad.from_dict(h) for h in m.get("heat_loads", [])],
                           temperature_C_from_mapping(m, "t_ambient", required=False)) for m in spec["members"]]
    return evaluate_system_set(cases, cooling, t_ambient_C, spec.get("weight_basis"), **kwargs)


__all__ = ["SCHEMA", "SET_SCHEMA", "LossProfile", "DeviceLoss", "SwitchPosition", "HeatLoad", "OperatingCase", "cooling_from_dict",
           "cooling_devices", "foster_equivalent", "periodic_rise", "evaluate_system", "evaluate_system_set", "evaluate_from_dict"]
