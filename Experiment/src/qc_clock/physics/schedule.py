"""Day-by-day drive schedules (daylight, late-night light, meals) -> Qiskit circuit.

A schedule JSON file is written by the HTML schedule editor (Report/guide) or
by hand; see schedules/*.json. Each day block lasts 24 h and can repeat.

Physics. The local term on qubit i is (w_i/2) Y_i + (b_i(t)/2) X_i, where
  b_1(t) = g_L * l(t) + A_L * (late-night light pulses)   (SCN, qubit 0)
  b_2(t) = A_F * (meal pulses)                            (liver, qubit 1)
and l(t) is the 07:00-19:00 sin^2 daylight profile, shifted by the day's
shift_h. A half step of the local term is exactly
  R(theta, phi),  theta = sqrt(w^2 + b^2) dt / 2,  phi = atan2(w, b),
with Qiskit's R(theta, phi) = exp(-i theta (cos phi X + sin phi Y) / 2).
With b = 0 this is RY(w dt / 2), so an undriven schedule reproduces the
H0 baseline circuit of model.append_step. Drives are sampled at the step
midpoint; every event edge must sit on the step grid, so the midpoint rule
never straddles a jump.
"""

from dataclasses import dataclass
import json
import math
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit
from ..config import Config, Model
from .dissipation import Dissipation, append_dissipation
from .model import preparation

FORMAT = "qc-clock-schedule"
VERSION = 1
EVENT_TARGET = {"late_light": 0, "meal": 1}  # event type -> Qiskit qubit
LIGHT_KINDS = ("day", "dark")


@dataclass(frozen=True)
class Drive:
    g_light_per_h: float = 0.1       # daylight strength g_L on the SCN
    a_late_light_per_h: float = 0.5  # default late-night light pulse A_L
    a_meal_per_h: float = 0.5        # default meal pulse A_F


@dataclass(frozen=True)
class Event:
    type: str
    start_h: float
    duration_h: float
    amp_per_h: float | None = None


@dataclass(frozen=True)
class Day:
    light: str = "day"
    shift_h: float = 0.0
    events: tuple[Event, ...] = ()


@dataclass(frozen=True)
class Schedule:
    name: str
    drive: Drive
    days: tuple[Day, ...]  # expanded: one entry per 24 h
    dissipation: Dissipation = Dissipation()  # optional; zero = unitary

    @property
    def duration_h(self) -> float:
        return 24.0 * len(self.days)

    def drives(self, t: float) -> tuple[float, float]:
        """(b_scn, b_liver) in 1/h at absolute time t (hours)."""
        index = min(int(t // 24), len(self.days) - 1)
        day = self.days[index]
        hour = t - 24.0 * index
        b = [0.0, 0.0]
        if day.light == "day":
            b[0] += self.drive.g_light_per_h * daylight(t - day.shift_h)
        for event in day.events:
            if event.start_h <= hour < event.start_h + event.duration_h:
                default = (self.drive.a_late_light_per_h if event.type == "late_light"
                           else self.drive.a_meal_per_h)
                b[EVENT_TARGET[event.type]] += default if event.amp_per_h is None else event.amp_per_h
        return b[0], b[1]


def daylight(t: float) -> float:
    """Plan's l0(t): sin^2(pi (h - 7) / 12) for 07:00 <= h < 19:00, else 0."""
    hour = t % 24.0
    return math.sin(math.pi * (hour - 7.0) / 12.0) ** 2 if 7.0 <= hour < 19.0 else 0.0


def _number(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def _keys(data: dict, allowed: set, where: str):
    if not isinstance(data, dict):
        raise ValueError(f"{where} must be an object")
    extra = data.keys() - allowed
    if extra:
        raise ValueError(f"Unknown keys in {where}: {sorted(extra)}")


def parse_schedule(data: dict) -> Schedule:
    _keys(data, {"format", "version", "name", "drive", "days", "dissipation"}, "schedule")
    if data.get("format") != FORMAT or data.get("version") != VERSION:
        raise ValueError(f"Expected format '{FORMAT}' version {VERSION}")
    raw_drive = data.get("drive", {})
    _keys(raw_drive, set(Drive.__dataclass_fields__), "drive")
    drive = Drive(**{k: _number(v, k) for k, v in raw_drive.items()})
    blocks = data.get("days")
    if not isinstance(blocks, list) or not blocks:
        raise ValueError("days must be a non-empty list")
    days = []
    for n, block in enumerate(blocks):
        where = f"days[{n}]"
        _keys(block, {"light", "shift_h", "repeat", "events"}, where)
        light = block.get("light", "day")
        if light not in LIGHT_KINDS:
            raise ValueError(f"{where}.light must be one of {LIGHT_KINDS}")
        repeat = block.get("repeat", 1)
        if isinstance(repeat, bool) or not isinstance(repeat, int) or repeat < 1:
            raise ValueError(f"{where}.repeat must be a positive integer")
        events = []
        for m, raw in enumerate(block.get("events", [])):
            ew = f"{where}.events[{m}]"
            _keys(raw, {"type", "start_h", "duration_h", "amp_per_h"}, ew)
            if raw.get("type") not in EVENT_TARGET:
                raise ValueError(f"{ew}.type must be one of {sorted(EVENT_TARGET)}")
            start = _number(raw.get("start_h"), f"{ew}.start_h")
            duration = _number(raw.get("duration_h"), f"{ew}.duration_h")
            if not (0 <= start < 24 and duration > 0 and start + duration <= 24 + 1e-9):
                raise ValueError(f"{ew} must satisfy 0 <= start < 24, duration > 0, start + duration <= 24")
            amp = raw.get("amp_per_h")
            events.append(Event(raw["type"], start, duration, None if amp is None else _number(amp, f"{ew}.amp_per_h")))
        day = Day(light, _number(block.get("shift_h", 0.0), f"{where}.shift_h"), tuple(events))
        days.extend([day] * repeat)
    raw_diss = data.get("dissipation", {})
    _keys(raw_diss, set(Dissipation.__dataclass_fields__), "dissipation")
    rates = {k: _number(v, k) for k, v in raw_diss.items()}
    if any(v < 0 for v in rates.values()):
        raise ValueError("dissipation rates must be >= 0")
    return Schedule(str(data.get("name", "")), drive, tuple(days), Dissipation(**rates))


def load_schedule(path: str | Path) -> Schedule:
    with Path(path).open(encoding="utf-8") as stream:
        return parse_schedule(json.load(stream))


def append_driven_step(circuit: QuantumCircuit, model: Model, dt_h: float,
                       b_scn: float, b_liver: float) -> None:
    """Strang step: local half (R gates) -> RXX -> RZZ -> local half."""
    local = ((0, 2 * math.pi / model.period_scn_h, b_scn),
             (1, 2 * math.pi / model.period_liver_h, b_liver))

    def half():
        for qubit, omega, b in local:
            circuit.r(math.hypot(omega, b) * dt_h / 2, math.atan2(omega, b), qubit)

    half()
    circuit.rxx(2 * model.j_x_per_h * dt_h, 0, 1)
    circuit.rzz(2 * model.j_z_per_h * dt_h, 0, 1)
    half()


def _on_grid(x: float, dt: float) -> bool:
    ratio = x / dt
    return abs(ratio - round(ratio)) < 1e-9 * max(1.0, abs(ratio))


def build_schedule_circuit(config: Config, schedule: Schedule):
    """Return circuit, output times, step count, step midpoints and the drives used."""
    dt = config.simulation.max_step_h
    out = config.simulation.output_step_h
    if not _on_grid(24.0, dt) or not _on_grid(out, dt):
        raise ValueError("24 h and output_step_h must be integer multiples of max_step_h")
    for d, day in enumerate(schedule.days):
        for event in day.events:
            if not (_on_grid(event.start_h, dt) and _on_grid(event.duration_h, dt)):
                raise ValueError(f"Day {d + 1}: event times must be multiples of max_step_h = {dt} h")
    steps = round(schedule.duration_h / dt)
    every = round(out / dt)
    circuit = preparation(config.initial)
    circuit.save_density_matrix(label="rho_0")
    times, mids, drives = [0.0], [], []
    for k in range(steps):
        mid = (k + 0.5) * dt
        b = schedule.drives(mid)
        append_driven_step(circuit, config.model, dt, *b)
        if schedule.dissipation.active:
            append_dissipation(circuit, schedule.dissipation, config.initial, config.model, dt, (k + 1) * dt)
        mids.append(mid)
        drives.append(b)
        if (k + 1) % every == 0 or k == steps - 1:
            circuit.save_density_matrix(label=f"rho_{len(times)}")
            times.append((k + 1) * dt)
    return circuit, np.array(times), steps, np.array(mids), np.array(drives)
