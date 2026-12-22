"""Validated configuration; unknown TOML keys are rejected by dataclasses."""

from dataclasses import asdict, dataclass, field
from pathlib import Path
import math
import tomllib


@dataclass(frozen=True)
class Model:
    period_scn_h: float = 24.5
    period_liver_h: float = 25.2
    j_x_per_h: float = 0.01
    j_z_per_h: float = 0.01


@dataclass(frozen=True)
class InitialState:
    scn_theta: float = 0.0
    scn_phi: float = 0.0
    liver_theta: float = 0.0
    liver_phi: float = 0.0


@dataclass(frozen=True)
class Simulation:
    duration_h: float = 48.0
    output_step_h: float = 0.1
    max_step_h: float = 0.05
    seed: int = 2026
    trotter_order: int = 2  # 2 = Strang (default, original behaviour), 1 = Lie-Trotter (for E4)


@dataclass(frozen=True)
class Dissipation:
    """Lindblad rates in 1/h (plan eq. 7). All zero = unitary model A.

    gamma_minus_per_h:      L_{i,-} = sqrt(g) |0><1|_i on each qubit
    gamma_phi_per_h:        L_{i,phi} = sqrt(g/2) Z_i on each qubit (local)
    gamma_collective_per_h: L_c = sqrt(g/2) (Z_1 + Z_2) (common environment)
    """
    gamma_minus_per_h: float = 0.0
    gamma_phi_per_h: float = 0.0
    gamma_collective_per_h: float = 0.0

    @property
    def active(self) -> bool:
        return any(value > 0 for value in asdict(self).values())


@dataclass(frozen=True)
class Config:
    model: Model = field(default_factory=Model)
    initial: InitialState = field(default_factory=InitialState)
    simulation: Simulation = field(default_factory=Simulation)
    dissipation: Dissipation = field(default_factory=Dissipation)

    def __post_init__(self):
        for group in (self.model, self.initial, self.simulation, self.dissipation):
            for name, value in asdict(group).items():
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                    raise ValueError(f"{name} must be a finite number")
        for name in ("period_scn_h", "period_liver_h"):
            if getattr(self.model, name) <= 0:
                raise ValueError(f"{name} must be positive")
        for name in ("duration_h", "output_step_h", "max_step_h"):
            if getattr(self.simulation, name) <= 0:
                raise ValueError(f"{name} must be positive")
        for name, value in asdict(self.dissipation).items():
            if value < 0:
                raise ValueError(f"{name} must be nonnegative")
        if self.simulation.trotter_order not in (1, 2) or isinstance(self.simulation.trotter_order, bool):
            raise ValueError("trotter_order must be 1 (Lie-Trotter) or 2 (Strang)")
        if not isinstance(self.simulation.seed, int) or self.simulation.seed < 0:
            raise ValueError("seed must be a nonnegative integer")


SECTIONS = {"model": Model, "initial": InitialState, "simulation": Simulation, "dissipation": Dissipation}


def load_config(path: str | Path) -> Config:
    with Path(path).open("rb") as stream:
        data = tomllib.load(stream)
    extra = data.keys() - SECTIONS.keys()
    if extra:
        raise ValueError(f"Unknown config sections: {sorted(extra)}")
    return Config(**{name: cls(**data.get(name, {})) for name, cls in SECTIONS.items()})


def dump_config(config: Config) -> str:
    """TOML text that load_config reads back to an identical Config."""
    lines = []
    for name in SECTIONS:
        lines.append(f"[{name}]")
        for key, value in asdict(getattr(config, name)).items():
            lines.append(f"{key} = {value!r}")
        lines.append("")
    return "\n".join(lines)
