"""Per-step dissipation channels (Lindblad, split off after each Strang step).

SCN (Qiskit qubit 0): "restore" towards its own free-running state.
    rho -> (1 - p) rho + p |psi_ref(t)><psi_ref(t)| (x) Tr_SCN rho,
    p = 1 - exp(-kappa dt).
    psi_ref(t) = RY(w1 t) RZ(phi0) RY(theta0) |0>: the SCN state the circuit
    would have with no light and no coupling. This is the Lindblad equation
    with jump operators sqrt(kappa) |psi_ref><0| and sqrt(kappa) |psi_ref><1|
    integrated over one step. It models the SCN's internal mechanism that we
    do not simulate (neurons, gene feedback loops, energy supply) as an
    environment that keeps pulling the SCN back to its own rhythm with
    period T1. Implemented as: with probability p, reset the qubit and
    prepare psi_ref(t) with gates.

Liver (Qiskit qubit 1): relaxation towards +Y, the state that the free
    rotation about Y leaves unchanged, i.e. "no rhythm".
    Jump operator sqrt(gamma) |+i><-i|. Implemented as Aer amplitude damping
    in the Y basis: Sdg, H, amplitude_damping(p), H, S with
    p = 1 - exp(-gamma dt) (mapping verified against expm of the Lindblad
    superoperator). Left alone, the liver loses its rhythm; only the
    coupling to the SCN can keep it oscillating.
"""

from dataclasses import dataclass
import math
from qiskit import QuantumCircuit
from qiskit_aer.noise import QuantumError, amplitude_damping_error
from ..config import InitialState, Model


@dataclass(frozen=True)
class Dissipation:
    scn_restore_per_h: float = 0.0  # kappa
    liver_relax_per_h: float = 0.0  # gamma

    @property
    def active(self) -> bool:
        return self.scn_restore_per_h > 0 or self.liver_relax_per_h > 0


def scn_reference_angle(model: Model, t_h: float) -> float:
    """RY angle of the free-running SCN after t hours."""
    return 2 * math.pi * t_h / model.period_scn_h


def restore_error(p: float, initial: InitialState, model: Model, t_h: float) -> QuantumError:
    """With probability p: reset, then prepare psi_ref(t)."""
    keep = QuantumCircuit(1)
    keep.id(0)
    renew = QuantumCircuit(1)
    renew.reset(0)
    renew.ry(initial.scn_theta, 0)
    renew.rz(initial.scn_phi, 0)
    renew.ry(scn_reference_angle(model, t_h), 0)
    return QuantumError([(keep, 1 - p), (renew, p)])


def append_dissipation(circuit: QuantumCircuit, dissipation: Dissipation, initial: InitialState,
                       model: Model, dt_h: float, t_h: float) -> None:
    """Channels for one step ending at time t_h."""
    if dissipation.scn_restore_per_h > 0:
        p = 1 - math.exp(-dissipation.scn_restore_per_h * dt_h)
        circuit.append(restore_error(p, initial, model, t_h).to_instruction(), [0])
    if dissipation.liver_relax_per_h > 0:
        p = 1 - math.exp(-dissipation.liver_relax_per_h * dt_h)
        circuit.sdg(1)
        circuit.h(1)
        circuit.append(amplitude_damping_error(p).to_instruction(), [1])
        circuit.h(1)
        circuit.s(1)
