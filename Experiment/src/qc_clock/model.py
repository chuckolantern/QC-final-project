"""Explicit mapping: plan q1 (SCN) = Qiskit 0; plan q2 (liver) = 1.

Qiskit matrices use |q_liver q_scn>, so SCN Y is IY, not YI.
"""

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import SparsePauliOp
from .config import InitialState, Model


def hamiltonian(model: Model) -> SparsePauliOp:
    return SparsePauliOp.from_list([
        ("IY", np.pi / model.period_scn_h),
        ("YI", np.pi / model.period_liver_h),
        ("XX", model.j_x_per_h),
        ("ZZ", model.j_z_per_h),
    ])


def preparation(initial: InitialState) -> QuantumCircuit:
    circuit = QuantumCircuit(2)
    for qubit, theta, phi in ((0, initial.scn_theta, initial.scn_phi),
                              (1, initial.liver_theta, initial.liver_phi)):
        circuit.ry(theta, qubit)
        circuit.rz(phi, qubit)
    return circuit


def append_step(circuit: QuantumCircuit, model: Model, dt_h: float, order: int = 2) -> None:
    """One time step of H0 = A (local Y rotations) + B (XX + ZZ coupling).

    order 2: Strang splitting e^{-iA dt/2} e^{-iB dt} e^{-iA dt/2}, global error O(dt^2).
    order 1: Lie-Trotter e^{-iB dt} e^{-iA dt} (A applied first), global error O(dt).
    R_P(theta)=exp(-i theta P/2). XX and ZZ commute with each other, so B is exact.
    """
    local_angle = np.pi * dt_h if order == 2 else 2 * np.pi * dt_h  # omega dt/2 or omega dt
    for qubit, period in ((0, model.period_scn_h), (1, model.period_liver_h)):
        circuit.ry(local_angle / period, qubit)
    circuit.rxx(2 * model.j_x_per_h * dt_h, 0, 1)
    circuit.rzz(2 * model.j_z_per_h * dt_h, 0, 1)
    if order == 2:
        for qubit, period in ((0, model.period_scn_h), (1, model.period_liver_h)):
            circuit.ry(local_angle / period, qubit)
