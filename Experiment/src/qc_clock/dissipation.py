"""Exact Lindblad dissipator channels exp(D dt) as Aer QuantumError instructions.

Matrices use Qiskit little-endian order |q_liver q_scn>: SCN Z is kron(I, Z).
The dissipator alone is integrated exactly; it is combined with the unitary
Strang step symmetrically (D/2, U, D/2), which keeps global O(dt^2) accuracy.
"""

from functools import lru_cache
import numpy as np
from qiskit.quantum_info import Kraus, SuperOp
from qiskit_aer.noise import QuantumError
from scipy.linalg import expm
from .config import Dissipation

I2 = np.eye(2)
Z = np.diag([1.0, -1.0])
LOWER = np.array([[0.0, 1.0], [0.0, 0.0]])  # |0><1|


def collapse_operators(d: Dissipation) -> list[np.ndarray]:
    ops = []
    for local in (lambda a: np.kron(I2, a), lambda a: np.kron(a, I2)):  # SCN, liver
        if d.gamma_minus_per_h > 0:
            ops.append(np.sqrt(d.gamma_minus_per_h) * local(LOWER))
        if d.gamma_phi_per_h > 0:
            ops.append(np.sqrt(d.gamma_phi_per_h / 2) * local(Z))
    if d.gamma_collective_per_h > 0:
        ops.append(np.sqrt(d.gamma_collective_per_h / 2) * (np.kron(I2, Z) + np.kron(Z, I2)))
    return ops


def liouvillian(hamiltonian: np.ndarray | None, ops: list[np.ndarray]) -> np.ndarray:
    """Column-stacking convention, vec(A rho B) = (B^T kron A) vec(rho), as Qiskit SuperOp."""
    dim = 4 if hamiltonian is None else hamiltonian.shape[0]
    eye = np.eye(dim)
    generator = np.zeros((dim * dim, dim * dim), dtype=complex)
    if hamiltonian is not None:
        generator += -1j * (np.kron(eye, hamiltonian) - np.kron(hamiltonian.T, eye))
    for op in ops:
        product = op.conj().T @ op
        generator += np.kron(op.conj(), op) - 0.5 * np.kron(eye, product) - 0.5 * np.kron(product.T, eye)
    return generator


@lru_cache(maxsize=64)
def channel(d: Dissipation, dt_h: float) -> QuantumError:
    superop = expm(liouvillian(None, collapse_operators(d)) * dt_h)
    return QuantumError(Kraus(SuperOp(superop)))
