"""Dissipation channels: zero rates, exact Lindblad reference, SCN restore, parsing."""

import numpy as np
import pytest
from scipy.linalg import expm
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix, partial_trace, random_density_matrix
from qiskit_aer import AerSimulator
from qc_clock import Config, InitialState, Model, Simulation
from qc_clock.physics.dissipation import restore_error
from qc_clock.physics.schedule import build_schedule_circuit, parse_schedule
from qc_clock.sim.simulator import run_density_circuit

I2 = np.eye(2)
Y = np.array([[0, -1j], [1j, 0]])


def schedule(days, dissipation=None, drive=None):
    data = {"format": "qc-clock-schedule", "version": 1, "name": "test",
            "drive": drive or {}, "days": days}
    if dissipation is not None:
        data["dissipation"] = dissipation
    return parse_schedule(data)


def run(config, sched):
    circuit, times, steps, _, _ = build_schedule_circuit(config, sched)
    return run_density_circuit(circuit, times, steps, config.simulation.seed)


def lindblad_superop(H, jumps):
    """Column-stacking vec: vec(A rho B) = kron(B.T, A) vec(rho)."""
    n = H.shape[0]
    eye = np.eye(n)
    L = -1j * (np.kron(eye, H) - np.kron(H.T, eye))
    for J in jumps:
        JdJ = J.conj().T @ J
        L += np.kron(J.conj(), J) - 0.5 * np.kron(eye, JdJ) - 0.5 * np.kron(JdJ.T, eye)
    return L


def test_zero_rates_add_no_operations():
    config = Config(simulation=Simulation(output_step_h=1, max_step_h=0.5))
    days = [{"light": "day"}]
    plain, *_ = build_schedule_circuit(config, schedule(days))
    zero, *_ = build_schedule_circuit(config, schedule(days, {"scn_restore_per_h": 0, "liver_relax_per_h": 0}))
    assert plain == zero


def test_liver_relaxation_matches_exact_lindblad():
    # J = 0, no drive: the liver alone, H = (w2/2) Y, jump sqrt(gamma)|+i><-i|.
    model = Model(j_x_per_h=0, j_z_per_h=0)
    gamma = 0.07
    initial = InitialState(liver_theta=1.1, liver_phi=0.4)
    config = Config(model=model, initial=initial, simulation=Simulation(output_step_h=1, max_step_h=0.25))
    result = run(config, schedule([{"light": "dark"}], {"liver_relax_per_h": gamma}))
    plus_i = np.array([1, 1j]) / np.sqrt(2)
    minus_i = np.array([1, -1j]) / np.sqrt(2)
    jump = np.sqrt(gamma) * np.outer(plus_i, minus_i.conj())
    H = np.pi / model.period_liver_h * Y
    rho0 = partial_trace(DensityMatrix(result.density_matrices[0]), [0]).data
    rho24 = (expm(lindblad_superop(H, [jump]) * 24) @ rho0.reshape(-1, order="F")).reshape(2, 2, order="F")
    final = partial_trace(DensityMatrix(result.density_matrices[-1]), [0]).data
    np.testing.assert_allclose(final, rho24, atol=1e-10)
    # It relaxes towards +Y: the rhythm (X, Z) shrinks, Y grows.
    assert result.bloch[-1, 1, 1] > result.bloch[0, 1, 1]


def test_restore_channel_formula_on_two_qubits():
    rho = random_density_matrix(4, seed=7)
    model, initial = Model(), InitialState(scn_theta=0.6, scn_phi=-0.3)
    p, t = 0.3, 5.0
    circuit = QuantumCircuit(2)
    circuit.set_density_matrix(rho)
    circuit.append(restore_error(p, initial, model, t).to_instruction(), [0])
    circuit.save_density_matrix()
    out = AerSimulator(method="density_matrix").run(circuit).result().data(0)["density_matrix"]
    ref = QuantumCircuit(1)
    ref.ry(initial.scn_theta, 0)
    ref.rz(initial.scn_phi, 0)
    ref.ry(2 * np.pi * t / model.period_scn_h, 0)
    psi = DensityMatrix(ref).data
    liver = partial_trace(rho, [0]).data
    expected = (1 - p) * rho.data + p * np.kron(liver, psi)
    np.testing.assert_allclose(np.asarray(out), expected, atol=1e-12)


def test_free_scn_is_a_fixed_point_of_restore():
    # No light, no coupling: the SCN already is psi_ref(t), so restore changes nothing.
    model = Model(j_x_per_h=0, j_z_per_h=0)
    initial = InitialState(scn_theta=0.5)
    config = Config(model=model, initial=initial, simulation=Simulation(output_step_h=1, max_step_h=0.25))
    sched = [{"light": "dark", "repeat": 2}]
    plain = run(config, schedule(sched))
    restored = run(config, schedule(sched, {"scn_restore_per_h": 0.2}))
    np.testing.assert_allclose(restored.bloch[:, 0], plain.bloch[:, 0], atol=1e-10)


def test_restore_pulls_lit_scn_back_to_reference():
    model = Model(j_x_per_h=0, j_z_per_h=0)
    config = Config(model=model, simulation=Simulation(output_step_h=1, max_step_h=0.25))
    days = [{"light": "day", "repeat": 3}]
    drive = {"g_light_per_h": 0.3}
    angle = 2 * np.pi * np.arange(0, 73) / model.period_scn_h
    reference = np.stack([np.sin(angle), 0 * angle, np.cos(angle)], axis=1)

    def distance(result):
        return np.linalg.norm(result.bloch[:, 0] - reference, axis=1)[-24:].max()

    free = distance(run(config, schedule(days, drive=drive)))
    held = distance(run(config, schedule(days, {"scn_restore_per_h": 0.2}, drive)))
    assert held < 0.5 * free


@pytest.mark.parametrize("bad", [{"scn_restore_per_h": -0.1}, {"liver_relax_per_h": "x"}, {"other": 1}])
def test_invalid_dissipation_rejected(bad):
    with pytest.raises(ValueError):
        schedule([{"light": "dark"}], bad)
