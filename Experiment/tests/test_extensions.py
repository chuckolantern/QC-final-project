"""Checks for Lindblad channels, analysis metrics and config round trip."""

from dataclasses import replace
import numpy as np
from scipy.linalg import expm
from qc_clock import Config, InitialState, Model, Simulation, simulate
from qc_clock.analysis import (concurrence, entanglement_series, flip_flop_prediction,
                               mean_field, reduced_states)
from qc_clock.config import Dissipation, dump_config, load_config
from qc_clock.dissipation import collapse_operators, liouvillian
from test_baseline import exact_rho


def exact_lindblad(config, time):
    identity, x, y, z = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    m = config.model
    h = (np.pi / m.period_scn_h * np.kron(identity, y) + np.pi / m.period_liver_h * np.kron(y, identity)
         + m.j_x_per_h * np.kron(x, x) + m.j_z_per_h * np.kron(z, z))
    rho0 = exact_rho(config, 0)
    vec = expm(liouvillian(h, collapse_operators(config.dissipation)) * time) @ rho0.reshape(-1, order="F")
    return vec.reshape(4, 4, order="F")


def test_lindblad_reference_and_second_order():
    config = Config(model=Model(j_x_per_h=0.05, j_z_per_h=-0.02),
                    initial=InitialState(0.7, 0.3, 1.2, -0.4),
                    simulation=Simulation(duration_h=10, output_step_h=2, max_step_h=0.5),
                    dissipation=Dissipation(0.03, 0.05, 0.04))
    exact = exact_lindblad(config, 10)
    coarse = simulate(config).density_matrices[-1]
    fine = simulate(replace(config, simulation=replace(config.simulation, max_step_h=0.25))).density_matrices[-1]
    ratio = np.linalg.norm(coarse - exact) / np.linalg.norm(fine - exact)
    assert 3.8 < ratio < 4.2
    assert np.linalg.norm(fine - exact) < 1e-4


def test_zero_rates_reproduce_unitary_model():
    config = Config(simulation=Simulation(duration_h=5, output_step_h=1))
    a = simulate(config)
    b = simulate(replace(config, dissipation=Dissipation(0, 0, 0)))
    np.testing.assert_array_equal(a.density_matrices, b.density_matrices)


def test_collective_dephasing_spares_decoherence_free_subspace():
    # |01>-|10> lies in the zero-eigenvalue subspace of Z1+Z2 and is untouched.
    from qc_clock.dissipation import channel
    from qiskit.quantum_info import DensityMatrix, SuperOp
    psi = np.array([0, 1, -1, 0]) / np.sqrt(2)
    rho = np.outer(psi, psi)
    out = DensityMatrix(rho).evolve(SuperOp(channel(Dissipation(gamma_collective_per_h=1.0), 3.0).to_quantumchannel()))
    np.testing.assert_allclose(out.data, rho, atol=1e-12)


def test_concurrence_and_reduced_states():
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    assert abs(concurrence(np.outer(bell, bell)) - 1) < 1e-12
    assert concurrence(np.eye(4) / 4) == 0
    product = np.kron([1, 0], [np.cos(0.3), np.sin(0.3)])  # liver |0>, SCN rotated
    scn, liver = reduced_states(np.outer(product, product))
    np.testing.assert_allclose(liver, np.diag([1, 0]), atol=1e-14)
    assert abs(scn[0, 1] - np.cos(0.3) * np.sin(0.3)) < 1e-14


def test_mean_field_exact_without_coupling():
    config = Config(model=Model(j_x_per_h=0, j_z_per_h=0), initial=InitialState(0.4, 0.2, 1.1, -0.7),
                    simulation=Simulation(duration_h=30, output_step_h=1, max_step_h=0.5))
    result = simulate(config)
    np.testing.assert_allclose(mean_field(config, result.times_h), result.bloch, atol=1e-9)
    series = entanglement_series(result.density_matrices)
    assert series["concurrence"].max() < 1e-7


def test_flip_flop_matches_two_level_formula():
    config = Config(model=Model(j_x_per_h=0.01, j_z_per_h=0.01),
                    initial=InitialState(np.pi / 2, np.pi / 2, np.pi / 2, -np.pi / 2),
                    simulation=Simulation(duration_h=200, output_step_h=0.5, max_step_h=0.1))
    result = simulate(config)
    transfer = (1 - result.bloch[:, 0, 1]) / 2
    prediction = flip_flop_prediction(config)
    assert abs(transfer.max() - prediction["max_transfer"]) < 1e-3
    assert abs(result.times_h[transfer.argmax()] - prediction["first_max_transfer_h"]) < 1.0


def test_config_round_trip(tmp_path):
    config = Config(dissipation=Dissipation(0.01, 0.02, 0.03), initial=InitialState(scn_phi=np.pi / 2))
    path = tmp_path / "c.toml"
    path.write_text(dump_config(config), encoding="utf-8")
    assert load_config(path) == config


def test_lie_trotter_is_first_order():
    for diss in (Dissipation(), Dissipation(gamma_phi_per_h=0.05)):
        config = Config(model=Model(j_x_per_h=0.05, j_z_per_h=-0.02), initial=InitialState(0.7, 0.3, 1.2, -0.4),
                        simulation=Simulation(duration_h=10, output_step_h=2, max_step_h=0.2, trotter_order=1),
                        dissipation=diss)
        exact = exact_lindblad(config, 10)
        coarse = simulate(config).density_matrices[-1]
        fine = simulate(replace(config, simulation=replace(config.simulation, max_step_h=0.1))).density_matrices[-1]
        ratio = np.linalg.norm(coarse - exact) / np.linalg.norm(fine - exact)
        assert 1.85 < ratio < 2.15


def test_invalid_trotter_order():
    import pytest
    with pytest.raises(ValueError):
        Config(simulation=Simulation(trotter_order=3))
