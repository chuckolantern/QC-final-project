"""Schedule-driven circuits: baseline equivalence, exact reference, convergence, parsing."""

import numpy as np
import pytest
from scipy.linalg import expm
from qc_clock import Config, Model, Simulation, simulate
from qc_clock.physics.schedule import build_schedule_circuit, daylight, parse_schedule
from qc_clock.sim.simulator import run_density_circuit

I2 = np.eye(2)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1]).astype(complex)


def schedule(days, drive=None):
    return parse_schedule({"format": "qc-clock-schedule", "version": 1, "name": "test",
                           "drive": drive or {}, "days": days})


def run(config, sched):
    circuit, times, steps, mids, drives = build_schedule_circuit(config, sched)
    return run_density_circuit(circuit, times, steps, config.simulation.seed), mids, drives


def hamiltonian(model, b_scn, b_liver):
    # Qiskit little-endian: kron(liver, scn)
    w1, w2 = 2 * np.pi / model.period_scn_h, 2 * np.pi / model.period_liver_h
    return (np.kron(I2, w1 / 2 * Y + b_scn / 2 * X) + np.kron(w2 / 2 * Y + b_liver / 2 * X, I2)
            + model.j_x_per_h * np.kron(X, X) + model.j_z_per_h * np.kron(Z, Z))


def test_undriven_schedule_reproduces_baseline():
    config = Config(simulation=Simulation(duration_h=24, output_step_h=0.1, max_step_h=0.05))
    driven, _, drives = run(config, schedule([{"light": "dark"}]))
    np.testing.assert_allclose(drives, 0)
    np.testing.assert_allclose(driven.density_matrices, simulate(config).density_matrices, atol=1e-10)


def test_constant_meal_drive_matches_exact_and_leaves_scn_alone():
    model = Model(j_x_per_h=0, j_z_per_h=0)
    config = Config(model=model, simulation=Simulation(output_step_h=1, max_step_h=0.25))
    sched = schedule([{"light": "dark", "events": [
        {"type": "meal", "start_h": 0, "duration_h": 24, "amp_per_h": 0.3}]}])
    result, _, _ = run(config, sched)
    psi = expm(-1j * hamiltonian(model, 0, 0.3) * 24) @ np.eye(4)[:, 0]
    np.testing.assert_allclose(result.density_matrices[-1], np.outer(psi, psi.conj()), atol=1e-10)
    angle = 2 * np.pi * result.times_h / model.period_scn_h
    np.testing.assert_allclose(result.bloch[:, 0, 2], np.cos(angle), atol=1e-10)


def test_driven_coupled_second_order():
    model = Model(j_x_per_h=0.05, j_z_per_h=-0.03)
    sched = schedule([{"light": "day", "events": [{"type": "late_light", "start_h": 20, "duration_h": 2}]}],
                     {"g_light_per_h": 0.3, "a_late_light_per_h": 0.4})
    reference = np.eye(4)[:, 0].astype(complex)
    fine = 0.005
    for k in range(round(24 / fine)):
        reference = expm(-1j * hamiltonian(model, *sched.drives((k + 0.5) * fine)) * fine) @ reference
    exact = np.outer(reference, reference.conj())
    errors = []
    for dt in (0.1, 0.05):
        config = Config(model=model, simulation=Simulation(output_step_h=dt, max_step_h=dt))
        errors.append(np.linalg.norm(run(config, sched)[0].density_matrices[-1] - exact))
    assert 3.0 < errors[0] / errors[1] < 5.0
    assert errors[1] < 1e-3


def test_drives_daylight_shift_and_events():
    sched = schedule([{"light": "day", "repeat": 2},
                      {"light": "day", "shift_h": 6, "events": [{"type": "meal", "start_h": 23, "duration_h": 1}]}],
                     {"g_light_per_h": 0.2, "a_meal_per_h": 0.7})
    assert len(sched.days) == 3 and sched.duration_h == 72
    assert sched.drives(13) == pytest.approx((0.2, 0))
    assert sched.drives(48 + 19) == pytest.approx((0.2, 0))      # shifted peak at 19:00
    assert sched.drives(48 + 23.5) == pytest.approx((0.2 * daylight(48 + 17.5), 0.7))
    assert daylight(3) == 0 and daylight(7) == 0


@pytest.mark.parametrize("days, message", [
    ([{"light": "dusk"}], "light"),
    ([{"events": [{"type": "coffee", "start_h": 1, "duration_h": 1}]}], "type"),
    ([{"events": [{"type": "meal", "start_h": 23, "duration_h": 2}]}], "start"),
    ([{"repeat": 0}], "repeat"),
    ([{"colour": "red"}], "Unknown"),
])
def test_invalid_schedules(days, message):
    with pytest.raises(ValueError, match=message):
        schedule(days)


def test_event_off_grid_is_rejected():
    sched = schedule([{"events": [{"type": "meal", "start_h": 1.03, "duration_h": 1}]}])
    with pytest.raises(ValueError, match="multiples"):
        build_schedule_circuit(Config(), sched)
