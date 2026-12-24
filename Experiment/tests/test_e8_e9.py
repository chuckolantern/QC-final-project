import numpy as np

from qc_clock.config import Dissipation
from qc_clock.experiments.e8e9 import classical_pulse_response, qcfg, quantum_phase, scipy_reference, simulate_protocol


def test_x_pulse_bloch_rotation_first_order_is_out_of_plane():
    # Initial phase pi/4, pulse rotation alpha around X.
    phase = np.pi / 4
    alpha = 0.04
    r0 = np.array([np.sin(phase), 0.0, np.cos(phase)])
    rx = np.array([r0[0], -r0[2] * np.sin(alpha), r0[2] * np.cos(alpha)])
    dphase = np.angle(np.exp(1j * (np.arctan2(rx[0], rx[2]) - phase)))
    assert abs(rx[1]) > 0.02
    assert abs(dphase - (np.sin(phase)*np.cos(phase)*alpha**2/2)) < 2e-5
    assert abs(np.linalg.norm(rx)-1) < 1e-14
    assert abs(np.hypot(rx[0],rx[2])-1) < 5e-4


def test_driven_qiskit_matches_time_dependent_reference():
    config=qcfg(period1=24.5,period2=24.5,j=0,theta1=.7,duration=1.,output=.25,dt=.025)
    drive=lambda t:.3 if .25<=t<.5 else 0.0
    result=simulate_protocol(config,drive)
    exact=scipy_reference(config,drive,t_eval=result.times_h,breaks=(.25,.5))
    assert np.linalg.norm(result.density_matrices[-1]-exact[-1]) < 2e-5
    assert result.trace_error.max()<1e-9
    assert result.min_eigenvalue.min()>-1e-9


def test_restoration_channel_matches_master_equation_in_short_step_limit():
    config=qcfg(period1=24.5,period2=25.2,j=0,theta1=.7,duration=1.,output=.5,dt=.025)
    drive=lambda t:.2 if .25<=t<.5 else 0.0
    result=simulate_protocol(config,drive,restore_kappa=.05)
    exact=scipy_reference(config,drive,restore_kappa=.05,t_eval=result.times_h,breaks=(.25,.5))
    assert np.linalg.norm(result.density_matrices[-1]-exact[-1]) < 3e-4
    assert result.trace_error.max()<1e-9
    assert result.min_eigenvalue.min()>-1e-9


def test_classical_phase_response_uses_positive_for_advance_convention():
    theta=np.pi/4
    response=classical_pulse_response(24.5,theta,.1,.01,"phase")
    expected=.01*.1*np.sin(theta)
    assert response>0
    assert abs(response-expected)<2e-5

