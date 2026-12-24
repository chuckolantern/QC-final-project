import numpy as np
from scipy.integrate import solve_ivp
from qc_clock.experiments.e10 import E10Config, bloch, scipy_master
from qc_clock.experiments.e11 import (
    E11Config, correlation_correction, connected_correlations, mf_rhs,
    quantum_local_derivative, _initial_local, integrate_mf_period,
)


def _random_rho(seed=11):
    rng=np.random.default_rng(seed);a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    rho=a@a.conj().T;return rho/np.trace(rho)


def test_exact_local_dynamics_split_into_meanfield_and_all_correlations():
    rho=_random_rho(9);cfg=E11Config(j_h=.007,gamma_liver_h=0,pulse_p=0)
    exact=quantum_local_derivative(rho,cfg,light_rate=0,include_diss=False)
    product=np.r_[bloch(rho,0),bloch(rho,1)]
    mf=mf_rhs(0,product,cfg,light_on=False)
    correction=correlation_correction(rho,cfg.j_h)
    np.testing.assert_allclose(exact,mf+correction,atol=2e-12,rtol=2e-12)


def test_zero_coupling_bloch_ode_matches_independent_quantum_master_equation():
    ec=E11Config(j_h=0,pulse_p=.15,gamma_liver_h=.02,output_step_h=.5)
    y0=_initial_local(.7,-.4)
    t,mf=integrate_mf_period(y0,ec,output_step=.5)
    qc=E10Config(j_h=0,pulse_p=.15,gamma_liver_h=.02,dt_h=.025,output_step_h=.5)
    tq,rhos=scipy_master(qc,days=1,scn_phase=.7,liver_phase=-.4,dt_eval=.5)
    qb=np.asarray([[bloch(r,0),bloch(r,1)] for r in rhos]).reshape(len(rhos),6)
    np.testing.assert_allclose(t,tq,atol=1e-12)
    assert np.max(np.abs(mf-qb))<2e-8


def test_local_reset_dissipators_have_matched_bloch_signs():
    rho=_random_rho(17);cfg=E11Config(j_h=0,pulse_p=.2,gamma_liver_h=.03)
    exact=quantum_local_derivative(rho,cfg,light_rate=-np.log1p(-cfg.pulse_p)/cfg.pulse_width_h,include_diss=True)
    local=np.r_[bloch(rho,0),bloch(rho,1)]
    mf=mf_rhs(0.,local,cfg,light_on=True)
    np.testing.assert_allclose(exact,mf,atol=3e-12,rtol=3e-12)


def test_correlation_connected_definition_and_zero_coupling_limit():
    rho=_random_rho(4);c=connected_correlations(rho)
    assert c.shape==(3,3) and np.isfinite(c).all()
    assert np.linalg.norm(correlation_correction(rho,0.))==0


def test_mf_bloch_vectors_stay_inside_bloch_ball_under_local_cptp_terms():
    cfg=E11Config(j_h=.005,pulse_p=.25,gamma_liver_h=.02)
    _,b=integrate_mf_period(_initial_local(np.pi/3,-np.pi/4),cfg,output_step=.1)
    norms=np.linalg.norm(b.reshape(-1,3),axis=1)
    assert norms.max()<=1+2e-7
    assert norms.min()>=0


def test_stuart_landau_radial_equation_matches_logistic_solution():
    mu=.05;r0=.2;t=np.linspace(0,100,501)
    sol=solve_ivp(lambda t,r:[mu*(1-r[0]**2)*r[0]],(0,100),[r0],t_eval=t,method='DOP853',rtol=1e-12,atol=1e-14)
    exact=1/np.sqrt(1+(1/r0**2-1)*np.exp(-2*mu*t))
    assert np.max(abs(sol.y[0]-exact))<2e-10
