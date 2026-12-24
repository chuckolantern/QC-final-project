import numpy as np
from qiskit.quantum_info import Choi, DensityMatrix, Kraus

from qc_clock.experiments.e10 import (
    E10Config, bloch, fixed_point_from_map, floquet_map, liver_ground_ket,
    partial_replacement, qiskit_single_kick, replacement_kraus, scipy_master,
    simulate_qiskit, target_ket,
)


def test_replacement_kraus_completeness_cp_and_limits():
    target=np.outer(target_ket(0.3),target_ket(0.3).conj())
    for p in (0.,.2,1.):
        ks=replacement_kraus(p,.3)
        assert np.linalg.norm(sum(k.conj().T@k for k in ks)-np.eye(2))<1e-12
        assert np.linalg.eigvalsh(Choi(Kraus(ks)).data).min()>-1e-12
        rho=np.array([[.7,.1j],[-.1j,.3]],complex)
        out=sum(k@rho@k.conj().T for k in ks)
        assert abs(np.trace(out)-1)<1e-12
        if p==0:assert np.allclose(out,rho)
        if p==1:assert np.allclose(out,target)


def test_partial_replacement_preserves_other_subsystem_and_composes():
    bell=np.array([1,0,0,1],complex)/np.sqrt(2);rho=np.outer(bell,bell.conj())
    target=np.outer(target_ket(0),target_ket(0).conj())
    out=partial_replacement(rho,1,target,0)
    assert np.allclose(out,np.kron(np.eye(2)/2,target))
    assert np.allclose(np.trace(out.reshape(2,2,2,2),axis1=1,axis2=3),np.eye(2)/2)
    p1,p2=.2,.3;composed=partial_replacement(partial_replacement(rho,p1,target,0),p2,target,0)
    assert np.allclose(composed,partial_replacement(rho,1-(1-p1)*(1-p2),target,0))
    out_l=partial_replacement(rho,1,np.outer(liver_ground_ket(),liver_ground_ket().conj()),1)
    assert np.allclose(out_l,np.kron(np.outer(liver_ground_ket(),liver_ground_ket().conj()),np.eye(2)/2))


def test_qiskit_prc_matches_exact_partial_replacement_map():
    for p in (.01,.05,.15):
        for phi in (0.,np.pi/4,np.pi/2,np.pi):
            _,r=qiskit_single_kick(phi,p)
            w0=np.exp(1j*phi);w=float(r[2])+1j*float(r[0])
            exact=(1-p)*w0+p
            assert abs(w-exact)<1e-12
            assert abs(np.angle(w/w0)-np.angle((1-p)+p*np.exp(-1j*phi)))<1e-12


def test_liver_target_is_negative_y_and_floquet_is_physical():
    ket=liver_ground_ket();rho=np.outer(ket,ket.conj())
    assert np.allclose(np.trace(rho@np.array([[0,-1j],[1j,0]])),-1)
    cfg=E10Config(pulse_p=.15,j_h=.005,gamma_liver_h=.02)
    F,_,_=floquet_map(cfg);vals,fix,info=fixed_point_from_map(F)
    tracevec=np.eye(4).reshape(-1,order='F').conj()
    assert np.linalg.norm(tracevec@F-tracevec)<1e-9
    assert info['unique_attractor']
    assert info['physical_fixed_point']
    assert np.linalg.eigvalsh(fix).min()>-1e-9
    assert info['fixed_residual']<1e-8
    assert abs(np.trace(fix)-1)<1e-10


def test_qiskit_finite_pulse_agrees_with_scipy_master_and_refines():
    errors=[]
    for dt in (.1,.05):
        cfg=E10Config(pulse_p=.15,j_h=.005,gamma_liver_h=.02,dt_h=dt)
        tq,rq,_=simulate_qiskit(cfg,days=1,scn_phase=.4,liver_phase=-.6,output_step_h=1.)
        ts,rs=scipy_master(cfg,days=1,scn_phase=.4,liver_phase=-.6,dt_eval=1.)
        errors.append(np.linalg.norm(rq[-1]-rs[-1]))
        assert np.max(abs(np.trace(rq,axis1=1,axis2=2)-1))<1e-9
        assert min(np.linalg.eigvalsh(x).min() for x in rq)>-1e-9
    assert errors[1]<errors[0]

