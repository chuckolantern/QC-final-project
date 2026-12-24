"""E10: fixed-target phase-sensitive dissipative driving of two qubits.

The light channel is a phenomenological local partial replacement map.  Main
quantum results use Qiskit Aer density matrices; SciPy is used independently for
master-equation and Floquet references.
"""
from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import DensityMatrix, Kraus, Pauli, concurrence, partial_trace
from qiskit_aer import AerSimulator


I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)


@dataclass(frozen=True)
class E10Config:
    period_scn_h: float=24.5
    period_liver_h: float=25.2
    drive_period_h: float=24.0
    j_h: float=0.0
    pulse_p: float=0.15
    pulse_width_h: float=0.5
    gamma_liver_h: float=0.02
    target_phase_rad: float=0.0
    dt_h: float=0.1
    output_step_h: float=0.5
    seed: int=2026


def _check_prob(p):
    if not np.isfinite(p) or p<0 or p>1:raise ValueError("p must lie in [0,1]")


def target_ket(phi: float=0.0):
    return np.array([math.cos(phi/2),math.sin(phi/2)],complex)


def liver_ground_ket():
    """|−Y>, the pure state of (I−Y)/2."""
    return np.array([1.,-1j],complex)/math.sqrt(2)


def replacement_kraus(p: float, phi: float=0.0):
    """Local Kraus operators for E_p(rho)=(1-p)rho+p rho_* Tr(rho)."""
    return replacement_kraus_target(p,target_ket(phi))


def replacement_kraus_target(p:float,ket:np.ndarray):
    _check_prob(p);v=np.asarray(ket,complex)
    if v.shape!=(2,) or abs(np.vdot(v,v)-1)>1e-10:raise ValueError('target ket must be normalized')
    return [math.sqrt(1-p)*I2, math.sqrt(p)*np.outer(v,[1,0]),
            math.sqrt(p)*np.outer(v,[0,1])]


def append_replacement(circuit: QuantumCircuit, qubit: int, p: float, phi: float=0.0):
    if p<=0:return
    circuit.append(Kraus(replacement_kraus(p,phi)).to_instruction(),[qubit])


def append_replacement_target(circuit:QuantumCircuit,qubit:int,p:float,ket:np.ndarray):
    if p<=0:return
    circuit.append(Kraus(replacement_kraus_target(p,ket)).to_instruction(),[qubit])


def partial_replacement(rho: np.ndarray, p: float, target: np.ndarray, qubit: int):
    """Apply a local replacement map in Qiskit |q1 q0> tensor order."""
    _check_prob(p);a=np.asarray(rho,complex).reshape(2,2,2,2)
    if qubit==0: # replace SCN/q0, keep Liver/q1
        marginal=np.einsum('lsms->lm',a)
        replacement=np.kron(marginal,target)
    elif qubit==1: # replace Liver/q1, keep SCN/q0
        marginal=np.einsum('lslt->st',a)
        replacement=np.kron(target,marginal)
    else:raise ValueError('qubit must be 0 or 1')
    return (1-p)*rho+p*replacement


def bloch(rho: np.ndarray, qubit: int):
    dm=DensityMatrix(rho)
    reduced=partial_trace(dm,[1-qubit])
    vals=np.asarray([reduced.expectation_value(Pauli(s)).real for s in 'XYZ'])
    return vals


def phase_amplitude(r: np.ndarray):
    x,y,z=np.asarray(r)
    amp=float(math.hypot(x,z))
    return (float(math.atan2(x,z)) if amp>1e-12 else float('nan'),amp,float(np.linalg.norm(r)))


def hamiltonian(cfg: E10Config):
    ws=2*np.pi/cfg.period_scn_h;wl=2*np.pi/cfg.period_liver_h
    return .5*ws*np.kron(I2,Y)+.5*wl*np.kron(Y,I2)+cfg.j_h*(np.kron(X,X)+np.kron(Z,Z))


def _global_jumps(k_scn: float, gamma_liver: float, target_phase: float):
    out=[]
    if k_scn>0:
        v=target_ket(target_phase)
        for j in (np.array([1,0]),np.array([0,1])):
            out.append(math.sqrt(k_scn)*np.kron(I2,np.outer(v,j)))
    if gamma_liver>0:
        v=liver_ground_ket()
        for j in (np.array([1,0]),np.array([0,1])):
            out.append(math.sqrt(gamma_liver)*np.kron(np.outer(v,j),I2))
    return out


def liouvillian(H: np.ndarray, jumps):
    """Column-major vec convention: vec_F(A rho B)=(B.T kron A)vec_F(rho)."""
    n=H.shape[0];eye=np.eye(n,dtype=complex)
    L=-1j*(np.kron(eye,H)-np.kron(H.T,eye))
    for op in jumps:
        q=op.conj().T@op
        L+=np.kron(op.conj(),op)-.5*np.kron(eye,q)-.5*np.kron(q.T,eye)
    return L


def floquet_map(cfg: E10Config, p: float|None=None, j_h: float|None=None,
                gamma_liver_h: float|None=None, pulse_width_h: float|None=None):
    """Exact piecewise-constant 24 h superoperator for a finite rectangular pulse."""
    p=cfg.pulse_p if p is None else p;j=cfg.j_h if j_h is None else j_h
    gamma=cfg.gamma_liver_h if gamma_liver_h is None else gamma_liver_h
    width=cfg.pulse_width_h if pulse_width_h is None else pulse_width_h
    if not 0<=width<=cfg.drive_period_h:raise ValueError('invalid pulse width')
    rate=-math.log1p(-p)/width if p>0 and width>0 else 0.0
    local=E10Config(**{**asdict(cfg),'j_h':j,'gamma_liver_h':gamma})
    H=hamiltonian(local)
    on=liouvillian(H,_global_jumps(rate,gamma,cfg.target_phase_rad))
    off=liouvillian(H,_global_jumps(0.,gamma,cfg.target_phase_rad))
    P=expm(on*width);D=expm(off*(cfg.drive_period_h-width))
    return D@P, on, off


def fixed_point_from_map(F: np.ndarray, tol=1e-8):
    vals,vecs=np.linalg.eig(F);idx=int(np.argmin(abs(vals-1)))
    unit=int(np.sum(abs(vals-1)<tol));peripheral=int(np.sum(abs(abs(vals)-1)<tol))
    rho=vecs[:,idx].reshape(4,4,order='F')
    tr=np.trace(rho)
    if abs(tr)>1e-14:rho=rho/tr
    rho=(rho+rho.conj().T)/2
    if abs(np.trace(rho))>1e-14:rho=rho/np.trace(rho)
    err=float(np.linalg.norm(F@rho.reshape(-1,order='F')-rho.reshape(-1,order='F')))
    eigmin=float(np.linalg.eigvalsh(rho).min())
    unique=unit==1 and peripheral==1
    physical=abs(np.trace(rho)-1)<1e-8 and eigmin>-1e-8
    return vals,rho,{'unit_eigenvalue_count':unit,'peripheral_eigenvalue_count':peripheral,
        'unique_attractor':bool(unique),'fixed_residual':err,'fixed_min_eigenvalue':eigmin,
        'physical_fixed_point':bool(physical),'subleading_abs_eigenvalue':float(sorted(abs(vals),reverse=True)[1])}


def periodic_trajectory(rho0, cfg: E10Config, on, off, dt=.1):
    n=int(round(cfg.drive_period_h/dt));nw=int(round(cfg.pulse_width_h/dt))
    eon=expm(on*dt);eoff=expm(off*dt);v=np.asarray(rho0).reshape(-1,order='F')
    states=[];times=np.arange(n)*dt
    for i,t in enumerate(times):
        states.append(v.reshape(4,4,order='F'))
        v=(eon if i<nw else eoff)@v
    return times,np.asarray(states)


def fourier_observables(times, rhos, period_h=24.0):
    omega=2*np.pi/period_h;w=[];amps=[];ys=[]
    for rho in rhos:
        s=bloch(rho,0);l=bloch(rho,1);w.append(s[2]+1j*s[0]);amps.append((math.hypot(s[0],s[2]),math.hypot(l[0],l[2])));ys.append(l[1])
    w=np.asarray(w);amps=np.asarray(amps);weights=np.exp(-1j*omega*times)
    return {'c_scn':complex(np.mean(w*weights)),
        'c_liver':complex(np.mean(np.asarray([bloch(r,1)[2]+1j*bloch(r,1)[0] for r in rhos])*weights)),
        'scn_amp_min':float(amps[:,0].min()),'liver_amp_min':float(amps[:,1].min()),
        'scn_amp_mean':float(amps[:,0].mean()),'liver_amp_mean':float(amps[:,1].mean()),
        'liver_y_mean':float(np.mean(ys)),
        'concurrence_max':float(max(concurrence(DensityMatrix(r)) for r in rhos))}


def _initial_circuit(scn_phase=0.,liver_phase=0.,scn_amp=1.,liver_amp=1.,rho_init=None):
    qc=QuantumCircuit(2)
    if rho_init is not None:
        qc.set_density_matrix(np.asarray(rho_init,complex))
        return qc
    qc.ry(liver_phase,1);qc.ry(scn_phase,0)
    for q,amp in ((0,scn_amp),(1,liver_amp)):
        if not 0<=amp<=1:raise ValueError('initial amplitudes must lie in [0,1]')
        prob=(1-amp)/4
        ks=[math.sqrt(1-3*prob)*I2]+[math.sqrt(prob)*m for m in (X,Y,Z)]
        if prob>0:qc.append(Kraus(ks).to_instruction(),[q])
    return qc


def simulate_qiskit(cfg: E10Config, days=1, scn_phase=0., liver_phase=0.,
                    scn_amp=1., liver_amp=1., rho_init=None,
                    drive_shift_h=0., continuous_restore_kappa=0., output_step_h=None):
    if days<1:raise ValueError('days must be positive')
    duration=days*cfg.drive_period_h;step_out=output_step_h or cfg.output_step_h
    times=np.arange(0,duration+step_out/2,step_out)
    qc=_initial_circuit(scn_phase,liver_phase,scn_amp,liver_amp,rho_init)
    qc.save_density_matrix(label='rho_0')
    ws=2*np.pi/cfg.period_scn_h;wl=2*np.pi/cfg.period_liver_h
    rate=-math.log1p(-cfg.pulse_p)/cfg.pulse_width_h if cfg.pulse_p>0 and cfg.pulse_width_h>0 else 0.
    for oi in range(1,len(times)):
        interval=times[oi]-times[oi-1];count=max(1,int(math.ceil(interval/cfg.dt_h-1e-12)));dt=interval/count
        for k in range(count):
            t=times[oi-1]+k*dt;mid=t+dt/2
            pulse=((mid-drive_shift_h)%cfg.drive_period_h)<cfg.pulse_width_h
            if pulse and rate>0:append_replacement(qc,0,1-math.exp(-rate*dt/2),cfg.target_phase_rad)
            if cfg.gamma_liver_h>0:append_replacement_target(qc,1,1-math.exp(-cfg.gamma_liver_h*dt/2),liver_ground_ket())
            qc.ry(ws*dt/2,0);qc.ry(wl*dt/2,1)
            qc.rxx(2*cfg.j_h*dt,0,1);qc.rzz(2*cfg.j_h*dt,0,1)
            qc.ry(ws*dt/2,0);qc.ry(wl*dt/2,1)
            if cfg.gamma_liver_h>0:append_replacement_target(qc,1,1-math.exp(-cfg.gamma_liver_h*dt/2),liver_ground_ket())
            if pulse and rate>0:append_replacement(qc,0,1-math.exp(-rate*dt/2),cfg.target_phase_rad)
            if continuous_restore_kappa>0:
                from .e8e9 import restore_error
                from ..config import InitialState,Model
                ini=InitialState(scn_theta=scn_phase)
                model=Model(period_scn_h=cfg.period_scn_h,period_liver_h=cfg.period_liver_h,j_x_per_h=cfg.j_h,j_z_per_h=cfg.j_h)
                qc.append(restore_error(1-math.exp(-continuous_restore_kappa*dt),ini,model,t+dt).to_instruction(),[0])
        qc.save_density_matrix(label=f'rho_{oi}')
    backend=AerSimulator(method='density_matrix',device='CPU',max_parallel_threads=1)
    compiled=transpile(qc,backend,optimization_level=0,seed_transpiler=cfg.seed)
    result=backend.run(compiled,shots=1,seed_simulator=cfg.seed).result()
    if not result.success:raise RuntimeError(result.status)
    data=result.data(0);rhos=np.asarray([data[f'rho_{i}'] for i in range(len(times))],complex)
    blochs=np.asarray([[bloch(r,q) for q in (0,1)] for r in rhos])
    return times,rhos,blochs


def scipy_master(cfg: E10Config, days=1, initial_rho=None, scn_phase=0.,liver_phase=0.,
                 scn_amp=1.,liver_amp=1.,continuous_restore_kappa=0.,dt_eval=.1,drive_shift_h=0.):
    """Independent DOP853 full 4x4 master equation with pulse-edge segmentation."""
    if initial_rho is None:
        s=np.array([math.cos(scn_phase/2),math.sin(scn_phase/2)],complex)
        l=np.array([math.cos(liver_phase/2),math.sin(liver_phase/2)],complex)
        ps=np.outer(s,s.conj());pl=np.outer(l,l.conj())
        ps=scn_amp*ps+(1-scn_amp)*I2/2;pl=liver_amp*pl+(1-liver_amp)*I2/2
        rho0=np.kron(pl,ps)
    else:rho0=np.asarray(initial_rho,complex)
    T=days*cfg.drive_period_h;te=np.arange(0,T+dt_eval/2,dt_eval)
    ws=2*np.pi/cfg.period_scn_h;wl=2*np.pi/cfg.period_liver_h
    base=.5*ws*np.kron(I2,Y)+.5*wl*np.kron(Y,I2)+cfg.j_h*(np.kron(X,X)+np.kron(Z,Z))
    edges={0.,T}
    day=0.
    while day<T:
        start=(day+drive_shift_h)%cfg.drive_period_h+day
        if start<T:edges.add(start);edges.add(min(T,start+cfg.pulse_width_h))
        day+=cfg.drive_period_h
    cuts=sorted(edges);state=rho0.reshape(-1,order='F');collected={0.:rho0}
    def jumps(t):
        active=((t-drive_shift_h)%cfg.drive_period_h)<cfg.pulse_width_h
        rate=-math.log1p(-cfg.pulse_p)/cfg.pulse_width_h if active and cfg.pulse_p>0 else 0.
        return _global_jumps(rate,cfg.gamma_liver_h,cfg.target_phase_rad)
    for left,right in zip(cuts[:-1],cuts[1:]):
        ts=te[(te>left+1e-10)&(te<=right+1e-10)]
        if len(ts)==0:ts=np.array([right])
        mid=(left+right)/2;Ls=jumps(mid)
        def rhs(t,v):
            rho=v.reshape(4,4,order='F');dr=-1j*(base@rho-rho@base)
            for op in Ls:
                q=op.conj().T@op;dr+=op@rho@op.conj().T-.5*(q@rho+rho@q)
            if continuous_restore_kappa>0:
                # Nonperiodic historical free-reference comparison.
                from .e8e9 import scipy_reference
                # Its reset Lindblad operators are reproduced here directly.
                phi=scn_phase+ws*t;vref=target_ket(phi);e0=np.array([1,0]);e1=np.array([0,1])
                for j in (e0,e1):
                    op=math.sqrt(continuous_restore_kappa)*np.kron(I2,np.outer(vref,j));q=op.conj().T@op
                    dr+=op@rho@op.conj().T-.5*(q@rho+rho@q)
            return dr.reshape(-1,order='F')
        sol=solve_ivp(rhs,(left,right),state,t_eval=ts,method='DOP853',rtol=2e-10,atol=2e-12)
        for ti,v in zip(sol.t,sol.y.T):collected[float(ti)]=v.reshape(4,4,order='F')
        state=sol.y[:,-1]
    return te,np.asarray([collected[float(t)] for t in te])


def one_period_map_case(cfg: E10Config, output_dir: Path|None=None, min_thresholds=(.1,.2,.3)):
    F,on,off=floquet_map(cfg);vals,rho,quality=fixed_point_from_map(F)
    if output_dir is not None:output_dir.mkdir(parents=True,exist_ok=True)
    row={**asdict(cfg),**quality,'peripheral_eigenvalues':[complex(v) for v in vals if abs(abs(v)-1)<1e-8]}
    if quality['unique_attractor'] and quality['physical_fixed_point']:
        ts,rhos=periodic_trajectory(rho,cfg,on,off,min(.1,cfg.dt_h));obs=fourier_observables(ts,rhos,cfg.drive_period_h)
        row.update({k:v for k,v in obs.items() if k not in ('c_scn','c_liver')})
        row.update({'c_scn_real':obs['c_scn'].real,'c_scn_imag':obs['c_scn'].imag,
                    'c_liver_real':obs['c_liver'].real,'c_liver_imag':obs['c_liver'].imag,
                    'c_scn_abs':abs(obs['c_scn']),'c_scn_phase':np.angle(obs['c_scn']),
                    'c_liver_abs':abs(obs['c_liver']),'c_liver_phase':np.angle(obs['c_liver'])})
        m=obs['liver_y_mean'];den=cfg.gamma_liver_h+1j*(2*np.pi/cfg.drive_period_h-2*np.pi/cfg.period_liver_h)
        cp=(-2j*cfg.j_h*m*obs['c_scn']/den) if abs(den)>1e-14 else complex(np.nan,np.nan)
        row.update({'m_liver_y_mean':m,'c_liver_weak_real':cp.real,'c_liver_weak_imag':cp.imag,
                    'c_liver_weak_abs':abs(cp),'weak_model_rel_error':float(abs(obs['c_liver']-cp)/max(abs(obs['c_liver']),1e-14))})
        for threshold in min_thresholds:row[f'valid_minamp_gt_{threshold:g}']=bool(obs['liver_amp_min']>threshold)
        for threshold in min_thresholds:
            row[f'entrainment_candidate_minamp_gt_{threshold:g}']=bool(quality['unique_attractor'] and quality['physical_fixed_point']
                and cfg.j_h>0 and obs['liver_amp_min']>threshold)
        row['SCN_fourier_phase_valid']=bool(obs['scn_amp_min']>.2)
        row['Liver_fourier_phase_valid']=bool(obs['liver_amp_min']>.2)
        if output_dir is not None:
            np.savez_compressed(output_dir/'floquet.npz',superoperator=F,eigenvalues=vals,fixed_point=rho,
                times_h=ts,periodic_density_matrices=rhos)
    else:
        row.update({'scn_amp_min':np.nan,'liver_amp_min':np.nan,'scn_amp_mean':np.nan,'liver_amp_mean':np.nan,
                    'liver_y_mean':np.nan,'concurrence_max':np.nan,'c_scn_abs':np.nan,'c_scn_phase':np.nan,
                    'c_liver_abs':np.nan,'c_liver_phase':np.nan,'c_liver_weak_abs':np.nan,'weak_model_rel_error':np.nan})
        if output_dir is not None:np.savez_compressed(output_dir/'floquet.npz',superoperator=F,eigenvalues=vals,fixed_point=np.empty((0,0)))
    row['fixed_point_residual']=quality['fixed_residual']
    row['trace_preservation_error']=float(np.linalg.norm((np.eye(4).reshape(-1,order='F').conj()@F)-np.eye(4).reshape(-1,order='F').conj()))
    return row


def atomic_json(path: Path,obj):
    path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False,default=str,allow_nan=True));tmp.replace(path)


class E10Store:
    def __init__(self,root:Path,name:str,parameters):
        self.root=root/name;self.root.mkdir(parents=True,exist_ok=True);self.path=self.root/'status.json'
        if not self.path.exists():atomic_json(self.path,{'study':name,'created_utc':datetime.now(timezone.utc).isoformat(),
            'parameters':parameters,'python':sys.version,'platform':platform.platform(),'runs':{}})
        self.data=json.loads(self.path.read_text())
    def begin(self,name,config):
        if self.data['runs'].get(name,{}).get('status')=='completed':return False
        self.data['runs'][name]={'status':'running','started_utc':datetime.now(timezone.utc).isoformat(),'config':config}
        atomic_json(self.path,self.data);return True
    def finish(self,name,folder,start):
        rec=self.data['runs'][name];rec.update({'status':'completed','runtime_seconds':time.perf_counter()-start,
            'output':str(folder.relative_to(self.root)),'raw_states_sha256':hashlib.sha256((folder/'states.npz').read_bytes()).hexdigest()})
        atomic_json(self.path,self.data)
    def fail(self,name,error):
        self.data['runs'][name].update({'status':'failed','error':repr(error)});atomic_json(self.path,self.data)


def _save_sim(folder:Path,cfg:E10Config,times,rhos,blochs,protocol):
    folder.mkdir(parents=True,exist_ok=False)
    np.savez_compressed(folder/'states.npz',times_h=times,density_matrices=rhos,bloch=blochs)
    with (folder/'observables.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['time_h','SCN_X','SCN_Y','SCN_Z','SCN_A_XZ','SCN_phase_rad','Liver_X','Liver_Y','Liver_Z','Liver_A_XZ','Liver_phase_rad','purity','concurrence'])
        for t,r,b in zip(times,rhos,blochs):
            ps,as_,_=phase_amplitude(b[0]);pl,al,_=phase_amplitude(b[1])
            w.writerow([t,*b[0],as_,ps,*b[1],al,pl,np.trace(r@r).real,concurrence(DensityMatrix(r))])
    (folder/'config.json').write_text(json.dumps(asdict(cfg),indent=2))
    versions={}
    from importlib.metadata import version
    for n in ['qiskit','qiskit-aer','numpy','scipy']:
        try:versions[n]=version(n)
        except Exception:pass
    (folder/'metadata.json').write_text(json.dumps({'protocol':protocol,'python':sys.version,'platform':platform.platform(),
        'versions':versions,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2))


def _run_sim(store:E10Store,name,cfg,**kwargs):
    cfgd={**asdict(cfg),**{k:v for k,v in kwargs.items() if k!='rho_init'}}
    if not store.begin(name,cfgd):return
    start=time.perf_counter()
    try:
        times,rhos,b=simulate_qiskit(cfg,**kwargs)
        folder=store.root/'runs'/name
        _save_sim(folder,cfg,times,rhos,b,'Qiskit Aer density matrix')
        store.finish(name,folder,start)
        print(f'DONE {name} {time.perf_counter()-start:.1f}s',flush=True)
    except Exception as e:store.fail(name,e);raise


def qiskit_single_kick(phi,p,amp=1.,target_phase=0.):
    qc=QuantumCircuit(1);qc.ry(phi,0)
    dep=(1-amp)/4
    if dep>0:qc.append(Kraus([math.sqrt(1-3*dep)*I2,*[math.sqrt(dep)*a for a in (X,Y,Z)]]).to_instruction(),[0])
    append_replacement(qc,0,p,target_phase);qc.save_density_matrix()
    backend=AerSimulator(method='density_matrix',device='CPU',max_parallel_threads=1)
    r=np.asarray(backend.run(transpile(qc,backend,optimization_level=0),shots=1).result().data(0)['density_matrix'])
    return r,bloch(np.kron(I2/2,r),0)


def qiskit_x_pulse(phi,amplitude=.1,width=.5,period=24.5):
    qc=QuantumCircuit(1);qc.ry(phi,0)
    omega=2*np.pi/period;norm=math.hypot(omega,amplitude)
    qc.r(norm*width,math.atan2(omega,amplitude),0);qc.save_density_matrix()
    backend=AerSimulator(method='density_matrix',device='CPU',max_parallel_threads=1)
    r=np.asarray(backend.run(transpile(qc,backend,optimization_level=0),shots=1).result().data(0)['density_matrix'])
    return r,bloch(np.kron(I2/2,r),0)


def run_e10_1(root:Path):
    store=E10Store(root,'E10_1_prc',{'phases':24,'p':[.01,.025,.05,.10,.15],'target_phase_rad':0})
    rows=[];phases=np.arange(24)*2*np.pi/24
    for p in (.01,.025,.05,.10,.15):
        for ip,phi in enumerate(phases):
            name=f'kick_p{p:g}_phi{ip:02d}';cfg={'p':p,'phi':float(phi),'target_phase_rad':0,'phase_label':ip}
            if store.begin(name,cfg):
                start=time.perf_counter()
                try:
                    rho,r=qiskit_single_kick(float(phi),p)
                    f=store.root/'runs'/name;f.mkdir(parents=True,exist_ok=False)
                    np.savez_compressed(f/'states.npz',density_matrix=rho,bloch=r)
                    (f/'config.json').write_text(json.dumps(cfg,indent=2))
                    rec=store.data['runs'][name];rec.update({'status':'completed','runtime_seconds':time.perf_counter()-start,
                        'output':str(f.relative_to(store.root)),'raw_states_sha256':hashlib.sha256((f/'states.npz').read_bytes()).hexdigest()})
                    atomic_json(store.path,store.data)
                except Exception as e:store.fail(name,e);raise
            else:
                f=store.root/'runs'/name;rho=np.load(f/'states.npz')['density_matrix'];r=bloch(np.kron(I2/2,rho),0)
            w0=np.exp(1j*phi);w=float(r[2])+1j*float(r[0]);shift=float(np.angle(w/w0));amp=float(abs(w))
            ana=float(np.angle((1-p)+(p)*np.exp(-1j*phi)))
            weak=float(p*math.sin(-phi))
            _,rx=qiskit_x_pulse(float(phi))
            # Compare against the free-control phase at the same time.
            control=phi+2*np.pi*.5/24.5
            xshift=float(np.angle(np.exp(1j*(math.atan2(rx[0],rx[2])-control))))
            rows.append({'p':p,'phi0_rad':phi,'quantum_phase_shift_rad':shift,'exact_replacement_prediction_rad':ana,
                'weak_asymptotic_rad':weak,'amplitude_before':1.,'amplitude_after':amp,'delta_amplitude':amp-1,
                'SCN_Y_after':float(r[1]),'Xdrive_phase_shift_0.5h_rad':xshift,
                'Xdrive_impulsive_prediction_rad':(.1*.5)**2*math.sin(2*phi)/4})
    _write_csv(store.root/'prc.csv',rows)
    scaling=[]
    for p in (.01,.025,.05,.1,.15):
        peak=max(abs(float(r['quantum_phase_shift_rad'])) for r in rows if abs(r['p']-p)<1e-12)
        scaling.append({'p':p,'max_abs_phase_response_rad':peak})
    slope=float(np.polyfit(np.log([x['p'] for x in scaling[:3]]),np.log([x['max_abs_phase_response_rad'] for x in scaling[:3]]),1)[0])
    atomic_json(store.root/'weak_scaling.json',{'fit_p_range':[.01,.05],'loglog_exponent':slope,'data':scaling,
       'interpretation':'phase-sensitive partial reset is first order in p at weak p; X-drive phase is second order in alpha'})
    # Darkness persistence: a single p=.10 kick followed by 7 free cycles.
    persistence=[]
    for kappa in (0.,.05):
        phi=np.pi/4;dt=.5;days=7;qc=QuantumCircuit(1);qc.ry(phi,0);append_replacement(qc,0,.1,0.);qc.save_density_matrix(label='rho_0')
        w=2*np.pi/24.5
        for i in range(1,int(days*24.5/dt)+1):
            t=i*dt;qc.ry(w*dt,0)
            if kappa>0:
                ref=phi+w*t;v=target_ket(ref);pstep=1-math.exp(-kappa*dt)
                qc.append(Kraus([math.sqrt(1-pstep)*I2,math.sqrt(pstep)*np.outer(v,[1,0]),math.sqrt(pstep)*np.outer(v,[0,1])]).to_instruction(),[0])
            qc.save_density_matrix(label=f'rho_{i}')
        backend=AerSimulator(method='density_matrix',device='CPU',max_parallel_threads=1)
        data=backend.run(transpile(qc,backend,optimization_level=0),shots=1).result().data(0)
        for day in range(days+1):
            rho=np.asarray(data[f'rho_{int(round(day*24.5/dt))}'])
            r=bloch(np.kron(I2/2,rho),0);phase,amp,_=phase_amplitude(r)
            control=phi+w*day*24.5
            persistence.append({'kappa_h-1':kappa,'day':day,'phase_shift_rad':float(np.angle(np.exp(1j*(phase-control)))),
                'XZ_amplitude':amp,'Bloch_length':float(np.linalg.norm(r))})
    _write_csv(store.root/'phase_persistence.csv',persistence)
    return rows


def _write_csv(path:Path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='',encoding='utf-8') as f:
        if rows:
            fields=list(dict.fromkeys(k for row in rows for k in row))
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)


def run_e10_2(root:Path,days=60):
    folder=root/'E10_2_entrainment_map';folder.mkdir(parents=True,exist_ok=True);rows=[];traj=[]
    store=E10Store(root,'E10_2_entrainment_map',{'days':days,'p':[0.,.05,.10,.15,.25],
        'initial_conditions':6,'pulse_map':'w_next=(1-p)e^(i delta)w+p'})
    delta=2*np.pi*24/24.5-2*np.pi
    initial=[(0.,1.),(np.pi/4,1.),(np.pi/2,1.),(np.pi,1.),(np.pi/4,.5),(np.pi/2,.25)]
    for p in (0.,.05,.10,.15,.25):
        for idx,(phi,r) in enumerate(initial):
            name=f'map_p{p:g}_ic{idx:02d}';run_dir=store.root/'runs'/name
            if store.data['runs'].get(name,{}).get('status')=='completed' and (run_dir/'trajectory.npz').exists():
                saved=np.load(run_dir/'trajectory.npz')
                for d,wre,wim,ere,eim,err in zip(saved['day'],saved['w_real'],saved['w_imag'],saved['exact_real'],saved['exact_imag'],saved['error']):
                    traj.append({'p':p,'initial_phase_rad':phi,'initial_amplitude':r,'day':int(d),
                        'qiskit_w_real':wre,'qiskit_w_imag':wim,'qiskit_amplitude':math.hypot(wre,wim),
                        'exact_map_w_real':ere,'exact_map_w_imag':eim,'map_error_abs':err})
                rows.append(json.loads((run_dir/'summary.json').read_text()));continue
            store.begin(name,{'p':p,'initial_phase_rad':phi,'initial_amplitude':r,'days':days})
            started=time.perf_counter()
            qc=QuantumCircuit(1);qc.ry(phi,0);dep=(1-r)/4
            if dep>0:qc.append(Kraus([math.sqrt(1-3*dep)*I2,*[math.sqrt(dep)*a for a in (X,Y,Z)]]).to_instruction(),[0])
            qc.save_density_matrix(label='day0')
            for d in range(1,days+1):
                qc.ry(2*np.pi*24/24.5,0);append_replacement(qc,0,p,0.);qc.save_density_matrix(label=f'day{d}')
            backend=AerSimulator(method='density_matrix',device='CPU',max_parallel_threads=1)
            data=backend.run(transpile(qc,backend,optimization_level=0),shots=1).result().data(0)
            w0=r*np.exp(1j*phi);q=(1-p)*np.exp(1j*delta);wp=(p/(1-q) if p>0 else complex(np.nan,np.nan))
            ws=[];es=[];errs=[]
            for d in range(days+1):
                rho=np.asarray(data[f'day{d}']);blo=bloch(np.kron(I2/2,rho),0);w=float(blo[2])+1j*float(blo[0])
                exact=q**d*w0+(p*np.exp(0j)*(1-q**d)/(1-q) if p>0 else 0)
                ws.append(w);es.append(exact);errs.append(abs(w-exact))
                traj.append({'p':p,'initial_phase_rad':phi,'initial_amplitude':r,'day':d,
                    'qiskit_w_real':w.real,'qiskit_w_imag':w.imag,'qiskit_amplitude':abs(w),
                    'exact_map_w_real':exact.real,'exact_map_w_imag':exact.imag,'map_error_abs':abs(w-exact)})
            wf=float(bloch(np.kron(I2/2,np.asarray(data[f'day{days}'])),0)[2])+1j*float(bloch(np.kron(I2/2,np.asarray(data[f'day{days}'])),0)[0])
            rec={'p':p,'delta_rad':delta,'q_abs':abs(q),'q_angle_rad':np.angle(q),'initial_phase_rad':phi,
                'initial_amplitude':r,'predicted_fixed_real':wp.real if p>0 else np.nan,'predicted_fixed_imag':wp.imag if p>0 else np.nan,
                'predicted_fixed_amplitude':abs(wp) if p>0 else np.nan,'predicted_fixed_phase_rad':np.angle(wp) if p>0 else np.nan,
                'qiskit_final_amplitude':abs(wf),'qiskit_final_phase_rad':np.angle(wf),'final_map_error':abs(wf-(q**days*w0+(p*(1-q**days)/(1-q) if p>0 else 0))),
                'unique_attracting_fixed_point':p>0}
            run_dir.mkdir(parents=True,exist_ok=True)
            np.savez_compressed(run_dir/'trajectory.npz',day=np.arange(days+1),w_real=np.real(ws),w_imag=np.imag(ws),
                exact_real=np.real(es),exact_imag=np.imag(es),error=np.asarray(errs))
            (run_dir/'summary.json').write_text(json.dumps(rec,indent=2,allow_nan=True))
            store.data['runs'][name].update({'status':'completed','runtime_seconds':time.perf_counter()-started,
                'output':str(run_dir.relative_to(store.root)),'trajectory_sha256':hashlib.sha256((run_dir/'trajectory.npz').read_bytes()).hexdigest()})
            atomic_json(store.path,store.data);rows.append(rec)
            _write_csv(folder/'fixed_point_comparison.csv',rows);_write_csv(folder/'map_trajectories.csv',traj)
    _write_csv(folder/'fixed_point_comparison.csv',rows);_write_csv(folder/'map_trajectories.csv',traj)
    # Finite-duration pulse comparison (k=-ln(1-p)/tau), exact qiskit time-domain evolution.
    finite=[]
    for p in (.05,.15):
        cfg=E10Config(pulse_p=p,j_h=0,gamma_liver_h=0,dt_h=.1,output_step_h=.5)
        t,rho,b=simulate_qiskit(cfg,days=30,scn_phase=np.pi/4,liver_phase=0)
        s=bloch(rho[-1],0);w=float(s[2])+1j*float(s[0]);delta=2*np.pi*24/24.5-2*np.pi
        wp=p/(1-(1-p)*np.exp(1j*delta))
        finite.append({'p':p,'pulse_width_h':.5,'k_h-1':-math.log1p(-p)/.5,'days':30,
            'finite_pulse_qiskit_final_amplitude':abs(w),'instantaneous_map_fixed_amplitude':abs(wp),
            'finite_qiskit_final_phase_rad':np.angle(w),'instantaneous_fixed_phase_rad':np.angle(wp)})
    _write_csv(folder/'finite_duration_comparison.csv',finite)
    return rows


def run_e10_3(root:Path):
    folder=root/'E10_3_floquet';folder.mkdir(parents=True,exist_ok=True)
    manifest=folder/'status.json'
    state=json.loads(manifest.read_text()) if manifest.exists() else {'study':'E10_3_Floquet','created_utc':datetime.now(timezone.utc).isoformat(),'runs':{}}
    old={}
    if (folder/'floquet_sweep.csv').exists():
        with (folder/'floquet_sweep.csv').open(encoding='utf-8') as f:old={r['case']:r for r in csv.DictReader(f)}
    grid=[];cases=[(p,j,g) for p in (.15,.25) for j in (0.,.0005,.001,.002,.005,.01) for g in (0.,.01,.02,.05)]
    cases += [(0.,j,g) for j,g in ((0.,0.),(0.,.02),(.005,.02),(.01,.02))]
    for p,j,gamma in cases:
        name=(f'control_no_light_J{j:g}_g{gamma:g}' if p==0 else f'p{p:g}_J{j:g}_g{gamma:g}')
        cfg=E10Config(pulse_p=p,j_h=j,gamma_liver_h=gamma,dt_h=.1)
        rec=state['runs'].get(name,{})
        required={'entrainment_candidate_minamp_gt_0.2','SCN_fourier_phase_valid','Liver_fourier_phase_valid'}
        if rec.get('status')=='completed' and name in old and required.issubset(old[name]):
            grid.append(old[name]);continue
        state['runs'][name]={'status':'running','config':asdict(cfg)};atomic_json(manifest,state)
        started=time.perf_counter()
        try:
            case_dir=folder/'cases'/name;row=one_period_map_case(cfg,case_dir);row['case']=name
            (case_dir/'config.json').write_text(json.dumps(asdict(cfg),indent=2))
            digest=hashlib.sha256((case_dir/'floquet.npz').read_bytes()).hexdigest()
            state['runs'][name].update({'status':'completed','runtime_seconds':time.perf_counter()-started,
                'output':str(case_dir.relative_to(folder)),'floquet_sha256':digest})
            atomic_json(manifest,state);grid.append(row);_write_csv(folder/'floquet_sweep.csv',grid)
            print(f'FLOQUET {name} unique={row["unique_attractor"]} minL={row.get("liver_amp_min",float("nan")):.3f}',flush=True)
        except Exception as exc:
            state['runs'][name].update({'status':'failed','error':repr(exc)});atomic_json(manifest,state);raise
    # Direct Qiskit one-period and 20-period convergence checks versus exact Floquet maps.
    checks=[]
    for p,j,gamma,dt in ((.15,.005,.02,.1),(.15,.005,.02,.05),(.15,.005,.02,.025),
                         (.25,.01,.05,.1),(.25,.01,.05,.05),(.25,.01,.05,.025)):
        cfg=E10Config(pulse_p=p,j_h=j,gamma_liver_h=gamma,dt_h=dt)
        F,_,_=floquet_map(cfg)
        t,rho,b=simulate_qiskit(cfg,days=1,scn_phase=.4,liver_phase=-.6,output_step_h=24)
        initial=_initial_density(.4,-.6)
        exact=(F@initial.reshape(-1,order='F')).reshape(4,4,order='F')
        checks.append({'p':p,'J_h-1':j,'gammaL_h-1':gamma,'dt_h':dt,
          'final_rho_fro_error_to_exact_Floquet':float(np.linalg.norm(rho[-1]-exact)),
          'trace_error':float(abs(np.trace(rho[-1])-1)),
          'hermiticity_error':float(np.max(abs(rho[-1]-rho[-1].conj().T))),
          'min_eigenvalue':float(np.linalg.eigvalsh(rho[-1]).min()),
          'liver_amplitude':phase_amplitude(bloch(rho[-1],1))[1]})
    _write_csv(folder/'qiskit_floquet_validation.csv',checks)
    # Independent SciPy full-master reference at representative coupled finite-pulse setting.
    refrows=[]
    for dt in (.1,.05,.025):
        cfg=E10Config(pulse_p=.15,j_h=.005,gamma_liver_h=.02,dt_h=dt)
        tq,rq,bq=simulate_qiskit(cfg,days=1,scn_phase=.4,liver_phase=-.6,output_step_h=.5)
        ts,rs=scipy_master(cfg,days=1,scn_phase=.4,liver_phase=-.6,dt_eval=.5)
        err=np.linalg.norm(rq-rs,axis=(1,2));refrows.append({'dt_h':dt,'rho_fro_error_max':float(err.max()),
            'rho_fro_error_final':float(err[-1]),'trace_error_max':float(max(abs(np.trace(r)-1) for r in rq)),
            'hermiticity_error_max':float(max(np.max(abs(r-r.conj().T)) for r in rq)),
            'min_eigenvalue':float(min(np.linalg.eigvalsh(r).min() for r in rq)),
            'liver_amplitude_final':phase_amplitude(bloch(rq[-1],1))[1],
            'scipy_liver_amplitude_final':phase_amplitude(bloch(rs[-1],1))[1],
            'SCN_phase_error_rad':float(np.angle(np.exp(1j*(phase_amplitude(bloch(rq[-1],0))[0]-phase_amplitude(bloch(rs[-1],0))[0])))),
            'Liver_phase_error_rad':float(np.angle(np.exp(1j*(phase_amplitude(bloch(rq[-1],1))[0]-phase_amplitude(bloch(rs[-1],1))[0]))))})
    _write_csv(folder/'scipy_master_convergence.csv',refrows)
    # Direct multi-initial-state convergence for a representative unique periodic state.
    cfg=E10Config(pulse_p=.25,j_h=.005,gamma_liver_h=.02,dt_h=.1)
    F,_,_=floquet_map(cfg);vals,rfix,quality=fixed_point_from_map(F)
    initial_rows=[]
    if quality['unique_attractor'] and quality['physical_fixed_point']:
        for phiS,phiL in ((0.,0.),(np.pi/2,np.pi/2),(np.pi,-np.pi/2)):
            t,r,b=simulate_qiskit(cfg,days=20,scn_phase=phiS,liver_phase=phiL,output_step_h=24)
            for d,rho in enumerate(r):
                initial_rows.append({'initial_SCN_phase':phiS,'initial_Liver_phase':phiL,'day':d,
                    'rho_distance_to_Floquet_fixed':float(np.linalg.norm(rho-rfix)),
                    'SCN_amp':phase_amplitude(bloch(rho,0))[1],'Liver_amp':phase_amplitude(bloch(rho,1))[1]})
        _write_csv(folder/'initial_condition_convergence.csv',initial_rows)
    return grid


def _initial_density(phi_s,phi_l):
    s=target_ket(phi_s);l=target_ket(phi_l);v=np.kron(l,s);return np.outer(v,v.conj())


def run_e10_4(root:Path,selected_case='p0.25_J0.005_g0.02'):
    folder=root/'E10_4_jetlag';folder.mkdir(parents=True,exist_ok=True)
    case=root/'E10_3_floquet'/'cases'/selected_case/'floquet.npz'
    if not case.exists():
        (folder/'SKIPPED.txt').write_text('Skipped: no selected E10.3 Floquet case exists.\n');return None
    raw=np.load(case);rho=raw['fixed_point']
    if rho.shape!=(4,4):
        (folder/'SKIPPED.txt').write_text('Skipped: selected Floquet case did not have a physical fixed point.\n');return None
    cfg=E10Config(pulse_p=.25,j_h=.005,gamma_liver_h=.02,dt_h=.1)
    rows=[];store=E10Store(root,'E10_4_jetlag',{'selected_case':selected_case,'days':20,'conditions':5})
    for label,shift,j,off,rest in (('unshifted',0,.005,False,0),('jetlag_plus6h',6,.005,False,0),
                                   ('jetlag_J0',6,0,False,0),('light_off',6,.005,True,0),
                                   ('old_continuous_restore',6,.005,False,.05)):
        c=E10Config(**{**asdict(cfg),'j_h':j,'pulse_p':0 if off else .25})
        name=label;run_dir=store.root/'runs'/name
        if store.data['runs'].get(name,{}).get('status')=='completed' and (run_dir/'states.npz').exists():
            raw=np.load(run_dir/'states.npz');t=raw['times_h'];r=raw['density_matrices'];b=raw['bloch']
        else:
            store.begin(name,{'condition':label,'drive_shift_h':shift,'j_h':j,'light_off':off,'continuous_restore_kappa':rest})
            started=time.perf_counter()
            t,r,b=simulate_qiskit(c,days=20,rho_init=rho,drive_shift_h=shift,continuous_restore_kappa=rest,output_step_h=.5)
            run_dir.mkdir(parents=True,exist_ok=True)
            np.savez_compressed(run_dir/'states.npz',times_h=t,density_matrices=r,bloch=b)
            (run_dir/'config.json').write_text(json.dumps({**asdict(c),'condition':label,'drive_shift_h':shift,
                'continuous_restore_kappa':rest,'selected_initial_fixed_point':selected_case},indent=2))
            store.data['runs'][name].update({'status':'completed','runtime_seconds':time.perf_counter()-started,
                'output':str(run_dir.relative_to(store.root)),'raw_states_sha256':hashlib.sha256((run_dir/'states.npz').read_bytes()).hexdigest()})
            atomic_json(store.path,store.data)
        cond_rows=[]
        for ti,rho_t,blo in zip(t,r,b):
            row={'condition':label,'time_h':ti,'time_days':ti/24,
              'SCN_phase_rad':phase_amplitude(blo[0])[0],'SCN_amplitude':phase_amplitude(blo[0])[1],
              'Liver_phase_rad':phase_amplitude(blo[1])[0],'Liver_amplitude':phase_amplitude(blo[1])[1],
              'concurrence':concurrence(DensityMatrix(rho_t))}
            rows.append(row);cond_rows.append(row)
        # A 24 h stroboscopic density-matrix distance measures convergence to a periodic orbit.
        stride=int(round(24/cfg.output_step_h));daily_idx=np.arange(0,len(t),stride);daily_idx=daily_idx[daily_idx<len(t)]
        dist=[float(np.linalg.norm(r[z]-r[a])) for a,z in zip(daily_idx[:-1],daily_idx[1:])]
        recovery_day=next((i+1 for i in range(max(0,len(dist)-2))
                           if all(v<1e-3 for v in dist[i:i+3])),None)
        summary={'condition':label,'J_h-1':j,'pulse_p':0 if off else .25,'drive_shift_h':shift,
          'continuous_restore_kappa_h-1':rest,'min_SCN_amplitude':min(x['SCN_amplitude'] for x in cond_rows),
          'min_Liver_amplitude':min(x['Liver_amplitude'] for x in cond_rows),
          'final_5day_mean_SCN_amplitude':float(np.mean([x['SCN_amplitude'] for x in cond_rows[-241:]])),
          'final_5day_mean_Liver_amplitude':float(np.mean([x['Liver_amplitude'] for x in cond_rows[-241:]])),
          'max_daily_strobe_rho_distance_after_day1':max(dist[1:]) if len(dist)>1 else np.nan,
          'final_daily_strobe_rho_distance':dist[-1] if dist else np.nan,
          'first_3_consecutive_daily_strobe_changes_below_1e-3_day':recovery_day,
          'SCN_phase_valid_all_times':min(x['SCN_amplitude'] for x in cond_rows)>.2,
          'Liver_phase_valid_all_times':min(x['Liver_amplitude'] for x in cond_rows)>.2,
          'concurrence_max':max(x['concurrence'] for x in cond_rows)}
        atomic_json(run_dir/'summary.json',summary)
    _write_csv(folder/'jetlag_recovery.csv',rows)
    labels=('unshifted','jetlag_plus6h','jetlag_J0','light_off','old_continuous_restore')
    summaries=[json.loads((store.root/'runs'/name/'summary.json').read_text()) for name in labels]
    base=next(x for x in rows if x['condition']=='unshifted' and x['time_h']==20*24)
    for summary in summaries:
        final=next(x for x in rows if x['condition']==summary['condition'] and x['time_h']==20*24)
        summary['final_SCN_phase_offset_vs_unshifted_rad']=(float(np.angle(np.exp(1j*(final['SCN_phase_rad']-base['SCN_phase_rad']))))
            if summary['SCN_phase_valid_all_times'] else np.nan)
        summary['final_Liver_phase_offset_vs_unshifted_rad']=(float(np.angle(np.exp(1j*(final['Liver_phase_rad']-base['Liver_phase_rad']))))
            if summary['Liver_phase_valid_all_times'] else np.nan)
        atomic_json(store.root/'runs'/summary['condition']/'summary.json',summary)
    _write_csv(folder/'jetlag_summary.csv',summaries)
    return rows


def main():
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--stage',choices=['all','e10.1','e10.2','e10.3','e10.4'],default='all')
    parser.add_argument('--days',type=int,default=60);args=parser.parse_args();args.root.mkdir(parents=True,exist_ok=True)
    if args.stage in ('all','e10.1'):run_e10_1(args.root)
    if args.stage in ('all','e10.2'):run_e10_2(args.root,args.days)
    if args.stage in ('all','e10.3'):run_e10_3(args.root)
    if args.stage in ('all','e10.4'):
        # E10.4 executes only if E10.3 has a valid candidate (selected after the scan).
        run_e10_4(args.root)


if __name__=='__main__':main()
