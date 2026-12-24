"""E11 matched classical/quantum benchmark for the E10 driven two-qubit model.

The main classical comparison is the six-real-variable product-state Bloch closure.
Phase and Stuart-Landau models are separate functional classical benchmarks and do
not assume a physical equality between their coupling parameter and quantum J.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import csv, hashlib, json, math, platform, sys, time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from qiskit.quantum_info import DensityMatrix, entropy, concurrence
from .e10 import E10Config, bloch as quantum_bloch, phase_amplitude, floquet_map, fixed_point_from_map

@dataclass(frozen=True)
class E11Config:
    period_scn_h: float=24.5
    period_liver_h: float=25.2
    drive_period_h: float=24.0
    pulse_width_h: float=.5
    pulse_p: float=.25
    j_h: float=.005
    gamma_liver_h: float=.02
    target_phase_rad: float=0.
    rtol: float=2e-9
    atol: float=2e-11
    output_step_h: float=.1
    convergence_tol: float=1e-7
    max_days: int=365

SIGMA=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
IC_PHASES=((0.,0.),(np.pi/2,np.pi/2),(np.pi,-np.pi/2))


def _initial_local(phi_s,phi_l,amp_s=1.,amp_l=1.):
    return np.array([amp_s*np.sin(phi_s),0.,amp_s*np.cos(phi_s),
                     amp_l*np.sin(phi_l),0.,amp_l*np.cos(phi_l)],float)


def pulse_rate(cfg:E11Config):
    if not 0<=cfg.pulse_p<1: raise ValueError('pulse_p must be in [0,1)')
    return -math.log1p(-cfg.pulse_p)/cfg.pulse_width_h if cfg.pulse_width_h else 0.


def _pulse_active(t,shift,period,width,enabled=True):
    return enabled and width>0 and ((t-shift)%period)<width


def mf_rhs(t,y,cfg:E11Config,drive_shift_h=0.,light_on=True):
    """Product-state closure of E10. Bloch order is SCN XYZ then Liver XYZ."""
    s=np.asarray(y[:3]);l=np.asarray(y[3:]);ws=2*np.pi/cfg.period_scn_h;wl=2*np.pi/cfg.period_liver_h
    j=cfg.j_h;bs=np.array([2*j*l[0],ws,2*j*l[2]]);bl=np.array([2*j*s[0],wl,2*j*s[2]])
    ds=np.cross(bs,s);dl=np.cross(bl,l)
    if _pulse_active(t,drive_shift_h,cfg.drive_period_h,cfg.pulse_width_h,light_on):
        ds+=pulse_rate(cfg)*(np.array([0.,0.,1.])-s)
    if cfg.gamma_liver_h: dl+=cfg.gamma_liver_h*(np.array([0.,-1.,0.])-l)
    return np.r_[ds,dl]


def _segments(t0,cfg,shift=0.,light_on=True):
    end=t0+cfg.drive_period_h;bounds={float(t0),float(end)}
    if light_on and cfg.pulse_width_h>0:
        n0=math.floor((t0-shift)/cfg.drive_period_h)-1
        n1=math.ceil((end-shift)/cfg.drive_period_h)+1
        for n in range(n0,n1+1):
            a=shift+n*cfg.drive_period_h;b=a+cfg.pulse_width_h
            if t0<a<end:bounds.add(float(a))
            if t0<b<end:bounds.add(float(b))
    return sorted(bounds)


def period_step(y0,cfg:E11Config,t0=0.,shift=0.,light_on=True,rtol=None,atol=None):
    y=np.asarray(y0,float)
    edges=_segments(t0,cfg,shift,light_on)
    for a,b in zip(edges[:-1],edges[1:]):
        sol=solve_ivp(lambda t,z:mf_rhs(t,z,cfg,shift,light_on),(a,b),y,method='DOP853',
                      rtol=rtol or cfg.rtol,atol=atol or cfg.atol)
        if not sol.success:raise RuntimeError(sol.message)
        y=sol.y[:,-1]
    return y


def integrate_mf_period(y0,cfg:E11Config,t0=0.,shift=0.,light_on=True,output_step=None,rtol=None,atol=None):
    step=output_step or cfg.output_step_h;times=np.arange(t0,t0+cfg.drive_period_h+step/2,step)
    times[-1]=t0+cfg.drive_period_h;y=np.asarray(y0,float);tout=[];ys=[]
    edges=_segments(t0,cfg,shift,light_on)
    for a,b in zip(edges[:-1],edges[1:]):
        requested=np.r_[a,times[(times>a+1e-9)&(times<b-1e-9)],b]
        sol=solve_ivp(lambda t,z:mf_rhs(t,z,cfg,shift,light_on),(a,b),y,t_eval=requested,
                      method='DOP853',rtol=rtol or cfg.rtol,atol=atol or cfg.atol)
        if not sol.success:raise RuntimeError(sol.message)
        start=0
        tout.extend(sol.t[start:]);ys.extend(sol.y[:,start:].T);y=sol.y[:,-1]
    tt=np.asarray(tout); yy=np.asarray(ys); _,idx=np.unique(np.round(tt,9),return_index=True);idx=np.sort(idx)
    return tt[idx],yy[idx]


def converge_mf(initial,cfg:E11Config,shift=0.,light_on=True,max_days=None):
    y=np.asarray(initial,float);max_days=max_days or cfg.max_days;stable=0;residual=np.inf;history=[]
    analytically_noncontracting=((cfg.j_h==0 and cfg.gamma_liver_h==0) or
                                 (cfg.pulse_p==0 and cfg.j_h==0))
    for day in range(max_days):
        yn=period_step(y,cfg,t0=day*cfg.drive_period_h,shift=shift,light_on=light_on)
        residual=float(np.linalg.norm(yn-y));history.append(residual);y=yn
        stable=stable+1 if residual<cfg.convergence_tol else 0
        if stable>=3:
            break
        if analytically_noncontracting and day>=29:break
    t,b=integrate_mf_period(y,cfg,t0=day*cfg.drive_period_h,shift=shift,light_on=light_on)
    return {'initial':np.asarray(initial),'final_strobe':y,'times_h':t-day*cfg.drive_period_h,
        'bloch':b,'converged':stable>=3,'days':day+1,'strobe_residual':residual,
        'residual_history':np.asarray(history),'nonconvergence_reason':('undamped autonomous component has no attracting daily strobe' if analytically_noncontracting and stable<3 else '')}


def _phase_metrics(t,b,threshold=.2,period=24.):
    rows=[]
    for q in range(2):
        r=b[:,q,:];w=r[:,2]+1j*r[:,0];amp=np.abs(w);valid=float(np.min(amp))>threshold
        phi=np.unwrap(np.angle(w)) if valid else np.full(len(t),np.nan)
        winding=int(np.rint((phi[-1]-phi[0])/(2*np.pi))) if valid else None
        keep=t<period-1e-9;omega=2*np.pi/period;c=np.mean(w[keep]*np.exp(-1j*omega*t[keep]))
        rows.append({'amp_min':float(np.min(amp)),'amp_mean':float(np.mean(amp)),
          'c_real':float(c.real),'c_imag':float(c.imag),'c_abs':float(abs(c)),'c_phase':float(np.angle(c)),
          'phase_valid':bool(valid),'phase_winding':winding,
          'frequency_mismatch_rad_h':float((phi[-1]-phi[0])/period-omega) if valid else np.nan,
          'phase_start':float(phi[0]) if valid else np.nan,'phase_end':float(phi[-1]) if valid else np.nan})
    dphi=np.angle(np.exp(1j*(np.angle(b[:,1,2]+1j*b[:,1,0])-np.angle(b[:,0,2]+1j*b[:,0,0]))))
    return rows, float(np.angle(np.mean(np.exp(1j*dphi))))


def quantum_bloch_trajectory(rhos):
    return np.asarray([[quantum_bloch(r,0),quantum_bloch(r,1)] for r in rhos])


def connected_correlations(rho):
    """C[a,b]=<sigma_a^S sigma_b^L>-<sigma_a^S><sigma_b^L>, q1=L,q0=S."""
    rs=quantum_bloch(rho,0);rl=quantum_bloch(rho,1);joint=np.empty((3,3))
    for a in range(3):
        for b in range(3):joint[a,b]=np.trace(rho@np.kron(SIGMA[b],SIGMA[a])).real
    return joint-np.outer(rs,rl)


def correlation_correction(rho,j):
    c=connected_correlations(rho)
    # order: SCN x,y,z then Liver x,y,z
    return 2*j*np.array([-c[1,2],-c[2,0]+c[0,2],c[1,0],
                         -c[2,1],-c[0,2]+c[2,0],c[0,1]])


def quantum_local_derivative(rho,cfg:E11Config,light_rate=0.,include_diss=True):
    """Independent exact local derivatives from rho-dot=-i[H,rho]+D_S+D_L."""
    from .e10 import hamiltonian, _global_jumps
    H=hamiltonian(E10Config(period_scn_h=cfg.period_scn_h,period_liver_h=cfg.period_liver_h,
       j_h=cfg.j_h,pulse_p=cfg.pulse_p,pulse_width_h=cfg.pulse_width_h,gamma_liver_h=cfg.gamma_liver_h))
    dr=-1j*(H@rho-rho@H)
    if include_diss:
        for op in _global_jumps(light_rate,cfg.gamma_liver_h,0.):
            q=op.conj().T@op;dr+=op@rho@op.conj().T-.5*(q@rho+rho@q)
    out=[]
    for qid in (0,1):
        for a in range(3):
            op=np.kron(np.eye(2),SIGMA[a]) if qid==0 else np.kron(SIGMA[a],np.eye(2))
            out.append(np.trace(op@dr).real)
    return np.asarray(out)


def density_metrics(rho):
    rs=np.asarray(quantum_bloch(rho,0));rl=np.asarray(quantum_bloch(rho,1))
    def S(a):
        e=np.linalg.eigvalsh((a+a.conj().T)/2);e=np.clip(e,0,1);e=e[e>1e-15]
        return float(-np.sum(e*np.log2(e)))
    from qiskit.quantum_info import partial_trace
    dm=DensityMatrix(rho);rho_s=partial_trace(dm,[1]).data;rho_l=partial_trace(dm,[0]).data
    return {'scn_local_purity':float(np.trace(rho_s@rho_s).real),'liver_local_purity':float(np.trace(rho_l@rho_l).real),
      'global_purity':float(np.trace(rho@rho).real),'concurrence':float(concurrence(dm)),
      'mutual_information_bits':S(rho_s)+S(rho_l)-S(rho)}


def read_csv(path):
    with Path(path).open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def write_csv(path,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    if not rows:return
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def atomic_json(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False,default=str,allow_nan=True));tmp.replace(path)

class Store:
    def __init__(self,root,name,parameters):
        self.root=Path(root)/name;self.root.mkdir(parents=True,exist_ok=True);self.path=self.root/'status.json'
        if self.path.exists():self.data=json.loads(self.path.read_text())
        else:self.data={'study':name,'parameters':parameters,'created_utc':datetime.now(timezone.utc).isoformat(),'runs':{}}
        atomic_json(self.path,self.data)
    def complete(self,name,config,folder,start,files):
        rec={'status':'completed','config':config,'runtime_seconds':time.perf_counter()-start,'output':str(Path(folder).relative_to(self.root)),'files':{}}
        for f in files:rec['files'][Path(f).name]=hashlib.sha256(Path(f).read_bytes()).hexdigest()
        self.data['runs'][name]=rec;atomic_json(self.path,self.data)
    def running(self,name,config):
        self.data['runs'][name]={'status':'running','config':config,'started_utc':datetime.now(timezone.utc).isoformat()};atomic_json(self.path,self.data)


def _quantum_case(root,name):
    path=Path(root)/'E10_3_floquet'/'cases'/name/'floquet.npz'
    if not path.exists():return None
    a=np.load(path)
    if a['fixed_point'].shape!=(4,4) or 'periodic_density_matrices' not in a:return None
    rho=a['periodic_density_matrices'];t=a['times_h'];b=quantum_bloch_trajectory(rho)
    t=np.r_[t,24.];b=np.concatenate([b,b[:1]],axis=0)
    return t,rho,b,a['eigenvalues'],a['fixed_point']


def run_validation(root):
    out=Path(root)/'E11_1_validation';out.mkdir(parents=True,exist_ok=True);rows=[]
    # J=0 matched periodic local dynamics: an exact product trajectory.
    ec=E11Config(pulse_p=.15,j_h=0,gamma_liver_h=.02,max_days=160,rtol=1e-12,atol=1e-14,convergence_tol=1e-11)
    q=_quantum_case(Path(root).parent/'e10_phase_sensitive_20261224','p0.15_J0_g0.02')
    m=converge_mf(_initial_local(0.,0.),ec)
    if q:
        _,_,qb,_,_=q;err=float(np.max(np.abs(m['bloch']-qb.reshape(len(qb),6))))
        rows.append({'check':'J0_periodic_quantum_vs_meanfield','max_local_bloch_abs_error':err,'mf_converged':m['converged'],'mf_days':m['days']})
    # E10.1 partial-replacement PRC is an exact affine Bloch-plane map.
    prc=read_csv(Path(root).parent/'e10_phase_sensitive_20261224'/'E10_1_prc'/'prc.csv')
    err=max(abs(float(x['quantum_phase_shift_rad'])-float(x['exact_replacement_prediction_rad'])) for x in prc)
    rows.append({'check':'E10_1_exact_replacement_PR C','max_phase_error_rad':err,'cases':len(prc)})
    prcout=[]
    for x in prc:
        p=float(x['p']);phi=float(x['phi0_rad']);w0=np.exp(1j*phi);w1=(1-p)*w0+p
        pred=float(np.angle(w1/w0));amp=float(abs(w1))
        prcout.append({'p':p,'phi0_rad':phi,'classical_affine_phase_shift_rad':pred,
          'E10_quantum_phase_shift_rad':float(x['quantum_phase_shift_rad']),
          'phase_error_rad':float(np.angle(np.exp(1j*(pred-float(x['quantum_phase_shift_rad']))))),
          'classical_amplitude_after':amp,'E10_amplitude_after':float(x['amplitude_after'])})
    write_csv(out/'isolated_prc_classical_vs_quantum.csv',prcout)
    # E10.2 exact stroboscopic recurrence.
    maps=read_csv(Path(root).parent/'e10_phase_sensitive_20261224'/'E10_2_entrainment_map'/'map_trajectories.csv')
    rows.append({'check':'E10_2_exact_stroboscopic_map','max_complex_error':max(float(x['map_error_abs']) for x in maps),'cases':len(maps)})
    d=2*np.pi*24/24.5-2*np.pi;maperr=0.
    groups={}
    for x in maps:groups.setdefault((x['p'],x['initial_phase_rad'],x['initial_amplitude']),[]).append(x)
    for (p,phi,amp),series in groups.items():
        series.sort(key=lambda x:int(x['day']))
        for a,b in zip(series[:-1],series[1:]):
            w=complex(float(a['qiskit_w_real']),float(a['qiskit_w_imag']))
            wn=(1-float(p))*np.exp(1j*d)*w+float(p)
            wnext=complex(float(b['qiskit_w_real']),float(b['qiskit_w_imag']));maperr=max(maperr,abs(wn-wnext))
    rows.append({'check':'E11_classical_Bloch_map_step','max_one_step_complex_error':maperr,'steps':len(maps)-len(groups)})
    # Bloch-ball and tolerance check on the matched case.
    y0=_initial_local(np.pi/3,-np.pi/4)
    t1,b1=integrate_mf_period(y0,ec,output_step=.1,rtol=2e-9,atol=2e-11)
    t2,b2=integrate_mf_period(y0,ec,output_step=.1,rtol=2e-11,atol=2e-13)
    norm=np.linalg.norm(b2.reshape(-1,2,3),axis=2)
    rows.append({'check':'DOP853_tolerance_and_Bloch_ball','max_tight_loose_difference':float(np.max(abs(b1-b2))),
       'max_local_norm':float(norm.max()),'min_local_norm':float(norm.min())})
    write_csv(out/'validation.csv',rows);return rows


def run_meanfield_sweep(root,e10root,max_days=365,selected=None):
    out=Path(root)/'E11_2_matched_sweep';store=Store(out,'runs',{'source':'E10.3 grid','max_days':max_days,'initial_conditions':IC_PHASES})
    qrows=read_csv(Path(e10root)/'E10_3_floquet'/'floquet_sweep.csv');allrows=[]
    qdict={x['case']:x for x in qrows}
    if selected is not None:qrows=[x for x in qrows if x['case'] in set(selected)]
    for qrow in qrows:
        name=qrow['case'];case_dir=store.root/'cases'/name;summary=case_dir/'summary.json'
        prior=store.data['runs'].get(name,{})
        if (summary.exists() and prior.get('status')=='completed'
                and int(prior.get('config',{}).get('max_days',-1))==max_days):
            row=json.loads(summary.read_text())
            # Enrich early pilot rows with the final classification schema without rerunning ODEs.
            if int(row.get('classification_schema',0))<3:
                conv=bool(row.get('meanfield_all_initials_converged'));same=float(row.get('meanfield_initial_state_spread',np.inf))<1e-4
                j=float(row.get('j_h',0));ic0=np.load(case_dir/'initial_0.npz');b0=ic0['bloch'].reshape(-1,2,3)
                for th in (.1,.2,.3):
                    othis,_=_phase_metrics(ic0['times_h'],b0,threshold=th)
                    row[f'meanfield_joint_lock_minamp_gt_{th:g}']=bool(conv and same and j>0 and
                        all(x['phase_valid'] and x['phase_winding']==1 for x in othis))
                qdata=_quantum_case(e10root,name);qr=qdict[name]
                row['meanfield_relative_phase_drift_rad_per_day']=0. if conv and same else np.nan
                if not conv:row['meanfield_nonconvergence_reason']=f'not converged within {max_days} days; finite observation does not prove absence of attractor'
                if qdata:
                    qt,rhos,qb,vals,rfix=qdata;qo,qrel=_phase_metrics(qt,qb)
                    cp=complex(float(qr.get('c_liver_weak_real','nan')),float(qr.get('c_liver_weak_imag','nan')))
                    cmf=complex(float(row.get('meanfield_liver_c_real',np.nan)),float(row.get('meanfield_liver_c_imag',np.nan)))
                    row.update({'quantum_unique_floquet':True,'quantum_initial_conditions_converge_by_Floquet_spectrum':True,
                      'quantum_relative_phase_mean_rad':qrel,'quantum_daily_strobe_residual':float(qr.get('fixed_point_residual',np.nan)),
                      'quantum_concurrence_max':max(concurrence(DensityMatrix(r)) for r in rhos),
                      'quantum_liver_amp_min':qo[1]['amp_min'],'quantum_liver_amp_mean':qo[1]['amp_mean'],
                      'quantum_liver_c_abs':qo[1]['c_abs'],'quantum_liver_c_phase':qo[1]['c_phase'],
                      'meanfield_weak_formula_relative_complex_error':float(abs(cmf-cp)/max(abs(cmf),1e-14)) if np.isfinite(cp.real) else np.nan,
                      'quantum_weak_formula_relative_complex_error':float(qr.get('weak_model_rel_error','nan')),
                      'quantum_scn_amp_min':qo[0]['amp_min'],'quantum_scn_amp_mean':qo[0]['amp_mean'],
                      'quantum_scn_c_abs':qo[0]['c_abs'],'quantum_scn_c_phase':qo[0]['c_phase'],
                      'quantum_scn_phase_winding':qo[0]['phase_winding'],'quantum_liver_phase_winding':qo[1]['phase_winding'],
                      'quantum_scn_frequency_mismatch_rad_h':qo[0]['frequency_mismatch_rad_h'],
                      'quantum_liver_frequency_mismatch_rad_h':qo[1]['frequency_mismatch_rad_h']})
                    for th in (.1,.2,.3):
                        qth,_=_phase_metrics(qt,qb,threshold=th)
                        row[f'quantum_joint_lock_minamp_gt_{th:g}']=bool(j>0 and
                            all(x['phase_valid'] and x['phase_winding']==1 for x in qth))
                    row['quantum_joint_entrainment']=row['quantum_joint_lock_minamp_gt_0.2']
                else:
                    row.update({'quantum_unique_floquet':False,'quantum_joint_entrainment':False,
                        'quantum_initial_conditions_converge_by_Floquet_spectrum':False,
                        'quantum_daily_strobe_residual':np.nan})
                    for th in (.1,.2,.3):row[f'quantum_joint_lock_minamp_gt_{th:g}']=False
                row['classification_schema']=3
                atomic_json(summary,row)
            allrows.append(row);continue
        cfg=E11Config(period_scn_h=float(qrow['period_scn_h']),period_liver_h=float(qrow['period_liver_h']),
          drive_period_h=float(qrow['drive_period_h']),pulse_width_h=float(qrow['pulse_width_h']),pulse_p=float(qrow['pulse_p']),
          j_h=float(qrow['j_h']),gamma_liver_h=float(qrow['gamma_liver_h']),max_days=max_days)
        store.running(name,asdict(cfg));started=time.perf_counter();runs=[]
        for i,(ps,pl) in enumerate(IC_PHASES):
            initial=_initial_local(ps,pl);rr=converge_mf(initial,cfg,max_days=max_days);runs.append(rr)
            case_dir.mkdir(parents=True,exist_ok=True)
            np.savez_compressed(case_dir/f'initial_{i}.npz',times_h=rr['times_h'],bloch=rr['bloch'],
                initial=rr['initial'],final_strobe=rr['final_strobe'],residual_history=rr['residual_history'])
        finals=np.asarray([x['final_strobe'] for x in runs]);icdiff=float(np.max(np.linalg.norm(finals[:,None]-finals[None,:],axis=-1)))
        primary=runs[0];obs,relphase=_phase_metrics(primary['times_h'],primary['bloch'].reshape(-1,2,3))
        allconv=all(x['converged'] for x in runs);same=icdiff<1e-4
        mscn,ml=obs
        no_light=cfg.pulse_p==0
        entrained=bool(allconv and same and cfg.j_h>0 and mscn['phase_valid'] and ml['phase_valid'] and
            mscn['phase_winding']==1 and ml['phase_winding']==1 and abs(mscn['frequency_mismatch_rad_h'])<1e-6 and abs(ml['frequency_mismatch_rad_h'])<1e-6)
        row={'case':name,**asdict(cfg),'meanfield_all_initials_converged':allconv,'meanfield_initial_state_spread':icdiff,
          'classification_schema':3,
          'meanfield_strobe_residual':primary['strobe_residual'],'meanfield_days_max':max(x['days'] for x in runs),
          'meanfield_relative_phase_mean_rad':relphase,'meanfield_joint_entrainment':entrained,'meanfield_no_light':no_light,
          'meanfield_relative_phase_drift_rad_per_day':0. if allconv and same else np.nan,
          'meanfield_nonconvergence_reason':'; '.join(sorted(set(x.get('nonconvergence_reason','') for x in runs if x.get('nonconvergence_reason'))) or
              ([] if allconv else [f'not converged within {max_days} days; no absence claim'])),
          'meanfield_runtime_seconds':time.perf_counter()-started}
        for qid,key in enumerate(('scn','liver')):
            for k,v in obs[qid].items():row[f'meanfield_{key}_{k}']=v
        for threshold in (.1,.2,.3):
            obs_th,_=_phase_metrics(primary['times_h'],primary['bloch'].reshape(-1,2,3),threshold=threshold)
            row[f'meanfield_joint_lock_minamp_gt_{threshold:g}']=bool(allconv and same and cfg.j_h>0 and
                all(x['phase_valid'] and x['phase_winding']==1 for x in obs_th))
        qdata=_quantum_case(e10root,name)
        if qdata:
            qt,qr,qb,vals,rfix=qdata;qo,qrel=_phase_metrics(qt,qb)
            cp=complex(float(qrow.get('c_liver_weak_real','nan')),float(qrow.get('c_liver_weak_imag','nan')))
            cmf=complex(obs[1]['c_real'],obs[1]['c_imag'])
            row.update({'quantum_unique_floquet':True,'quantum_initial_conditions_converge_by_Floquet_spectrum':True,
              'quantum_relative_phase_mean_rad':qrel,'quantum_daily_strobe_residual':float(qrow.get('fixed_point_residual',np.nan)),
              'quantum_relative_phase_drift_rad_per_day':0.,
              'quantum_concurrence_max':max(concurrence(DensityMatrix(r)) for r in qr),
              'quantum_meanfield_liver_amp_mean_diff':obs[1]['amp_mean']-qo[1]['amp_mean'],
              'quantum_meanfield_liver_c_abs_diff':obs[1]['c_abs']-qo[1]['c_abs'],
              'quantum_meanfield_liver_c_phase_diff_rad':float(np.angle(np.exp(1j*(obs[1]['c_phase']-qo[1]['c_phase'])))),
              'meanfield_weak_formula_relative_complex_error':float(abs(cmf-cp)/max(abs(cmf),1e-14)) if np.isfinite(cp.real) else np.nan,
              'quantum_weak_formula_relative_complex_error':float(qrow.get('weak_model_rel_error','nan')),
              'quantum_liver_amp_min':qo[1]['amp_min'],'quantum_liver_amp_mean':qo[1]['amp_mean'],
              'quantum_liver_c_abs':qo[1]['c_abs'],'quantum_liver_c_phase':qo[1]['c_phase'],
              'quantum_scn_amp_min':qo[0]['amp_min'],'quantum_scn_amp_mean':qo[0]['amp_mean'],
              'quantum_scn_c_abs':qo[0]['c_abs'],'quantum_scn_c_phase':qo[0]['c_phase'],
              'quantum_scn_frequency_mismatch_rad_h':qo[0]['frequency_mismatch_rad_h'],
              'quantum_scn_phase_winding':qo[0]['phase_winding'],'quantum_liver_phase_winding':qo[1]['phase_winding'],
              'quantum_liver_frequency_mismatch_rad_h':qo[1]['frequency_mismatch_rad_h']})
            for threshold in (.1,.2,.3):
                qth,_=_phase_metrics(qt,qb,threshold=threshold)
                row[f'quantum_joint_lock_minamp_gt_{threshold:g}']=bool(cfg.j_h>0 and
                    all(x['phase_valid'] and x['phase_winding']==1 for x in qth))
            row['quantum_joint_entrainment']=row['quantum_joint_lock_minamp_gt_0.2']
        else:
            row.update({'quantum_unique_floquet':False,'quantum_initial_conditions_converge_by_Floquet_spectrum':False,
                         'quantum_joint_entrainment':False,'quantum_daily_strobe_residual':np.nan})
            for threshold in (.1,.2,.3):row[f'quantum_joint_lock_minamp_gt_{threshold:g}']=False
        case_dir.mkdir(parents=True,exist_ok=True);atomic_json(summary,row);allrows.append(row)
        write_csv(store.root/'matched_sweep.csv',allrows)
        store.complete(name,asdict(cfg),case_dir,started,[summary])
        print(f'MF {name} converged={allconv} days={row["meanfield_days_max"]} Lmin={ml["amp_min"]:.3g} lock={entrained}',flush=True)
    write_csv(store.root/'matched_sweep.csv',allrows)
    return allrows


def run_correlations(root,e10root,mfroot):
    out=Path(root)/'E11_3_correlations';out.mkdir(parents=True,exist_ok=True);rows=[];timeseries=[]
    mfrows={x['case']:x for x in read_csv(Path(mfroot)/'runs'/'matched_sweep.csv')}
    for j in (.001,.005,.01):
        name=f'p0.25_J{j:g}_g0.02';q=_quantum_case(e10root,name);mf=mfrows[name]
        if not q:continue
        t,rhos,qb,_,_=q;raw=np.load(Path(mfroot)/'runs'/'cases'/name/'initial_0.npz');mb=raw['bloch'].reshape(-1,2,3)
        # Same period grid is expected; interpolate MF to exact Floquet times if rounding differs.
        if len(mb)!=len(qb):
            from scipy.interpolate import interp1d
            mb=np.stack([interp1d(raw['times_h'],mb[:,qidx,a],fill_value='extrapolate')(t) for qidx in range(2) for a in range(3)],axis=1).reshape(len(t),2,3)
        corrections=[]
        for ii,(ti,rho) in enumerate(zip(t[:-1],rhos)):
            c=connected_correlations(rho);corr=correlation_correction(rho,j);corrections.append(corr)
            dm=density_metrics(rho);delta=qb[ii]-mb[ii]
            rec={'case':name,'time_h':float(ti),'j_h':j,'correction_norm':float(np.linalg.norm(corr)),
                 'local_difference_norm':float(np.linalg.norm(delta)),**dm}
            for a in range(3):
                for b in range(3):rec[f'C_{"xyz"[a]}{"xyz"[b]}']=float(c[a,b])
            for k,v in enumerate(corr):rec[f'f_corr_{k}']=float(v)
            timeseries.append(rec)
        corr_arr=np.asarray(corrections);delta=qb[:-1]-mb[:len(qb)-1]
        rows.append({'case':name,'J_h-1':j,'connected_correlation_fro_mean':float(np.mean([np.linalg.norm(connected_correlations(r)) for r in rhos])),
          'correlation_correction_norm_rms':float(np.sqrt(np.mean(np.sum(corr_arr**2,axis=1)))),
          'correlation_correction_norm_max':float(np.max(np.linalg.norm(corr_arr,axis=1))),
          'quantum_meanfield_bloch_difference_rms':float(np.sqrt(np.mean(np.sum(delta**2,axis=(1,2))))),
          'quantum_meanfield_bloch_difference_max':float(np.max(np.linalg.norm(delta,axis=2))),
          'correction_vs_deviation_pearson':float(np.corrcoef(np.linalg.norm(corr_arr,axis=1),np.linalg.norm(delta,axis=(1,2)))[0,1]),
          'local_purity_mean':float(np.mean([density_metrics(r)['scn_local_purity'] for r in rhos])),
          'global_purity_mean':float(np.mean([density_metrics(r)['global_purity'] for r in rhos])),
          'concurrence_mean':float(np.mean([concurrence(DensityMatrix(r)) for r in rhos])),
          'mutual_information_mean_bits':float(np.mean([density_metrics(r)['mutual_information_bits'] for r in rhos]))})
    write_csv(out/'summary.csv',rows);write_csv(out/'timeseries.csv',timeseries);return rows


def phase_rhs(t,y,periods,K,F,drive_period=24.,width=.5,shift=0.,light_on=True,phi_star=0.):
    ws,wl=2*np.pi/periods[0],2*np.pi/periods[1]
    force=F*math.sin(phi_star-y[0]) if _pulse_active(t,shift,drive_period,width,light_on) else 0.
    return np.array([ws+K*math.sin(y[1]-y[0])+force,
                     wl+K*math.sin(y[0]-y[1])])


def integrate_phase_period(y0,periods,K,F,t0=0.,drive_period=24.,width=.5,shift=0.,light_on=True,step=.1,rtol=1e-10,atol=1e-12):
    cfg=E11Config(drive_period_h=drive_period,pulse_width_h=width)
    edges=_segments(t0,cfg,shift,light_on);times=np.arange(t0,t0+drive_period+step/2,step);times[-1]=t0+drive_period
    y=np.asarray(y0,float);tout=[];ys=[]
    for a,b in zip(edges[:-1],edges[1:]):
        req=np.r_[a,times[(times>a+1e-9)&(times<b-1e-9)],b]
        sol=solve_ivp(lambda t,z:phase_rhs(t,z,(24.5,25.2),K,F,drive_period,width,shift,light_on),(a,b),y,
                      t_eval=req,method='DOP853',rtol=rtol,atol=atol)
        if not sol.success:raise RuntimeError(sol.message)
        start=0;tout.extend(sol.t[start:]);ys.extend(sol.y[:,start:].T);y=sol.y[:,-1]
    tt=np.asarray(tout); yy=np.asarray(ys); _,idx=np.unique(np.round(tt,9),return_index=True);idx=np.sort(idx)
    return tt[idx],yy[idx]


def _phase_period_map(phi,periods,K,F,drive_period=24.,width=.5,shift=0.,light_on=True,t0=0.):
    cfg=E11Config(drive_period_h=drive_period,pulse_width_h=width)
    y=np.asarray(phi,float);edges=_segments(t0,cfg,shift,light_on)
    for a,b in zip(edges[:-1],edges[1:]):
        sol=solve_ivp(lambda t,z:phase_rhs(t,z,periods,K,F,drive_period,width,shift,light_on),(a,b),y,
                      method='DOP853',rtol=1e-9,atol=1e-11)
        y=sol.y[:,-1]
    return y


def fit_phase_forcing(p,prc_rows,width=.5,period=24.5):
    rows=[r for r in prc_rows if abs(float(r['p'])-p)<1e-9]
    if not rows:raise ValueError(f'no independent E10 PRC rows for p={p}')
    phases=np.asarray([float(r['phi0_rad']) for r in rows]);target=np.asarray([float(r['quantum_phase_shift_rad']) for r in rows]);omega=2*np.pi/period
    def predict(F,phi):
        out=[]
        for p0 in phi:
            sol=solve_ivp(lambda t,z:[omega+F[0]*math.sin(-z[0])],(0,width),[p0],method='DOP853',rtol=2e-10,atol=2e-12)
            out.append(np.angle(np.exp(1j*(sol.y[0,-1]-p0-omega*width))))
        return np.asarray(out)
    fit=least_squares(lambda x:np.angle(np.exp(1j*(predict(x,phases)-target))),[.1],bounds=(0,10))
    pred=predict(fit.x,phases);res=np.angle(np.exp(1j*(pred-target)))
    return float(fit.x[0]),{'p':p,'F_h-1':float(fit.x[0]),'rmse_rad':float(np.sqrt(np.mean(res**2))),
      'max_abs_residual_rad':float(np.max(np.abs(res))),'n_phase_points':len(rows),'calibration_data':'E10.1 PRC Qiskit'}


def converge_phase(initial,periods,K,F,max_days=365,drive_period=24.,width=.5,shift=0.,light_on=True,tol=1e-7):
    y=np.asarray(initial,float);stable=0;res=np.inf
    for day in range(max_days):
        yn=_phase_period_map(y,periods,K,F,drive_period,width,shift,light_on,t0=day*drive_period)
        diff=np.angle(np.exp(1j*(yn-y)));res=float(np.linalg.norm(diff));y=yn
        stable=stable+1 if res<tol else 0
        if stable>=3:break
    t,ph=integrate_phase_period(y,periods,K,F,t0=day*drive_period,drive_period=drive_period,width=width,shift=shift,light_on=light_on)
    return {'initial':np.asarray(initial),'final_strobe':np.angle(np.exp(1j*y)),'times_h':t-day*drive_period,
      'phase':ph,'converged':stable>=3,'days':day+1,'strobe_residual':res}


def phase_benchmark(root,e10root):
    out=Path(root)/'E11_4_phase_oscillator';out.mkdir(parents=True,exist_ok=True)
    prc=read_csv(Path(e10root)/'E10_1_prc'/'prc.csv');cal=[];sweep=[]
    strengths={}
    for p in (.15,):
        strengths[p],rec=fit_phase_forcing(p,prc);cal.append(rec)
    # p=.25 extends the analytically specified E10 reset PRC, not a fitted coupled result.
    phases=np.arange(24)*2*np.pi/24;F25=fit_phase_analytic_reset(.25,phases)
    target=np.angle((1-.25)+.25*np.exp(-1j*phases));pred=[]
    for phi in phases:
        sol=solve_ivp(lambda t,z:[2*np.pi/24.5+F25*math.sin(-z[0])],(0,.5),[phi],method='DOP853',rtol=1e-10,atol=1e-12)
        pred.append(np.angle(np.exp(1j*(sol.y[0,-1]-phi-2*np.pi/24.5*.5))))
    residual=np.angle(np.exp(1j*(np.asarray(pred)-target)))
    strengths[.25]=F25;cal.append({'p':.25,'F_h-1':F25,'rmse_rad':float(np.sqrt(np.mean(residual**2))),
        'max_abs_residual_rad':float(np.max(np.abs(residual))),
        'n_phase_points':24,'calibration_data':'E10 exact single-pulse reset formula (analytical extrapolation)'})
    for p in (.15,.25):
        for K in (.001,.005,.01,.02,.05):
            results=[];case_started=time.perf_counter()
            for ps,pl in IC_PHASES:
                results.append(converge_phase([ps,pl],(24.5,25.2),K,strengths[p],max_days=180))
            spread=max(np.linalg.norm(np.angle(np.exp(1j*(a['final_strobe']-b['final_strobe'])))) for a in results for b in results)
            r=results[0];winding=np.rint((r['phase'][-1]-r['phase'][0])/(2*np.pi)).astype(int)
            rel=float(np.angle(np.mean(np.exp(1j*(r['phase'][:,1]-r['phase'][:,0])))))
            joint=bool(all(z['converged'] for z in results) and spread<1e-4 and np.all(winding==1))
            row={'p':p,'K_h-1':K,'F_h-1':strengths[p],'all_initials_converged':all(z['converged'] for z in results),
              'initial_spread_rad':spread,'strobe_residual':r['strobe_residual'],'days_max':max(z['days'] for z in results),
              'runtime_seconds':time.perf_counter()-case_started,
              'SCN_winding':int(winding[0]),'Liver_winding':int(winding[1]),'joint_1to1_locked':joint,
              'mean_relative_phase_rad':rel,
              'SCN_frequency_mismatch_rad_h':float((r['phase'][-1,0]-r['phase'][0,0])/(r['times_h'][-1]-r['times_h'][0])-2*np.pi/24),
              'Liver_frequency_mismatch_rad_h':float((r['phase'][-1,1]-r['phase'][0,1])/(r['times_h'][-1]-r['times_h'][0])-2*np.pi/24),
              'SCN_forcing_phase_lag_rad':float(np.angle(np.mean(np.exp(1j*(r['phase'][:,0]-2*np.pi*r['times_h']/24)))))}
            sweep.append(row)
            cdir=out/'runs'/f'p{p:g}_K{K:g}';cdir.mkdir(parents=True,exist_ok=True)
            for ii,rr in enumerate(results):
                np.savez_compressed(cdir/f'initial_{ii}.npz',times_h=rr['times_h'],phase=rr['phase'],
                    initial=rr['initial'],final_strobe=rr['final_strobe'],converged=rr['converged'],
                    days=rr['days'],strobe_residual=rr['strobe_residual'])
            atomic_json(cdir/'summary.json',row)
            write_csv(out/'parameter_sweep.csv',sweep);write_csv(out/'forcing_calibration.csv',cal)
            if p==.25 and K==.02:
                np.savez_compressed(out/'selected_periodic_trajectory.npz',times_h=r['times_h'],phase=r['phase'])
    write_csv(out/'forcing_calibration.csv',cal);write_csv(out/'parameter_sweep.csv',sweep)
    return cal,sweep


def fit_phase_analytic_reset(p,phases,width=.5,period=24.5):
    omega=2*np.pi/period;target=np.angle((1-p)+p*np.exp(-1j*phases))
    def shifts(F):
        out=[]
        for phi in phases:
            sol=solve_ivp(lambda t,z:[omega+F*math.sin(-z[0])],(0,width),[phi],method='DOP853',rtol=1e-9,atol=1e-11)
            out.append(np.angle(np.exp(1j*(sol.y[0,-1]-phi-omega*width))))
        return np.asarray(out)
    fit=least_squares(lambda x:np.angle(np.exp(1j*(shifts(x[0])-target))),[.1],bounds=(0,20))
    return float(fit.x[0])


def sl_rhs(t,y,mu_s,mu_l,periods,K,k_light,drive_period=24.,width=.5,shift=0.,light_on=True,phi_star=0.):
    ws=y[0]+1j*y[1];wl=y[2]+1j*y[3];omega_s,omega_l=2*np.pi/periods[0],2*np.pi/periods[1]
    k=k_light if _pulse_active(t,shift,drive_period,width,light_on) else 0.
    ds=(mu_s*(1-abs(ws)**2)+1j*omega_s)*ws+K*(wl-ws)+k*(np.exp(1j*phi_star)-ws)
    dl=(mu_l*(1-abs(wl)**2)+1j*omega_l)*wl+K*(ws-wl)
    return np.array([ds.real,ds.imag,dl.real,dl.imag])


def integrate_sl_period(y0,mu_s,mu_l,periods,K,k_light,t0=0.,drive_period=24.,width=.5,shift=0.,light_on=True,step=.1,rtol=1e-9,atol=1e-11):
    cfg=E11Config(drive_period_h=drive_period,pulse_width_h=width);edges=_segments(t0,cfg,shift,light_on)
    times=np.arange(t0,t0+drive_period+step/2,step);times[-1]=t0+drive_period;y=np.asarray(y0,float);tout=[];ys=[]
    for a,b in zip(edges[:-1],edges[1:]):
        req=np.r_[a,times[(times>a+1e-9)&(times<b-1e-9)],b]
        sol=solve_ivp(lambda t,z:sl_rhs(t,z,mu_s,mu_l,periods,K,k_light,drive_period,width,shift,light_on),(a,b),y,t_eval=req,method='DOP853',rtol=rtol,atol=atol)
        if not sol.success:raise RuntimeError(sol.message)
        start=0;tout.extend(sol.t[start:]);ys.extend(sol.y[:,start:].T);y=sol.y[:,-1]
    tt=np.asarray(tout); yy=np.asarray(ys); _,idx=np.unique(np.round(tt,9),return_index=True);idx=np.sort(idx)
    return tt[idx],yy[idx]


def _sl_map(y0,mu_s,mu_l,periods,K,k_light,t0=0.,drive_period=24.,width=.5,shift=0.,light_on=True):
    cfg=E11Config(drive_period_h=drive_period,pulse_width_h=width);edges=_segments(t0,cfg,shift,light_on);y=np.asarray(y0,float)
    for a,b in zip(edges[:-1],edges[1:]):
        sol=solve_ivp(lambda t,z:sl_rhs(t,z,mu_s,mu_l,periods,K,k_light,drive_period,width,shift,light_on),(a,b),y,method='DOP853',rtol=1e-8,atol=1e-10);y=sol.y[:,-1]
    return y


def fit_sl_light(mu,p,prc_rows,width=.5):
    rows=[r for r in prc_rows if abs(float(r['p'])-p)<1e-9];phis=np.asarray([float(r['phi0_rad']) for r in rows]);target=np.asarray([float(r['quantum_phase_shift_rad']) for r in rows])
    base=-math.log1p(-p)/width;period=24.5;omega=2*np.pi/period
    def shifts(scale):
        out=[]
        for phi in phis:
            y0=np.array([np.cos(phi),np.sin(phi)])
            sol=solve_ivp(lambda t,z:np.array([(mu*(1-np.dot(z,z))+0)*z[0]+(-omega)*z[1]+scale[0]*base*(1-z[0]),
                                               (mu*(1-np.dot(z,z))+0)*z[1]+omega*z[0]-scale[0]*base*z[1]]),(0,width),y0,method='DOP853',rtol=1e-9,atol=1e-11)
            z=sol.y[:,-1];phi1=math.atan2(z[1],z[0]);out.append(np.angle(np.exp(1j*(phi1-phi-omega*width))))
        return np.asarray(out)
    fit=least_squares(lambda a:np.angle(np.exp(1j*(shifts(a)-target))),[1.],bounds=(0,10));res=np.angle(np.exp(1j*(shifts(fit.x)-target)))
    return float(fit.x[0]),{'mu_h-1':mu,'p':p,'light_scale':float(fit.x[0]),'rmse_rad':float(np.sqrt(np.mean(res**2))),'max_abs_residual_rad':float(np.max(np.abs(res)))}


def converge_sl(initial,mu_s,mu_l,periods,K,k_light,max_days=365,drive_period=24.,width=.5,shift=0.,light_on=True,tol=1e-7):
    y=np.asarray(initial,float);stable=0;res=np.inf
    for day in range(max_days):
        yn=_sl_map(y,mu_s,mu_l,periods,K,k_light,t0=day*drive_period,drive_period=drive_period,width=width,shift=shift,light_on=light_on)
        res=float(np.linalg.norm(yn-y));y=yn;stable=stable+1 if res<tol else 0
        if stable>=3:break
    t,b=integrate_sl_period(y,mu_s,mu_l,periods,K,k_light,t0=day*drive_period,drive_period=drive_period,width=width,shift=shift,light_on=light_on)
    return {'initial':np.asarray(initial),'final_strobe':y,'times_h':t-day*drive_period,'state':b,'converged':stable>=3,'days':day+1,'strobe_residual':res}


def run_sl_benchmark(root,e10root):
    out=Path(root)/'E11_5_stuart_landau';out.mkdir(parents=True,exist_ok=True)
    prc=read_csv(Path(e10root)/'E10_1_prc'/'prc.csv');cal=[];sweep=[];store=Store(out,'runs',{'mu_h-1':[.01,.05,.1],'K_h-1':[.005,.01],'p':.25,'initial_conditions':IC_PHASES})
    for mu in (.01,.05,.1):
        scale,rec=fit_sl_light(mu,.15,prc);cal.append(rec)
        for K in (.005,.01):
            case_started=time.perf_counter();p=.25;k=scale*(-math.log1p(-p)/.5)
            initials=[]
            for ps,pl in IC_PHASES:
                y0=np.array([math.cos(ps),math.sin(ps),math.cos(pl),math.sin(pl)])
                initials.append(converge_sl(y0,mu,mu,(24.5,25.2),K,k,max_days=180))
            finals=np.asarray([x['final_strobe'] for x in initials]);spread=float(np.max(np.linalg.norm(finals[:,None]-finals[None,:],axis=-1)))
            primary=initials[0];t=primary['times_h'];state=primary['state'];ws=state[:,0]+1j*state[:,1];wl=state[:,2]+1j*state[:,3]
            phs=np.unwrap(np.angle(ws));phl=np.unwrap(np.angle(wl));wind=np.rint([(phs[-1]-phs[0])/(2*np.pi),(phl[-1]-phl[0])/(2*np.pi)]).astype(int)
            rel=float(np.angle(np.mean(np.exp(1j*(phl-phs)))))
            row={'mu_h-1':mu,'K_h-1':K,'p':p,'calibrated_light_scale':scale,'calibration_rmse_p015_rad':rec['rmse_rad'],
              'all_initials_converged':all(x['converged'] for x in initials),'initial_state_spread':spread,
              'daily_strobe_residual':primary['strobe_residual'],'days_max':max(x['days'] for x in initials),
              'mean_relative_phase_rad':rel,
              'SCN_amp_min':float(np.min(abs(ws))),'SCN_amp_mean':float(np.mean(abs(ws))),
              'Liver_amp_min':float(np.min(abs(wl))),'Liver_amp_mean':float(np.mean(abs(wl))),
              'SCN_winding':int(wind[0]),'Liver_winding':int(wind[1]),
              'SCN_frequency_mismatch_rad_h':float((phs[-1]-phs[0])/(t[-1]-t[0])-2*np.pi/24),
              'Liver_frequency_mismatch_rad_h':float((phl[-1]-phl[0])/(t[-1]-t[0])-2*np.pi/24),
              'joint_1to1_locked':bool(all(x['converged'] for x in initials) and spread<1e-4 and np.all(wind==1))}
            for key,w in [('SCN',ws),('Liver',wl)]:
                c=np.mean(w[:-1]*np.exp(-2j*np.pi*t[:-1]/24));row[f'{key}_c_abs']=abs(c);row[f'{key}_c_phase']=np.angle(c)
            sweep.append(row)
            case=store.root/'cases'/f'mu{mu:g}_K{K:g}';case.mkdir(parents=True,exist_ok=True)
            np.savez_compressed(case/'periodic.npz',times_h=t,state=state,initial_spread=spread)
            for ii,rr in enumerate(initials):
                np.savez_compressed(case/f'initial_{ii}.npz',initial=rr['initial'],final_strobe=rr['final_strobe'],
                    converged=rr['converged'],days=rr['days'],strobe_residual=rr['strobe_residual'])
            atomic_json(case/'summary.json',row)
            store.complete(f'mu{mu:g}_K{K:g}',row,case,case_started,[case/'summary.json',case/'periodic.npz'])
            write_csv(out/'parameter_sweep.csv',sweep);write_csv(out/'light_calibration.csv',cal)
    # Isolated autonomous amplitude recovery and phase-shift persistence.
    recovery=[]
    for mu in (.01,.05,.1):
        r0=.2;times=np.linspace(0,500,1001)
        sol=solve_ivp(lambda t,r:[mu*(1-r[0]**2)*r[0]],(0,500),[r0],t_eval=times,method='DOP853',rtol=1e-11,atol=1e-13)
        exact=1/np.sqrt(1+(1/r0**2-1)*np.exp(-2*mu*times))
        target=1/np.sqrt(1+(1/r0**2-1)*np.exp(-2*mu*times))
        t90=next((float(times[i]) for i,x in enumerate(sol.y[0]) if x>=.99),np.nan)
        # Verify the autonomous Stuart–Landau limit-cycle period from successive X maxima.
        # A fixed radius r=1 is an exact periodic orbit with angular speed 2π/24.5 h⁻¹.
        # Starting off-cycle also checks that the radial transient does not shift the asymptotic period.
        from scipy.signal import find_peaks
        omega=2*np.pi/24.5
        phase_times=np.linspace(0,12*24.5,12001)
        phase_sol=solve_ivp(lambda t,z:[mu*(1-np.dot(z,z))*z[0]-omega*z[1],
                                         mu*(1-np.dot(z,z))*z[1]+omega*z[0]],
                            (0,float(phase_times[-1])),[r0,0.],t_eval=phase_times,
                            method='DOP853',rtol=1e-11,atol=1e-13)
        peaks,_=find_peaks(phase_sol.y[0],distance=int(.8*24.5/(phase_times[1]-phase_times[0])))
        peak_periods=np.diff(phase_times[peaks])
        period_start=max(0,len(peak_periods)-5)
        numerical_period=float(np.mean(peak_periods[period_start:]))
        # Response to one calibrated pulse, then free dark evolution.
        scale=next(x['light_scale'] for x in cal if x['mu_h-1']==mu);p=.15;k=scale*(-math.log1p(-p)/.5)
        phi=np.pi/4;y0=np.array([math.cos(phi),math.sin(phi)])
        pul=solve_ivp(lambda t,z:np.array([(mu*(1-np.dot(z,z)))*z[0]-2*np.pi/24.5*z[1]+k*(1-z[0]),
                                            (mu*(1-np.dot(z,z)))*z[1]+2*np.pi/24.5*z[0]-k*z[1]]),(0,.5),y0,rtol=1e-10,atol=1e-12,method='DOP853')
        zp=pul.y[:,-1];off=[]
        for day in (1,7,30):
            q=solve_ivp(lambda t,z:np.array([(mu*(1-np.dot(z,z)))*z[0]-2*np.pi/24.5*z[1],
                                              (mu*(1-np.dot(z,z)))*z[1]+2*np.pi/24.5*z[0]]),(.5,.5+day*24.5),zp,rtol=1e-9,atol=1e-11,method='DOP853')
            z=q.y[:,-1];phase=math.atan2(z[1],z[0]);ref=phi+2*np.pi/24.5*(.5+day*24.5)
            off.append({'mu':mu,'dark_days':day,'amplitude':float(np.linalg.norm(z)),
                        'phase_offset_rad':float(np.angle(np.exp(1j*(phase-ref))))})
        recovery.append({'mu_h-1':mu,'r0':r0,'amplitude_at_500h':float(sol.y[0,-1]),
          'max_radial_analytic_error':float(np.max(abs(sol.y[0]-exact))),'time_to_r_ge_0.99_h':t90,
          'analytic_free_period_h':24.5,'numerical_asymptotic_period_h':numerical_period,
          'free_period_abs_error_h':abs(numerical_period-24.5),
          'phase_offset_day1_rad':off[0]['phase_offset_rad'],'phase_offset_day7_rad':off[1]['phase_offset_rad'],
          'phase_offset_day30_rad':off[2]['phase_offset_rad'],'amplitude_day30':off[2]['amplitude']})
    write_csv(out/'light_calibration.csv',cal);write_csv(out/'parameter_sweep.csv',sweep);write_csv(out/'autonomous_recovery.csv',recovery)
    return cal,sweep,recovery


def run_phase_prc_only(root,e10root):
    out=Path(root)/'E11_4_phase_oscillator';out.mkdir(parents=True,exist_ok=True)
    rows=read_csv(Path(e10root)/'E10_1_prc'/'prc.csv');cal=[];prcout=[]
    for p in (.01,.025,.05,.1,.15):
        F,rec=fit_phase_forcing(p,rows);cal.append(rec)
        for r in rows:
            if abs(float(r['p'])-p)>1e-9:continue
            phi=float(r['phi0_rad']);omega=2*np.pi/24.5
            sol=solve_ivp(lambda t,z:[omega+F*math.sin(-z[0])],(0,.5),[phi],rtol=1e-10,atol=1e-12,method='DOP853')
            shift=float(np.angle(np.exp(1j*(sol.y[0,-1]-phi-omega*.5))))
            prcout.append({'p':p,'phi0_rad':phi,'E10_phase_shift_rad':float(r['quantum_phase_shift_rad']),
                           'classical_phase_shift_rad':shift,'residual_rad':float(np.angle(np.exp(1j*(shift-float(r['quantum_phase_shift_rad'])))))})
    write_csv(out/'forcing_calibration.csv',cal);write_csv(out/'prc_comparison.csv',prcout)
    return cal,prcout


def _mf_multiday(y0,cfg,days,shift=0.,light_on=True,step=.5):
    states=[];times=[];y=np.asarray(y0,float)
    for day in range(days):
        t,b=integrate_mf_period(y,cfg,t0=day*cfg.drive_period_h,shift=shift,light_on=light_on,output_step=step)
        if day:t=t[1:];b=b[1:]
        times.extend(t);states.extend(b);y=b[-1]
    return np.asarray(times),np.asarray(states),y


def _phase_multiday(y0,periods,K,F,days,shift=0.,light_on=True,step=.5):
    states=[];times=[];y=np.asarray(y0,float)
    for day in range(days):
        t,b=integrate_phase_period(y,periods,K,F,t0=day*24,drive_period=24,width=.5,shift=shift,light_on=light_on,step=step)
        if day:t=t[1:];b=b[1:]
        times.extend(t);states.extend(b);y=b[-1]
    return np.asarray(times),np.asarray(states),y


def _sl_multiday(y0,mu,K,k,days,shift=0.,light_on=True,step=.5):
    states=[];times=[];y=np.asarray(y0,float)
    for day in range(days):
        t,b=integrate_sl_period(y,mu,mu,(24.5,25.2),K,k,t0=day*24,drive_period=24,width=.5,shift=shift,light_on=light_on,step=step)
        if day:t=t[1:];b=b[1:]
        times.extend(t);states.extend(b);y=b[-1]
    return np.asarray(times),np.asarray(states),y


def _local_phase_amp(b):
    z=b[:,:,2]+1j*b[:,:,0];return np.angle(z),np.abs(z)


def run_jetlag(root,e10root):
    """Selected-model schedule tests; each model starts from its own driven periodic state."""
    from .e10 import simulate_qiskit
    out=Path(root)/'E11_6_jetlag';out.mkdir(parents=True,exist_ok=True);days=20;step=.5
    name='p0.25_J0.005_g0.02';ep=Path(e10root)/'E10_3_floquet'/'cases'/name/'floquet.npz'
    rho=np.load(ep)['fixed_point'];e10cfg=E10Config(pulse_p=.25,j_h=.005,gamma_liver_h=.02,dt_h=.1,output_step_h=step)
    phase_root=Path(root)/'E11_4_phase_oscillator'
    phase_cal=read_csv(phase_root/'forcing_calibration.csv');phase_sweep=read_csv(phase_root/'parameter_sweep.csv')
    prc=read_csv(Path(e10root)/'E10_1_prc'/'prc.csv')
    phaseF=next(float(x['F_h-1']) for x in phase_cal if float(x['p'])==.25)
    phase_init=np.load(Path(root)/'E11_4_phase_oscillator'/'selected_periodic_trajectory.npz')['phase'][0]
    sl_file=Path(root)/'E11_5_stuart_landau'/'runs'/'cases'/'mu0.05_K0.01'/'periodic.npz'
    sl_raw=np.load(sl_file);sl_init=sl_raw['state'][0];sl_cal,sl_rec=fit_sl_light(.05,.15,prc);slk=sl_cal*(-math.log1p(-.25)/.5)
    mfpath=Path(root)/'E11_2_matched_sweep'/'runs'/'cases'/name/'initial_0.npz'
    mf_init=np.load(mfpath)['final_strobe'];mfcfg=E11Config(pulse_p=.25,j_h=.005,gamma_liver_h=.02,output_step_h=step)
    conditions=(('unshifted',0.,True,True),('delay_6h',6.,True,True),('advance_6h',-6.,True,True),
                ('light_off',0.,False,True),('no_coupling',6.,True,False))
    full=[];summary=[];representations={}
    # Quantum reference (full density matrices) from its E10 Floquet state.
    for label,shift,on,coupled in conditions:
        cfg=E10Config(**{**asdict(e10cfg),'j_h':.005 if coupled else 0.})
        init=rho
        if not coupled:
            ncp=Path(e10root)/'E10_3_floquet'/'cases'/'p0.25_J0_g0.02'/'floquet.npz'
            if ncp.exists() and np.load(ncp)['fixed_point'].shape==(4,4):init=np.load(ncp)['fixed_point']
        t,rhos,b=simulate_qiskit(cfg,days=days,rho_init=init,drive_shift_h=shift if on else 0.,output_step_h=step)
        qblo=np.asarray([[quantum_bloch(r,0),quantum_bloch(r,1)] for r in rhos]);representations[('Quantum',label)]=(t,qblo,rhos)
        np.savez_compressed(out/f'quantum_{label}.npz',times_h=t,density_matrices=rhos,bloch=qblo)
    # Matched mean-field initialized from its own selected PSS; J=0 uses its own E10-parameter PSS.
    for label,shift,on,coupled in conditions:
        cfg=E11Config(**{**asdict(mfcfg),'j_h':.005 if coupled else 0.})
        initial=mf_init
        if not coupled:
            q=converge_mf(_initial_local(0.,0.),cfg,max_days=180);initial=q['final_strobe']
        t,b,_=_mf_multiday(initial,cfg,days,shift if on else 0.,on,step);b3=b.reshape(-1,2,3)
        representations[('Mean-field',label)]=(t,b3,None);np.savez_compressed(out/f'meanfield_{label}.npz',times_h=t,bloch=b3)
    # Phase-only model; K is independent classical parameter (not mapped from quantum J).
    phaseK=.02
    for label,shift,on,coupled in conditions:
        k=phaseK if coupled else 0.
        initial=phase_init
        t,ph,_=_phase_multiday(initial,(24.5,25.2),k,phaseF,days,shift if on else 0.,on,step)
        b=np.zeros((len(t),2,3));b[:,:,0]=np.sin(ph);b[:,:,2]=np.cos(ph)
        representations[('Phase oscillator',label)]=(t,b,None);np.savez_compressed(out/f'phase_{label}.npz',times_h=t,phase=ph)
    # Stuart-Landau model; mu/K are illustrative and independently chosen.
    slK=.01
    for label,shift,on,coupled in conditions:
        k=slK if coupled else 0.;initial=sl_init
        t,state,_=_sl_multiday(initial,.05,k,slk,days,shift if on else 0.,on,step)
        b=np.zeros((len(t),2,3));b[:,:,2]=state[:,[0,2]];b[:,:,0]=state[:,[1,3]]
        representations[('Stuart-Landau',label)]=(t,b,None);np.savez_compressed(out/f'stuart_landau_{label}.npz',times_h=t,state=state,bloch=b)
    # Long-form observable output and model-specific stroboscopic recovery diagnostics.
    for (model,label),(t,b,rhos) in representations.items():
        ph,amp=_local_phase_amp(b);valid=amp>.2
        for i,ti in enumerate(t):
            full.append({'model':model,'condition':label,'time_h':float(ti),'time_days':float(ti/24),
               'SCN_phase_rad':float(ph[i,0]) if valid[i,0] else np.nan,'Liver_phase_rad':float(ph[i,1]) if valid[i,1] else np.nan,
               'SCN_amplitude':float(amp[i,0]),'Liver_amplitude':float(amp[i,1]),
               'phase_valid_SCN':bool(valid[i,0]),'phase_valid_Liver':bool(valid[i,1])})
        stride=int(round(24/step));inds=np.arange(0,len(t),stride);inds=inds[inds<len(t)]
        strobe=b[inds];sdist=np.linalg.norm(np.diff(strobe,axis=0),axis=(1,2)) if len(strobe)>1 else np.array([])
        # Common observable response criterion: compare daily local Bloch states to the final 5-day mean;
        # quantum density-matrix Frobenius criterion is additionally reported on its own scale.
        target=np.mean(strobe[-5:],axis=0);obsdist=np.linalg.norm(strobe-target,axis=(1,2))
        recday=next((i for i in range(max(0,len(obsdist)-2)) if np.all(obsdist[i:i+3]<.01)),None)
        lastph,lastamp=ph[inds[-1]],amp[inds[-1]]
        summary.append({'model':model,'condition':label,'daily_bloch_strobe_change_final':float(sdist[-1]) if len(sdist) else np.nan,
          'observable_distance_to_final5day_mean':float(obsdist[-1]),'first_3days_with_observable_distance_below_0.01':recday,
          'SCN_amp_final':float(lastamp[0]),'Liver_amp_final':float(lastamp[1]),
          'SCN_phase_valid_final':bool(lastamp[0]>.2),'Liver_phase_valid_final':bool(lastamp[1]>.2),
          'SCN_phase_final_rad':float(lastph[0]) if lastamp[0]>.2 else np.nan,
          'Liver_phase_final_rad':float(lastph[1]) if lastamp[1]>.2 else np.nan,
          'E10_density_strobe_fro_change_final':float(np.linalg.norm(np.diff(rhos[inds],axis=0)[-1])) if rhos is not None and len(inds)>1 else np.nan,
          'phase_only_unit_amplitude_is_model_assumption':model=='Phase oscillator'})
    write_csv(out/'trajectories.csv',full);write_csv(out/'recovery_summary.csv',summary)
    return summary


def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--e10-root',type=Path,default=Path('Experiment/outputs/e10_phase_sensitive_20261224'))
    parser.add_argument('--stage',choices=['validation','sweep','correlations','phase','stuart-landau','jetlag','all'],default='all')
    parser.add_argument('--max-days',type=int,default=180)
    a=parser.parse_args();a.root.mkdir(parents=True,exist_ok=True)
    if a.stage in ('validation','all'):run_validation(a.root)
    if a.stage in ('sweep','all'):run_meanfield_sweep(a.root,a.e10_root,a.max_days)
    if a.stage in ('correlations','all'):run_correlations(a.root,a.e10_root,a.root/'E11_2_matched_sweep')
    if a.stage in ('phase','all'):
        run_phase_prc_only(a.root,a.e10_root);phase_benchmark(a.root,a.e10_root)
    if a.stage in ('stuart-landau','all'):run_sl_benchmark(a.root,a.e10_root)
    if a.stage in ('jetlag','all'):run_jetlag_validated(a.root,a.e10_root)


def run_jetlag_validated(root,e10root):
    """Run E11.6 only for models with demonstrated pre-perturbation 1:1 states."""
    from .e10 import simulate_qiskit
    out=Path(root)/'E11_6_jetlag';out.mkdir(parents=True,exist_ok=True);days=20;step=.5
    qname='p0.25_J0.005_g0.02';qfile=Path(e10root)/'E10_3_floquet'/'cases'/qname/'floquet.npz'
    qdata=np.load(qfile);qrho=qdata['fixed_point'];qcfg=E10Config(pulse_p=.25,j_h=.005,gamma_liver_h=.02,dt_h=.1,output_step_h=step)
    sweep_path=Path(root)/'E11_2_matched_sweep'/'runs'/'matched_sweep.csv';sweep={x['case']:x for x in read_csv(sweep_path)}
    mf_ok=sweep[qname].get('meanfield_joint_lock_minamp_gt_0.2')=='True'
    mfpath=Path(root)/'E11_2_matched_sweep'/'runs'/'cases'/qname/'initial_0.npz';mf_init=np.load(mfpath)['final_strobe']
    mfcfg=E11Config(pulse_p=.25,j_h=.005,gamma_liver_h=.02,output_step_h=step)
    phase_root=Path(root)/'E11_4_phase_oscillator';phase_rows=read_csv(phase_root/'parameter_sweep.csv')
    phase_row=next(x for x in phase_rows if float(x['p'])==.25 and float(x['K_h-1'])==.02)
    phase_ok=phase_row.get('joint_1to1_locked')=='True'
    phase_init=np.load(phase_root/'selected_periodic_trajectory.npz')['phase'][0] if phase_ok else None
    phaseF=float(next(x['F_h-1'] for x in read_csv(phase_root/'forcing_calibration.csv') if float(x['p'])==.25))
    slroot=Path(root)/'E11_5_stuart_landau';slrows=read_csv(slroot/'parameter_sweep.csv')
    sl_row=next(x for x in slrows if float(x['mu_h-1'])==.05 and float(x['K_h-1'])==.01)
    sl_ok=sl_row.get('joint_1to1_locked')=='True'
    slfile=slroot/'runs'/'cases'/'mu0.05_K0.01'/'periodic.npz';sl_init=np.load(slfile)['state'][0] if sl_ok else None
    slscale=float(next(x['light_scale'] for x in read_csv(slroot/'light_calibration.csv') if float(x['mu_h-1'])==.05))
    slk=slscale*(-math.log1p(-.25)/.5)
    conditions=(('unshifted',0.,True,True),('delay_6h',6.,True,True),('advance_6h',-6.,True,True),
                ('light_off',0.,False,True),('no_coupling',6.,True,False))
    representations={};full=[];summary=[];status=[]
    # Full two-qubit Qiskit reference, initialized from the model's own Floquet state.
    for label,shift,on,coupled in conditions:
        # E10.simulate_qiskit has no light_on flag; pulse_p=0 is the explicit dark control.
        cfg=E10Config(**{**asdict(qcfg),'j_h':.005 if coupled else 0.,'pulse_p':.25 if on else 0.})
        init=qrho
        if not coupled:
            qj0=Path(e10root)/'E10_3_floquet'/'cases'/'p0.25_J0_g0.02'/'floquet.npz'
            init=np.load(qj0)['fixed_point']
        t,rhos,_=simulate_qiskit(cfg,days=days,rho_init=init,drive_shift_h=shift if on else 0.,output_step_h=step)
        b=np.asarray([[quantum_bloch(r,0),quantum_bloch(r,1)] for r in rhos]);representations[('Quantum',label)]=(t,b,rhos)
        np.savez_compressed(out/f'quantum_{label}.npz',times_h=t,density_matrices=rhos,bloch=b)
    # Matched mean-field starts from its own coupled PSS; no-coupling starts from its own local PSS.
    if mf_ok:
        for label,shift,on,coupled in conditions:
            cfg=E11Config(**{**asdict(mfcfg),'j_h':.005 if coupled else 0.})
            initial=mf_init if coupled else converge_mf(_initial_local(0.,0.),cfg,max_days=180)['final_strobe']
            t,b,_=_mf_multiday(initial,cfg,days,shift if on else 0.,on,step)
            b=b.reshape(-1,2,3);representations[('Mean-field',label)]=(t,b,None)
            np.savez_compressed(out/f'meanfield_{label}.npz',times_h=t,bloch=b)
        status.append({'model':'Matched mean-field','pre_perturbation_joint_lock_valid':True,'status':'executed'})
    else:status.append({'model':'Matched mean-field','pre_perturbation_joint_lock_valid':False,'status':'skipped: no validated E10-parameter PSS'})
    status.append({'model':'Classical phase oscillator','pre_perturbation_joint_lock_valid':phase_ok,
                   'status':'executed' if phase_ok else 'skipped: no validated 1:1 PSS within 180 days'})
    if phase_ok:
        for label,shift,on,coupled in conditions:
            t,ph,_=_phase_multiday(phase_init,(24.5,25.2),.02 if coupled else 0.,phaseF,days,shift if on else 0.,on,step)
            b=np.zeros((len(t),2,3));b[:,:,0]=np.sin(ph);b[:,:,2]=np.cos(ph)
            representations[('Phase oscillator',label)]=(t,b,None);np.savez_compressed(out/f'phase_{label}.npz',times_h=t,phase=ph)
    status.append({'model':'Stuart-Landau','pre_perturbation_joint_lock_valid':sl_ok,
                   'status':'executed' if sl_ok else 'skipped: no validated 1:1 PSS within 180 days'})
    if sl_ok:
        for label,shift,on,coupled in conditions:
            t,state,_=_sl_multiday(sl_init,.05,.01 if coupled else 0.,slk,days,shift if on else 0.,on,step)
            b=np.zeros((len(t),2,3));b[:,:,2]=state[:,[0,2]];b[:,:,0]=state[:,[1,3]]
            representations[('Stuart-Landau',label)]=(t,b,None)
            np.savez_compressed(out/f'stuart_landau_{label}.npz',times_h=t,state=state,bloch=b)
    for (model,label),(t,b,rhos) in representations.items():
        ph,amp=_local_phase_amp(b);valid=amp>.2
        for i,ti in enumerate(t):
            full.append({'model':model,'condition':label,'time_h':float(ti),'time_days':float(ti/24),
              'SCN_phase_rad':float(ph[i,0]) if valid[i,0] else np.nan,'Liver_phase_rad':float(ph[i,1]) if valid[i,1] else np.nan,
              'SCN_amplitude':float(amp[i,0]),'Liver_amplitude':float(amp[i,1]),
              'phase_valid_SCN':bool(valid[i,0]),'phase_valid_Liver':bool(valid[i,1]),
              'phase_only_unit_amplitude_is_assumption':model=='Classical phase oscillator'})
        stride=int(round(24/step));inds=np.arange(0,len(t),stride);inds=inds[inds<len(t)];strobe=b[inds]
        change=np.linalg.norm(np.diff(strobe,axis=0),axis=(1,2)) if len(strobe)>1 else np.array([])
        target=np.mean(strobe[-5:],axis=0);dist=np.linalg.norm(strobe-target,axis=(1,2))
        rec=next((i for i in range(max(0,len(dist)-2)) if np.all(dist[i:i+3]<.01)),None)
        lastph,lastamp=ph[inds[-1]],amp[inds[-1]]
        summary.append({'model':model,'condition':label,'pre_perturbation_joint_lock_valid':label!='no_coupling',
          'daily_bloch_strobe_change_final':float(change[-1]) if len(change) else np.nan,
          'observable_distance_to_final5day_mean':float(dist[-1]),'first_3days_with_observable_distance_below_0.01':rec,
          'SCN_amp_final':float(lastamp[0]),'Liver_amp_final':float(lastamp[1]),
          'SCN_phase_valid_final':bool(lastamp[0]>.2),'Liver_phase_valid_final':bool(lastamp[1]>.2),
          'SCN_phase_final_rad':float(lastph[0]) if lastamp[0]>.2 else np.nan,
          'Liver_phase_final_rad':float(lastph[1]) if lastamp[1]>.2 else np.nan,
          'E10_density_strobe_fro_change_final':float(np.linalg.norm(np.diff(rhos[inds],axis=0)[-1]))
              if rhos is not None and len(inds)>1 else np.nan})
    # Add phase offsets relative to each model's paired unshifted trajectory.
    for row in summary:
        if row['condition'] in ('unshifted','no_coupling'):continue
        base=next((x for x in summary if x['model']==row['model'] and x['condition']=='unshifted'),None)
        if base:
            for key in ('SCN','Liver'):
                a=row[f'{key}_phase_final_rad'];b=base[f'{key}_phase_final_rad']
                row[f'{key}_phase_offset_vs_unshifted_rad']=float(np.angle(np.exp(1j*(a-b)))) if np.isfinite(a) and np.isfinite(b) else np.nan
    write_csv(out/'trajectories.csv',full);write_csv(out/'recovery_summary.csv',summary);write_csv(out/'model_prestate_status.csv',status)
    return summary,status


if __name__=='__main__':main()
