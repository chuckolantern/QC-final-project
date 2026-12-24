"""E12 biological phase-marker benchmark for Q, mean-field, phase and SL models."""
from __future__ import annotations
from dataclasses import asdict
from pathlib import Path
import csv, json, math, time
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares, root

from .e10 import E10Config, hamiltonian, _global_jumps, liouvillian, fixed_point_from_map, simulate_qiskit, bloch
from .e11 import (E11Config, converge_mf, period_step, mf_rhs, phase_rhs,
                  integrate_mf_period, _phase_period_map, sl_rhs, _sl_map, converge_sl, _initial_local,
                  connected_correlations, correlation_correction, density_metrics)

PERIODS=(24.5,25.2); DRIVE=24.; WIDTH=.5; THRESHOLD=.2
RAW_ROWS=[
 ('SCN','baseline',0,30.804,.852,4,4),('SCN','advance6',1,47.081,1.396,6,6),
 ('SCN','advance6',6,24.433,.624,4,4),('SCN','delay6',1,36.293,.230,5,5),
 ('SCN','delay6',6,36.6043,.608,4,4),('Liver','baseline',0,41.733,.5043,4,4),
 ('Liver','advance6',1,41.9056,1.186,6,6),('Liver','advance6',6,36.72224,.5989,6,6),
 ('Liver','delay6',1,41.047,.164,5,5),('Liver','delay6',6,25.4667,1.1549,4,4)]

def wrap24(x):return (np.asarray(x)+12.)%24.-12.
def wrap_rad(x):return np.angle(np.exp(1j*np.asarray(x)))
def write_csv(path,rows):
    rows=list(rows)
    if not rows:return
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
def read_csv(path):
    with Path(path).open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def save_json(path,value):Path(path).write_text(json.dumps(value,indent=2,ensure_ascii=False)+'\n')

def write_biological_data(out):
    raw=[dict(tissue=t,protocol=p,day=d,mean_peak_time_h=m,SEM_h=s,rhythmic_samples=n,attempted_samples=a)
         for t,p,d,m,s,n,a in RAW_ROWS]
    write_csv(out/'biological_data_raw.csv',raw)
    base={t:next(r for r in raw if r['tissue']==t and r['protocol']=='baseline') for t in ('SCN','Liver')}
    proc=[]
    for protocol in ('delay6','advance6'):
        for day in (0,1,6):
            r={'protocol':protocol,'day':day}
            for tissue in ('SCN','Liver'):
                if day==0:
                    r[f'{tissue}_shift_h']=0.;r[f'{tissue}_shift_SEM_h']=0.;r[f'{tissue}_mean_peak_time_h']=base[tissue]['mean_peak_time_h']
                else:
                    q=next(x for x in raw if x['tissue']==tissue and x['protocol']==protocol and x['day']==day)
                    delta=float(wrap24(q['mean_peak_time_h']-base[tissue]['mean_peak_time_h']))
                    sem=math.hypot(q['SEM_h'],base[tissue]['SEM_h'])
                    r[f'{tissue}_shift_h']=delta;r[f'{tissue}_shift_SEM_h']=sem;r[f'{tissue}_mean_peak_time_h']=q['mean_peak_time_h']
            proc.append(r)
    write_csv(out/'biological_phase_shifts.csv',proc)
    return raw,proc

def _phase_from_bloch(b):
    x,y,z=np.asarray(b,float);return math.atan2(x,z),math.hypot(x,z)
def _model_shift(phi,phi0):return float(wrap24(-24.*float(wrap_rad(phi-phi0))/(2*np.pi)))

def _solve_periodic_map(mapfn,initial,angular=False,tol=1e-8):
    initial=np.asarray(initial,float)
    def diff(z):
        d=np.asarray(mapfn(z))-z
        return wrap_rad(d) if angular else d
    sol=root(diff,initial,method='hybr',options={'xtol':tol,'maxfev':100})
    y=np.asarray(sol.x,float);res=float(np.linalg.norm(diff(y)))
    base=np.asarray(mapfn(y));jac=np.zeros((len(y),len(y)));eps=1e-6
    for i in range(len(y)):
        yp=y.copy();yp[i]+=eps;d=(np.asarray(mapfn(yp))-base)/eps
        if angular:d=wrap_rad(d)
        jac[:,i]=d
    rho=float(np.max(abs(np.linalg.eigvals(jac))))
    return {'state':y,'converged':bool(sol.success and res<1e-7 and rho<1.-1e-7),
            'solver_success':bool(sol.success),'residual':res,'spectral_radius':rho,
            'iterations':int(getattr(sol,'nfev',-1)),'message':str(sol.message)}

def _mf_fast_step(y,cfg,t0,shift,dt=.25):
    """Fixed-step RK4 map for optimizer searches; final predictions use DOP853."""
    n=int(round(DRIVE/dt));h=DRIVE/n;z=np.asarray(y,float).copy()
    for q in range(n):
        t=t0+q*h
        k1=mf_rhs(t+h*0.5,z,cfg,drive_shift_h=shift,light_on=True)
        k2=mf_rhs(t+h*0.5,z+h*k1/2,cfg,drive_shift_h=shift,light_on=True)
        k3=mf_rhs(t+h*0.5,z+h*k2/2,cfg,drive_shift_h=shift,light_on=True)
        k4=mf_rhs(t+h*(1.-1e-10),z+h*k3,cfg,drive_shift_h=shift,light_on=True)
        z+=h*(k1+2*k2+2*k3+k4)/6
    return z

def _q_operators(p,j,gamma):
    cfg=E10Config(period_scn_h=PERIODS[0],period_liver_h=PERIODS[1],drive_period_h=DRIVE,
                  j_h=float(j),pulse_p=float(p),pulse_width_h=WIDTH,gamma_liver_h=float(gamma),dt_h=.1,output_step_h=.1)
    H=hamiltonian(cfg);rate=-math.log1p(-float(p))/WIDTH
    Lon=liouvillian(H,_global_jumps(rate,gamma,0.));Loff=liouvillian(H,_global_jumps(0.,gamma,0.))
    Uon=expm(Lon*.1);Uoff=expm(Loff*.1)
    F0=expm(Loff*(DRIVE-WIDTH))@expm(Lon*WIDTH)
    vals,rho,diag=fixed_point_from_map(F0)
    if not diag['physical_fixed_point'] or not diag['unique_attractor']:
        raise RuntimeError('baseline quantum Floquet state is not a unique physical fixed point')
    return cfg,Lon,Loff,Uon,Uoff,rho,diag

def _q_local(rho,q):return bloch(rho,q)
def _q_prediction(p,j,gamma,shift,days=(1,6),return_trajectory=False):
    cfg,Lon,Loff,Uon,Uoff,rho0,diag=_q_operators(p,j,gamma)
    bs0=np.array([_q_local(rho0,q) for q in (0,1)])
    phases0=np.array([_phase_from_bloch(b)[0] for b in bs0]);amps0=np.array([_phase_from_bloch(b)[1] for b in bs0])
    nsteps=int(max(days)*DRIVE/.1);v=rho0.reshape(-1,order='F');records=[]
    for step in range(nsteps+1):
        t=step*.1
        if step%int(DRIVE/.1)==0 and step//int(DRIVE/.1) in days:
            rho=v.reshape(4,4,order='F');bs=np.array([_q_local(rho,q) for q in (0,1)])
            out={}
            for i,tissue in enumerate(('SCN','Liver')):
                phi,amp=_phase_from_bloch(bs[i]);out[tissue]={'shift_h':_model_shift(phi,phases0[i]),'amp':amp,'valid':amp>THRESHOLD}
            records.append((step//int(DRIVE/.1),out,rho.copy()))
        if step==nsteps:break
        mid=t+.05;active=((mid-shift)%DRIVE)<WIDTH
        v=(Uon if active else Uoff)@v
        if return_trajectory and (step+1)%5==0:
            rho=v.reshape(4,4,order='F');bs=np.array([_q_local(rho,q) for q in (0,1)])
            records.append(('trajectory',(step+1)*.1,bs,rho.copy()))
    result={rec[0]:rec[1] for rec in records if isinstance(rec[0],int)}
    if return_trajectory:return result,records,rho0,diag
    return result,diag

def _mf_prediction(p,j,gamma,shift,days=(1,6),max_days=240,fast=False):
    cfg=E11Config(period_scn_h=PERIODS[0],period_liver_h=PERIODS[1],drive_period_h=DRIVE,
                  pulse_width_h=WIDTH,pulse_p=float(p),j_h=float(j),gamma_liver_h=float(gamma),
                  output_step_h=.1,rtol=2e-9,atol=2e-11,convergence_tol=1e-7,max_days=max_days)
    stepfn=(lambda z,sh,t0:_mf_fast_step(z,cfg,t0,sh)) if fast else (lambda z,sh,t0:period_step(z,cfg,t0=t0,shift=sh,light_on=True))
    pre=_solve_periodic_map(lambda z:stepfn(z,0.,0.),_initial_local(0.,0.))
    pre['final_strobe']=pre['state'];pre['days']=pre['iterations']
    b0=pre['final_strobe'].reshape(2,3);phase0=np.array([_phase_from_bloch(b)[0] for b in b0])
    if not pre['converged']:
        return {d:{t:{'shift_h':0.,'amp':0.,'valid':False} for t in ('SCN','Liver')} for d in days},pre
    y=pre['final_strobe'].copy();out={}
    if 0 in days:out[0]={t:{'shift_h':0.,'amp':_phase_from_bloch(b0[i])[1],'valid':_phase_from_bloch(b0[i])[1]>THRESHOLD} for i,t in enumerate(('SCN','Liver'))}
    for d in range(1,max(days)+1):
        y=stepfn(y,shift,(d-1)*DRIVE)
        if d in days:
            b=y.reshape(2,3);z={}
            for i,tissue in enumerate(('SCN','Liver')):
                phi,amp=_phase_from_bloch(b[i]);z[tissue]={'shift_h':_model_shift(phi,phase0[i]),'amp':amp,'valid':amp>THRESHOLD}
            out[d]=z
    return out,pre

def _phase_prediction(K,F,shift,days=(1,6),max_days=240):
    pre=_solve_periodic_map(lambda z:_phase_period_map(z,PERIODS,K,F,drive_period=DRIVE,width=WIDTH,shift=0.,light_on=True,t0=0.),np.array([0.,0.]),angular=True)
    y=pre['state'];pre['days']=pre['iterations'];pre['strobe']=y.copy()
    if not pre['converged']:
        return {d:{t:{'shift_h':0.,'amp':0.,'valid':False} for t in ('SCN','Liver')} for d in days},pre
    phase0=y.copy();out={}
    if 0 in days:out[0]={t:{'shift_h':0.,'amp':1.,'valid':True} for t in ('SCN','Liver')}
    for d in range(1,max(days)+1):
        y=_phase_period_map(y,PERIODS,K,F,drive_period=DRIVE,width=WIDTH,shift=shift,light_on=True,t0=(d-1)*DRIVE)
        if d in days:
            out[d]={t:{'shift_h':_model_shift(y[i],phase0[i]),'amp':1.,'valid':True} for i,t in enumerate(('SCN','Liver'))}
    return out,pre

def _sl_prediction(p,K,mu,shift,days=(1,6),max_days=240):
    k=-math.log1p(-float(p))/WIDTH
    pre=_solve_periodic_map(lambda z:_sl_map(z,mu,mu,PERIODS,K,k,t0=0.,drive_period=DRIVE,width=WIDTH,shift=0.,light_on=True),np.array([1.,0.,1.,0.]))
    pre['final_strobe']=pre['state'];pre['days']=pre['iterations']
    if not pre['converged']:
        return {d:{t:{'shift_h':0.,'amp':0.,'valid':False} for t in ('SCN','Liver')} for d in days},pre
    y=pre['final_strobe'].copy();w0=np.array([y[0]+1j*y[1],y[2]+1j*y[3]])
    phase0=np.angle(w0);out={}
    if 0 in days:out[0]={t:{'shift_h':0.,'amp':abs(w0[i]),'valid':abs(w0[i])>THRESHOLD} for i,t in enumerate(('SCN','Liver'))}
    for d in range(1,max(days)+1):
        y=_sl_map(y,mu,mu,PERIODS,K,k,t0=(d-1)*DRIVE,drive_period=DRIVE,width=WIDTH,shift=shift,light_on=True)
        if d in days:
            w=np.array([y[0]+1j*y[1],y[2]+1j*y[3]]);z={}
            for i,tissue in enumerate(('SCN','Liver')):
                amp=abs(w[i]);z[tissue]={'shift_h':_model_shift(np.angle(w[i]),phase0[i]),'amp':amp,'valid':amp>THRESHOLD}
            out[d]=z
    return out,pre

def predict(model,params,protocol,days=(1,6),max_days=240,fast=False):
    shift=6. if protocol=='delay6' else -6.
    if model=='Q':return _q_prediction(*params,shift,days=days)[0]
    if model=='MF':return _mf_prediction(*params,shift,days=days,max_days=max_days,fast=fast)[0]
    if model=='P':return _phase_prediction(*params,shift,days=days,max_days=max_days)[0]
    if model=='SL':return _sl_prediction(*params,shift,days=days,max_days=max_days)[0]
    raise ValueError(model)

def _flat_predictions(pred,days=(1,6)):
    vals=[];valid=[];amps=[]
    for tissue in ('SCN','Liver'):
        for day in days:
            x=pred[day][tissue];vals.append(x['shift_h']);valid.append(x['valid']);amps.append(x['amp'])
    return np.asarray(vals,float),np.asarray(valid,bool),np.asarray(amps,float)

def _targets(proc,protocol):
    z=next(x for x in proc if x['protocol']==protocol and int(x['day'])==1)
    y=next(x for x in proc if x['protocol']==protocol and int(x['day'])==6)
    obs=np.array([z['SCN_shift_h'],y['SCN_shift_h'],z['Liver_shift_h'],y['Liver_shift_h']],float)
    sem=np.array([z['SCN_shift_SEM_h'],y['SCN_shift_SEM_h'],z['Liver_shift_SEM_h'],y['Liver_shift_SEM_h']],float)
    return obs,sem

def _protocol_cov(proc,protocol):
    # Order is SCN day1/day6, Liver day1/day6; shared baseline mean induces within-tissue covariance.
    s0={t:float(s) for t,p,d,m,s,n,a in RAW_ROWS if p=='baseline'}
    s1={t:float(s) for t,p,d,m,s,n,a in RAW_ROWS if p==protocol and d==1}
    s6={t:float(s) for t,p,d,m,s,n,a in RAW_ROWS if p==protocol and d==6}
    cov=np.zeros((4,4))
    for off,t in ((0,'SCN'),(2,'Liver')):
        cov[off,off]=s0[t]**2+s1[t]**2;cov[off+1,off+1]=s0[t]**2+s6[t]**2
        cov[off,off+1]=cov[off+1,off]=s0[t]**2
    return cov

BOUNDS={'Q':([.01,0.,.001],[.6,.05,.1]),'MF':([.01,0.,.001],[.6,.05,.1]),
        'P':([0.,.001],[.05,2.]),'SL':([.01,0.,.001],[.6,.05,.1])}
STARTS={'Q':[[.25,.005,.02],[.12,.02,.05],[.45,.035,.008]],
        'MF':[[.25,.005,.02],[.12,.02,.05],[.45,.035,.008]],
        'P':[[.01,.35],[.025,.8],[.045,.15]],
        'SL':[[.25,.005,.05],[.12,.02,.02],[.45,.035,.08]]}

def fit_model(model,proc,max_nfev=28,max_days=240):
    obs,_=_targets(proc,'delay6');cov=_protocol_cov(proc,'delay6');L=np.linalg.cholesky(cov);cache={};summaries=[]
    def raw(x):
        key=tuple(np.round(np.asarray(x,float),9))
        if key not in cache:
            try:cache[key]=predict(model,key,'delay6',max_days=max_days,fast=(model=='MF'))
            except (RuntimeError,ValueError,FloatingPointError):cache[key]=None
        return cache[key]
    def residual(x):
        pred=raw(x)
        if pred is None:return np.ones(4)*30.
        y,valid,amps=_flat_predictions(pred)
        err=wrap24(y-obs)
        # Invalid phase gets a smooth, explicit feasibility penalty and is never dropped.
        for i in range(4):
            if not valid[i]:err[i]=12.+max(0.,THRESHOLD-amps[i])*60.
        return np.linalg.solve(L,err)
    lo,hi=map(np.asarray,BOUNDS[model]);best=None
    for i,x0 in enumerate(STARTS[model]):
        t0=time.perf_counter()
        opt=least_squares(residual,np.clip(x0,lo+1e-8,hi-1e-8),bounds=(lo,hi),max_nfev=max_nfev,
                          ftol=1e-5,xtol=1e-5,gtol=1e-5,x_scale='jac')
        rec={'model':model,'start_id':i,'initial':list(x0),'params':opt.x.tolist(),'cost':float(opt.cost),
             'weighted_residual_norm':float(np.linalg.norm(opt.fun)),'nfev':int(opt.nfev),
             'success':bool(opt.success),'message':str(opt.message),'runtime_seconds':time.perf_counter()-t0,
             'at_lower_boundary':[bool(abs(v-l)<1e-5) for v,l in zip(opt.x,lo)],
             'at_upper_boundary':[bool(abs(v-h)<1e-5) for v,h in zip(opt.x,hi)]}
        summaries.append(rec)
        if best is None or rec['cost']<best['cost']:best=rec
    return best,summaries

def compare_predictions(model,params,proc,protocol):
    obs,sem=_targets(proc,protocol);pred=predict(model,params,protocol)
    y,valid,amps=_flat_predictions(pred);err=wrap24(y-obs)
    cov=np.diag(sem**2)
    cov=_protocol_cov(proc,protocol)
    weighted=float(np.sqrt(np.mean(np.linalg.solve(np.linalg.cholesky(cov),err)**2)))
    rows=[]
    for i,(tissue,day) in enumerate((('SCN',1),('SCN',6),('Liver',1),('Liver',6))):
        rows.append({'model':model,'protocol':protocol,'tissue':tissue,'day':day,'observed_shift_h':obs[i],
          'observed_sem_h':sem[i],'predicted_shift_h':y[i],'circular_error_h':err[i],
          'valid_amplitude':bool(valid[i]),'predicted_amplitude':amps[i],
          'is_calibration':protocol=='delay6'})
    metrics={'model':model,'protocol':protocol,'rmse_h':float(np.sqrt(np.mean(err**2))),
      'mae_h':float(np.mean(abs(err))),'uncertainty_weighted_rmse':weighted,
      'all_phases_valid':bool(valid.all()),'max_abs_error_h':float(np.max(abs(err)))}
    return rows,metrics,pred

def run_uncalibrated(out,raw,proc):
    params={'Q':(.25,.005,.02),'MF':(.25,.005,.02),'P':(.02,.6818432373746349),
            'SL':(.25,.01,.05)}
    rows=[];metrics=[]
    for model,x in params.items():
        for protocol in ('delay6','advance6'):
            try:r,m,_=compare_predictions(model,x,proc,protocol);rows+=r;metrics.append(m)
            except Exception as e:metrics.append({'model':model,'protocol':protocol,'error':str(e)})
    write_csv(out/'uncalibrated_predictions.csv',rows);write_csv(out/'uncalibrated_metrics.csv',metrics)
    save_json(out/'uncalibrated_parameters.json',{k:list(v) for k,v in params.items()})
    return rows,metrics

def _save_qiskit_validation(out,params,protocols=('delay6','advance6')):
    p,j,g=params;rows=[]
    for protocol in protocols:
        shift=6. if protocol=='delay6' else -6.
        cfg,Lon,Loff,Uon,Uoff,rho0,diag=_q_operators(p,j,g)
        exact,_,_,_=_q_prediction(p,j,g,shift,return_trajectory=True)
        for dt in (.1,.05,.025):
            qcfg=E10Config(period_scn_h=PERIODS[0],period_liver_h=PERIODS[1],drive_period_h=DRIVE,
              j_h=j,pulse_p=p,pulse_width_h=WIDTH,gamma_liver_h=g,dt_h=dt,output_step_h=.1,seed=2026)
            tt,rhos,_=simulate_qiskit(qcfg,days=6,rho_init=rho0,drive_shift_h=shift,output_step_h=.1)
            for day in (1,6):
                idx=int(round(day*DRIVE/.1));qr=rhos[idx]
                # Exact trajectory independently propagated with matrix exponentials from the same PSS.
                v=rho0.reshape(-1,order='F')
                for step in range(idx):
                    active=(((step*.1+.05-shift)%DRIVE)<WIDTH)
                    v=(Uon if active else Uoff)@v
                er=v.reshape(4,4,order='F')
                rows.append({'protocol':protocol,'day':day,'qiskit_dt_h':dt,'max_density_abs_error':float(np.max(abs(qr-er))),
                  'trace_abs_error':float(abs(np.trace(qr)-1)),'hermiticity_fro_error':float(np.linalg.norm(qr-qr.conj().T)),
                  'minimum_eigenvalue':float(np.linalg.eigvalsh((qr+qr.conj().T)/2).min()),'floquet_fixed_residual':diag['fixed_residual']})
    write_csv(out/'qiskit_validation.csv',rows);return rows

def run_correlations(out,params_by_model,protocols=('delay6','advance6')):
    rows=[]
    for label,params in params_by_model.items():
        p,j,g=params
        for protocol in protocols:
            shift=6. if protocol=='delay6' else -6.
            _,rec,_,_=_q_prediction(p,j,g,shift,return_trajectory=True)
            qtraj={round(float(r[1]),8):(r[2],r[3]) for r in rec if r[0]=='trajectory'}
            cfg=E11Config(period_scn_h=PERIODS[0],period_liver_h=PERIODS[1],drive_period_h=DRIVE,
                pulse_width_h=WIDTH,pulse_p=p,j_h=j,gamma_liver_h=g,output_step_h=.5)
            mfpre=_solve_periodic_map(lambda z:period_step(z,cfg,t0=0.,shift=0.,light_on=True),_initial_local(0.,0.));y=mfpre['state'];mftraj={}
            if mfpre['converged']:
                for day in range(1,7):
                    tt,bb=integrate_mf_period(y,cfg,t0=(day-1)*DRIVE,shift=shift,light_on=True,output_step=.5)
                    y=bb[-1]
                    for k,(ti,bi) in enumerate(zip(tt,bb)):
                        if day>1 and k==0:continue
                        mftraj[round(float(ti),8)]=bi.reshape(2,3)
            for t,(b,rho) in qtraj.items():
                c=connected_correlations(rho);fc=correlation_correction(rho,j);dm=density_metrics(rho)
                mf=mftraj.get(t);difference=float(np.linalg.norm(b-mf)) if mf is not None else np.nan
                rows.append({'parameter_set':label,'protocol':protocol,'time_h':t,'time_days':t/24.,
                  'correlation_fro_norm':float(np.linalg.norm(c)),'correction_norm':float(np.linalg.norm(fc)),
                  'quantum_meanfield_bloch_difference':difference,'meanfield_prestate_converged':bool(mfpre['converged']),
                  'concurrence':dm['concurrence'],'scn_local_purity':dm['scn_local_purity'],
                  'liver_local_purity':dm['liver_local_purity'],'global_purity':dm['global_purity'],
                  'mutual_information_bits':dm['mutual_information_bits'],
                  'scn_amp':math.hypot(b[0,0],b[0,2]),'liver_amp':math.hypot(b[1,0],b[1,2]),
                  **{f'C_{a}{bb}':float(c[i,k]) for i,a in enumerate('xyz') for k,bb in enumerate('xyz')},
                  **{f'f_corr_{i}':float(x) for i,x in enumerate(fc)}})
    write_csv(out/'correlation_diagnostics.csv',rows);return rows

def _prestate_check(model,params):
    initials=((0.,0.),(np.pi/2,np.pi/2),(np.pi,-np.pi/2));out=[]
    if model=='Q':
        p,j,g=params;diag=_q_operators(p,j,g)[-1]
        return [{'model':'Q','initial_id':'Floquet spectrum','converged':diag['unique_attractor'],
                 'fixed_residual':diag['fixed_residual'],'spectral_radius':diag['subleading_abs_eigenvalue']}]
    for idx,(ps,pl) in enumerate(initials):
        if model=='MF':
            cfg=E11Config(period_scn_h=PERIODS[0],period_liver_h=PERIODS[1],drive_period_h=DRIVE,pulse_width_h=WIDTH,
                pulse_p=params[0],j_h=params[1],gamma_liver_h=params[2])
            check=_solve_periodic_map(lambda z:period_step(z,cfg,t0=0.,shift=0.,light_on=True),_initial_local(ps,pl))
        elif model=='P':
            check=_solve_periodic_map(lambda z:_phase_period_map(z,PERIODS,params[0],params[1],drive_period=DRIVE,width=WIDTH,shift=0.,t0=0.),np.array([ps,pl]),angular=True)
        else:
            p,K,mu=params;k=-math.log1p(-p)/WIDTH;y0=np.array([np.cos(ps),np.sin(ps),np.cos(pl),np.sin(pl)])
            check=_solve_periodic_map(lambda z:_sl_map(z,mu,mu,PERIODS,K,k,t0=0.,drive_period=DRIVE,width=WIDTH),y0)
        out.append({'model':model,'initial_id':idx,'converged':check['converged'],'fixed_residual':check['residual'],
                    'spectral_radius':check['spectral_radius'],'solver_success':check['solver_success']})
    return out

def run(root,max_nfev=12):
    root=Path(root);root.mkdir(parents=True,exist_ok=True)
    raw,proc=write_biological_data(root)
    # The primary paper's Figure 1C defines baseline-relative phases; keep exact table values.
    source_notes={'primary_citation':'Davidson et al., Neurobiology of Aging 29(3), 471-477 (2008), DOI:10.1016/j.neurobiolaging.2006.10.018',
      'primary_url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC1635489/','verified_table':'Table 1 young control columns; values match the prompt transcription',
      'phase_convention':'Methods use the first Per1-luc peak after >24 h in vitro; baseline-group peak was set to zero in Figure 1C. Circular subtraction of Table 1 means reproduces the plotted young-control phase shifts.',
      'limitations':'Group mean explant phase markers, not individual animals or continuous in-vivo trajectories. Shared baseline induces within-tissue covariance; cross-tissue covariance unavailable.',
      'secondary_dataset':'Kiessling et al. JCI 2010 contains phase-resetting trajectories/PS50; precise day-specific Per1 peak means and covariance were not machine-readable from accessible supplement. Not used in fit or holdout.'}
    save_json(root/'source_notes.json',source_notes)
    unc,uncmet=run_uncalibrated(root,raw,proc)
    fits=[];best={};resume_path=root/'fitted_parameters.json'
    if resume_path.exists():
        best=json.loads(resume_path.read_text())
        if (root/'optimizer_runs.csv').exists():fits=read_csv(root/'optimizer_runs.csv')
    else:
        for model in ('Q','MF','P','SL'):
            b,s=fit_model(model,proc,max_nfev=max_nfev)
            best[model]=b['params'];fits.extend(s)
            write_csv(root/'optimizer_runs.csv',fits);save_json(root/'fitted_parameters_partial.json',best)
        write_csv(root/'optimizer_runs.csv',fits);save_json(resume_path,best)
    predictions=[];metrics=[];selected={}
    for model,x in best.items():
        for protocol in ('delay6','advance6'):
            rr,mm,pp=compare_predictions(model,x,proc,protocol);predictions+=rr;metrics.append(mm);selected[(model,protocol)]=pp
    write_csv(root/'predictions.csv',predictions);write_csv(root/'model_metrics.csv',metrics)
    daily=[]
    for model,x in best.items():
        for protocol in ('delay6','advance6'):
            pd=predict(model,x,protocol,days=tuple(range(7)))
            for day,z in pd.items():
                for tissue,v in z.items():daily.append({'model':model,'protocol':protocol,'day':day,'tissue':tissue,
                    'predicted_shift_h':v['shift_h'],'predicted_amplitude':v['amp'],'phase_valid':v['valid']})
    write_csv(root/'prediction_trajectories.csv',daily)
    prestate=[]
    for model,x in best.items():prestate.extend(_prestate_check(model,x))
    write_csv(root/'prestate_validation.csv',prestate)
    # Same-parameter controls isolate correlation closure from refitting effects.
    matched=[]
    for label,ps in [('Q_fit',best['Q']),('MF_fit',best['MF'])]:
        for model in ('Q','MF'):
            for protocol in ('delay6','advance6'):
                rr,mm,_=compare_predictions(model,ps,proc,protocol)
                for z in rr:z['parameter_set']=label;matched.append(z)
    write_csv(root/'matched_parameter_predictions.csv',matched)
    # Predictive uncertainty propagation: draws from summary-mean covariance, not animal-level data.
    rng=np.random.default_rng(20261224);uncrows=[]
    for protocol in ('delay6','advance6'):
        _,sem=_targets(proc,protocol);cov=_protocol_cov(proc,protocol)
        obs,_=_targets(proc,protocol)
        draws=rng.multivariate_normal(obs,cov,size=1000)
        for model in best:
            pred,_v,_a=_flat_predictions(selected[(model,protocol)])
            errs=wrap24(pred[None,:]-draws);rms=np.sqrt(np.mean(errs**2,axis=1))
            uncrows.append({'model':model,'protocol':protocol,'n_summary_uncertainty_draws':1000,
              'rmse_draw_median_h':float(np.median(rms)),'rmse_draw_5pct_h':float(np.quantile(rms,.05)),
              'rmse_draw_95pct_h':float(np.quantile(rms,.95)),
              'interpretation':'summary-statistic uncertainty propagation only; not individual-animal bootstrap'})
    write_csv(root/'summary_uncertainty_sensitivity.csv',uncrows)
    qval=_save_qiskit_validation(root,best['Q'])
    corr=run_correlations(root,{'Q_fit':best['Q'],'MF_fit':best['MF']})
    return {'raw':raw,'processed':proc,'uncalibrated_metrics':uncmet,'best':best,'metrics':metrics,
            'optimizer_runs':fits,'qiskit_validation':qval,'correlations':corr}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--max-nfev',type=int,default=28)
    a=p.parse_args();run(a.root,a.max_nfev)
