"""E8/E9 driven circadian analogue studies with resumable per-run outputs."""

from __future__ import annotations

import csv
from dataclasses import asdict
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
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import DensityMatrix, Pauli, concurrence, partial_trace
from qiskit_aer import AerSimulator

from ..config import Config, Dissipation, InitialState, Model, Simulation
from ..dissipation import channel
from ..model import append_step, preparation
from ..runio import save_run, environment
from ..simulator import Result, time_grid


def restore_error(p: float, initial: InitialState, model: Model, t_h: float):
    """Main-branch reset-to-free-reference channel, copied explicitly for E8/E9."""
    from qiskit_aer.noise import QuantumError
    keep = QuantumCircuit(1); keep.id(0)
    renew = QuantumCircuit(1); renew.reset(0)
    renew.ry(initial.scn_theta, 0); renew.rz(initial.scn_phi, 0)
    renew.ry(2 * math.pi * t_h / model.period_scn_h, 0)
    return QuantumError([(keep, 1 - p), (renew, p)])


def append_local_half(circuit: QuantumCircuit, q: int, omega: float, b: float, dt: float):
    circuit.r(math.hypot(omega, b) * dt / 2, math.atan2(omega, b), q)


def simulate_protocol(config: Config, drive, restore_kappa: float = 0.0,
                      extra_dissipation: Dissipation | None = None) -> Result:
    """Qiskit Aer circuit with midpoint-sampled SCN X drive and optional restoration.

    The unitary Hamiltonian uses local-drive half / XX+ZZ / local-drive half.
    Main-branch restoration is applied after each unitary dt. Optional E1-E7
    Lindblad channels are symmetrically split around the unitary step.
    """
    if restore_kappa < 0:
        raise ValueError("restore_kappa must be nonnegative")
    diss = extra_dissipation or Dissipation()
    sim = config.simulation
    times = time_grid(sim.duration_h, sim.output_step_h)
    circuit = preparation(config.initial)
    circuit.save_density_matrix(label="rho_0")
    count_total = 0
    omega1 = 2 * math.pi / config.model.period_scn_h
    omega2 = 2 * math.pi / config.model.period_liver_h
    for out_i in range(1, len(times)):
        interval = times[out_i] - times[out_i - 1]
        count = max(1, math.ceil(interval / sim.max_step_h - 1e-12))
        dt = interval / count
        for k in range(count):
            t0 = times[out_i - 1] + k * dt
            tm = t0 + dt / 2
            b1 = float(drive(tm))
            if diss.active and sim.trotter_order == 2:
                circuit.append(channel(diss, dt / 2), [0, 1])
            append_local_half(circuit, 0, omega1, b1, dt)
            append_local_half(circuit, 1, omega2, 0.0, dt)
            circuit.rxx(2 * config.model.j_x_per_h * dt, 0, 1)
            circuit.rzz(2 * config.model.j_z_per_h * dt, 0, 1)
            append_local_half(circuit, 0, omega1, b1, dt)
            append_local_half(circuit, 1, omega2, 0.0, dt)
            if diss.active:
                circuit.append(channel(diss, dt / 2 if sim.trotter_order == 2 else dt), [0, 1])
            if restore_kappa > 0:
                p = 1 - math.exp(-restore_kappa * dt)
                circuit.append(restore_error(p, config.initial, config.model, t0 + dt).to_instruction(), [0])
        count_total += count
        circuit.save_density_matrix(label=f"rho_{out_i}")
    backend = AerSimulator(method="density_matrix", device="CPU", max_parallel_threads=1)
    compiled = transpile(circuit, backend, optimization_level=0, seed_transpiler=sim.seed)
    result = backend.run(compiled, shots=1, seed_simulator=sim.seed).result()
    if not result.success:
        raise RuntimeError(str(result.status))
    snapshots = result.data(0)
    matrices = np.stack([np.asarray(snapshots[f"rho_{i}"]) for i in range(len(times))])
    bloch = np.empty((len(times), 2, 3))
    for it, matrix in enumerate(matrices):
        rho = DensityMatrix(matrix)
        for q in (0, 1):
            reduced = partial_trace(rho, [1 - q])
            bloch[it, q] = [reduced.expectation_value(Pauli(a)).real for a in "XYZ"]
    trace = np.abs(np.trace(matrices, axis1=1, axis2=2) - 1)
    herm = np.max(np.abs(matrices - matrices.conj().transpose(0, 2, 1)), axis=(1, 2))
    eig = np.linalg.eigvalsh(matrices)
    purity = np.einsum("tij,tji->t", matrices, matrices).real
    if max(trace.max(), herm.max(), -eig.min()) > 1e-8:
        raise RuntimeError("invalid density matrix in driven simulation")
    return Result(times, matrices, bloch, purity, eig[:, 0], trace, herm, compiled.depth(), count_total)


def quantum_phase(bloch: np.ndarray):
    x, y, z = bloch[..., 0], bloch[..., 1], bloch[..., 2]
    amp = np.hypot(x, z)
    return np.unwrap(np.arctan2(x, z)), amp, np.linalg.norm(bloch, axis=-1), y


def peak_phase_shift(t, control, pulse, period_h, min_amplitude=0.15):
    from scipy.signal import find_peaks
    def peaks(s):
        ix, _ = find_peaks(s, prominence=min_amplitude * 0.25, distance=max(1, int(period_h * .55 / (t[1]-t[0]))))
        return t[ix], s[ix]
    pc, hc = peaks(control); pp, hp = peaks(pulse)
    if len(pc) == 0 or len(pp) == 0 or min(hc.max(initial=0), hp.max(initial=0)) < min_amplitude:
        return np.nan, False
    # Pair the final available peaks after the intervention, minimizing phase ambiguity.
    c, p = pc[-1], pp[-1]
    dt_advance = c - p
    return dt_advance, True


def pulse_drive(t, pulse_start, duration, amplitude):
    return amplitude if pulse_start <= t < pulse_start + duration else 0.0


def classical_phase_ode(period_h, duration_h, pulse_start=None, pulse_duration=0.0,
                        amplitude=0.0, theta0=0.0, z_kind="sin"):
    omega = 2 * math.pi / period_h
    t_eval=np.linspace(0,duration_h,int(round(duration_h/.1))+1)
    def rhs(t, y):
        inp = amplitude if pulse_start is not None and pulse_start <= t < pulse_start + pulse_duration else 0.0
        z = math.sin(y[0]) if z_kind == "sin" else math.cos(y[0])
        return [omega + z * inp]
    sol = solve_ivp(rhs, (0, duration_h), [theta0], t_eval=t_eval,
                    max_step=min(.025, max(.002, pulse_duration / 20 if pulse_duration else .025)),
                    rtol=1e-10, atol=1e-12)
    return sol.t, np.unwrap(sol.y[0])


def stuart_landau(period_h, duration_h, pulse_start=None, pulse_duration=0.0,
                  forcing=0.0, z0=1.0+0j, mu=1.0, output_step=.1):
    """Independent classical stable-limit-cycle benchmark; forcing is additive X input."""
    omega=2*np.pi/period_h
    times=np.arange(0,duration_h+output_step/2,output_step)
    def rhs(t,y):
        z=y[0]+1j*y[1]
        f=forcing if pulse_start is not None and pulse_start<=t<pulse_start+pulse_duration else 0.0
        dz=(mu+1j*omega-abs(z)**2)*z+f
        return [dz.real,dz.imag]
    sol=solve_ivp(rhs,(0,duration_h),[z0.real,z0.imag],t_eval=times,max_step=min(.025,output_step),
                  rtol=2e-9,atol=2e-11,method="DOP853")
    return sol.t,sol.y[0]+1j*sol.y[1]


def phase_shift_from_arrays(t, control_phase, pulse_phase, at_h):
    i=int(np.argmin(abs(t-at_h)))
    return float(np.angle(np.exp(1j*(pulse_phase[i]-control_phase[i]))))


def classical_pulse_response(period_h, theta0, width, amplitude, kind="phase"):
    """Phase shift after one pulse, with free post-pulse evolution treated analytically."""
    omega=2*np.pi/period_h
    if kind=="phase":
        def rhs(t,y):return [omega+amplitude*math.sin(y[0])]
        sol=solve_ivp(rhs,(0,width),[theta0],rtol=1e-11,atol=1e-13,max_step=min(.01,width/30))
        pulse_phase=sol.y[0,-1]
        control_phase=theta0+omega*width
    else:
        z0=np.exp(1j*theta0)
        def rhs(t,y):
            z=y[0]+1j*y[1];f=amplitude if t < width else 0.0
            dz=(1+1j*omega-abs(z)**2)*z+f
            return [dz.real,dz.imag]
        sol=solve_ivp(rhs,(0,width+10),(z0.real,z0.imag),rtol=1e-10,atol=1e-12,
                      max_step=.02,method="DOP853")
        z=sol.y[0,-1]+1j*sol.y[1,-1]
        pulse_phase=np.angle(z)
        control_phase=theta0+omega*(width+10)
    return float(np.angle(np.exp(1j*(pulse_phase-control_phase))))


def st_profile(t, omega, mu=1.0, forcing=0.0, pulse_start=None, pulse_duration=0.0):
    """Complex Stuart-Landau oscillator with additive real forcing."""
    inp = forcing if pulse_start is not None and pulse_start <= t < pulse_start + pulse_duration else 0.0
    return (mu + 1j * omega - abs(t) ** 2) * t + inp


def classical_coupled_phase(times, periods, coupling, drive_amp=0.0, drive_period=24.0,
                            pulse_amp=0.0, pulse_width=.5, initial_phases=(0.0, 0.0),
                            protocol="sinusoid"):
    w1, w2 = 2 * np.pi / np.asarray(periods)
    def rhs(t, y):
        th1, th2 = y
        if protocol == "pulses":
            active = (t % drive_period) < pulse_width
            inp = pulse_amp if active else 0.0
        elif protocol == "daylight":
            h=t%drive_period
            inp=drive_amp*math.sin(math.pi*(h-7)/12)**2 if 7<=h<19 else 0.0
        else:
            inp = drive_amp * max(0.0, math.sin(2 * math.pi * t / drive_period))
        return [w1 + coupling * math.sin(th2-th1) + math.sin(th1) * inp,
                w2 + coupling * math.sin(th1-th2)]
    sol = solve_ivp(rhs, (times[0], times[-1]), initial_phases, t_eval=times,
                    max_step=.05, rtol=1e-9, atol=1e-11)
    return np.unwrap(sol.y, axis=1).T


def scipy_reference(config: Config, drive, restore_kappa=0.0, t_eval=None, breaks=()):
    """Independent high-accuracy time-dependent Lindblad reference in |liver,SCN> order."""
    from scipy.linalg import expm
    I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex)
    Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1.,-1.]).astype(complex)
    m=config.model; w1=2*np.pi/m.period_scn_h; w2=2*np.pi/m.period_liver_h
    XX=np.kron(X,X); ZZ=np.kron(Z,Z)
    def H(t):
        return (w1/2*np.kron(I,Y)+w2/2*np.kron(Y,I)+m.j_x_per_h*XX+m.j_z_per_h*ZZ
                +float(drive(t))/2*np.kron(I,X))
    def ls(t):
        if restore_kappa<=0:return []
        i=config.initial
        v=np.array([np.cos(i.scn_theta/2),np.sin(i.scn_theta/2)],complex)
        v=np.diag([np.exp(-1j*i.scn_phi/2),np.exp(1j*i.scn_phi/2)])@v
        v=expm(-1j*w1*t*Y/2)@v
        e0=np.array([1,0],complex);e1=np.array([0,1],complex)
        return [np.sqrt(restore_kappa)*np.kron(I,np.outer(v,e0.conj())),
                np.sqrt(restore_kappa)*np.kron(I,np.outer(v,e1.conj()))]
    # Initial pure product vector, same gate order as preparation (RY then RZ).
    def state(theta,phi):
        v=np.array([np.cos(theta/2),np.sin(theta/2)],complex)
        return np.diag([np.exp(-1j*phi/2),np.exp(1j*phi/2)])@v
    a=state(config.initial.liver_theta,config.initial.liver_phi)
    b=state(config.initial.scn_theta,config.initial.scn_phi)
    psi=np.kron(a,b);rho0=np.outer(psi,psi.conj())
    if t_eval is None:t_eval=np.array([0.,config.simulation.duration_h])
    cuts=sorted(set([0.,float(config.simulation.duration_h),*[float(x) for x in breaks if 0<float(x)<config.simulation.duration_h]]))
    current=rho0.reshape(-1,order="F"); collected={0.:rho0}
    for left,right in zip(cuts[:-1],cuts[1:]):
        ts=np.asarray([x for x in t_eval if left < x <= right],float)
        if len(ts)==0:ts=np.array([right])
        def rhs(t,y):
            rho=y.reshape(4,4,order="F");h=H(t);dr=-1j*(h@rho-rho@h)
            for L in ls(t):
                q=L.conj().T@L;dr+=L@rho@L.conj().T-.5*(q@rho+rho@q)
            return dr.reshape(-1,order="F")
        sol=solve_ivp(rhs,(left,right),current,t_eval=ts,rtol=2e-10,atol=2e-12,method="DOP853")
        for x,col in zip(sol.t,sol.y.T):collected[float(x)]=col.reshape(4,4,order="F")
        current=sol.y[:,-1]
    return np.stack([collected[float(x)] for x in t_eval])


def qcfg(period1=24.5, period2=25.2, j=0.0, theta1=0.0, theta2=0.0,
         duration=240.0, output=.5, dt=.1):
    return Config(model=Model(period_scn_h=period1, period_liver_h=period2,
                              j_x_per_h=j, j_z_per_h=j),
                  initial=InitialState(scn_theta=theta1, liver_theta=theta2),
                  simulation=Simulation(duration_h=duration, output_step_h=output,
                                        max_step_h=dt, trotter_order=2))


def atomic_json(path: Path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    tmp.replace(path)


class Store:
    def __init__(self, root: Path, study: str, params: dict):
        self.root = root / study
        self.root.mkdir(parents=True, exist_ok=True)
        self.status_path = self.root / "status.json"
        if not self.status_path.exists():
            atomic_json(self.status_path, {"study": study, "created_utc": datetime.now(timezone.utc).isoformat(),
                                           "parameters": params, "environment": environment(), "runs": {}})
        self.data = json.loads(self.status_path.read_text(encoding="utf-8"))

    def completed(self, name):
        return self.data["runs"].get(name, {}).get("status") == "completed"

    def run(self, name, config, drive, restore, protocol, extras=None):
        if self.completed(name):
            print(f"SKIP completed {name}", flush=True)
            return
        self.data["runs"][name] = {"status": "running", "started": datetime.now(timezone.utc).isoformat(),
                                   "config": asdict(config), "restore_kappa": restore, "protocol": protocol}
        atomic_json(self.status_path, self.data)
        start = time.perf_counter()
        try:
            result = simulate_protocol(config, drive, restore, extras)
            run_dir = self.root / "runs" / name
            if run_dir.exists():
                # An interrupted/incomplete run is isolated under an attempt suffix.
                run_dir = self.root / "runs" / f"{name}_retry{int(time.time())}"
            save_run(result, config, run_dir, protocol)
            self.data["runs"][name] = {"status": "completed", "config": asdict(config),
                                       "restore_kappa": restore, "protocol": protocol,
                                       "runtime_seconds": time.perf_counter()-start,
                                       "output": str(run_dir.relative_to(self.root)),
                                       "density_matrix_sha256": hashlib.sha256((run_dir/"states.npz").read_bytes()).hexdigest()}
            atomic_json(self.status_path, self.data)
            print(f"DONE {name} {self.data['runs'][name]['runtime_seconds']:.1f}s", flush=True)
            return result
        except Exception as exc:
            self.data["runs"][name] = {"status": "failed", "error": repr(exc), "config": asdict(config),
                                       "restore_kappa": restore, "protocol": protocol}
            atomic_json(self.status_path, self.data)
            raise


def run_e8(root: Path, full: bool = True):
    store = Store(root, "E8_prc", {"design": "24 phases; primary A=.1,width=.5,kappa=0/.05; targeted A,width sweep at 8 phases"})
    period, duration, dt, output = 24.5, 7*24.5, .1, .25
    phases = np.arange(24) * 2*np.pi/24
    # Primary phase curve at a weak short pulse, with/without restoration.
    for ip, phase in enumerate(phases):
        theta = float(phase)
        # Free state phase at t=0; pulse at t=0 so each is an independent phase condition.
        for kappa in (0.0, .01, .05, .1):
            cfg = qcfg(period, 25.2, 0.0, theta, 0.0, duration, output, dt)
            name = f"primary_phi{ip:02d}_k{kappa:g}"
            pulse = lambda t: pulse_drive(t, 0.0, .5, .1)
            store.run(f"control_phi{ip:02d}_k{kappa:g}", cfg, lambda t: 0.0, kappa, "matched no-pulse control")
            store.run(name, cfg, pulse, kappa, "rectangular X pulse A=.1 h^-1, width=.5 h at t=0; matched no-pulse control generated analytically as same free evolution")
    if full:
        # Targeted amplitude-duration sensitivity: 8 phases, A={.1,.3,.5}, width={.5,1,2}, kappa={0,.05}.
        for ip in range(8):
            phase = ip * 2*np.pi/8
            theta = float(phase)
            for amp in (.1,.3,.5):
                for width in (.5,1.,2.):
                    for kappa in (0.0,.05):
                        cfg=qcfg(period,25.2,0.0,theta,0.0,duration,output,dt)
                        name=f"sweep_phi{ip:02d}_A{amp:g}_w{width:g}_k{kappa:g}"
                        control_name=f"control_sweep_phi{ip:02d}_k{kappa:g}"
                        store.run(control_name,cfg,lambda t:0.0,kappa,"matched no-pulse control")
                        store.run(name,cfg,lambda t,a=amp,w=width:pulse_drive(t,0.0,w,a),kappa,
                                  f"rectangular X pulse A={amp} h^-1,width={width} h,t=0")


def run_e9(root: Path, duration_days=10):
    store=Store(root,"E9_entrainment",{"quantum_protocols":["24h short pulse","main daylight profile"],"duration_days":duration_days,
                                       "controls":"drive x coupling x restoration full 2^3; three initial phase pairs"})
    period1,period2,drive_period=24.5,25.2,24.0
    duration=duration_days*24.0; output=.5; dt=.1
    initials=[(0.,0.),(np.pi/2,np.pi/2),(-np.pi/2,np.pi/2)]
    # Main short-pulse E8 protocol, pulse at local drive phase 0 once per day.
    for group in range(8):
        drive_on=bool(group & 4); coupling_on=bool(group & 2); restore_on=bool(group & 1)
        for ii,(theta1,theta2) in enumerate(initials):
            cfg=qcfg(period1,period2,.01 if coupling_on else 0.,theta1,theta2,duration,output,dt)
            kappa=.05 if restore_on else 0.
            if drive_on:
                drive=lambda t:pulse_drive(t, (t//drive_period)*drive_period, .5, .3)
                protocol="daily SCN-only rectangular pulse A=.3 h^-1,width=.5 h, Td=24 h"
            else:
                drive=lambda t:0.0; protocol="drive off"
            store.run(f"pulse_G{group}_ic{ii}",cfg,drive,kappa,protocol)
    # Existing smooth daylight input from main: normalized sin^2 daylight window, SCN only.
    for group in range(8):
        drive_on=bool(group&4); coupling_on=bool(group&2); restore_on=bool(group&1)
        for ii,(theta1,theta2) in enumerate(initials[:2]):
            cfg=qcfg(period1,period2,.01 if coupling_on else 0.,theta1,theta2,duration,output,dt)
            def daylight(t, on=drive_on):
                if not on:return 0.
                h=t%24
                return .1*math.sin(math.pi*(h-7)/12)**2 if 7<=h<19 else 0.
            store.run(f"daylight_G{group}_ic{ii}",cfg,daylight,.05 if restore_on else 0.,
                      "main daylight profile g=.1 h^-1, 07:00-19:00 sin^2, SCN only" if drive_on else "daylight off")


def run_e9_sweep(root: Path, duration_days=10):
    """Targeted forcing sweep over coupling, liver detuning and SCN restoration."""
    store=Store(root,"E9_parameter_sweep",{"drive":"daily SCN pulse A=.3 h^-1,width=.5 h,Td=24 h",
        "J_h-1":[0,.005,.01,.02],"liver_period_h":[24.5,25.2,26.0],"kappa_h-1":[0,.05],
        "initial_phase_pairs":[[0,0],["pi/2","pi/2"]],"duration_days":duration_days})
    duration=duration_days*24.0
    for j in (0.0,.005,.01,.02):
        for tl in (24.5,25.2,26.0):
            for kappa in (0.0,.05):
                for ii,theta in enumerate((0.0,np.pi/2)):
                    cfg=qcfg(24.5,tl,j,theta,theta,duration,.5,.1)
                    drive=lambda t:pulse_drive(t,(t//24.0)*24.0,.5,.3)
                    name=f"J{j:g}_Tl{tl:g}_k{kappa:g}_ic{ii}"
                    store.run(name,cfg,drive,kappa,"daily SCN-only rectangular pulse A=.3 h^-1,width=.5 h,Td=24 h")


def run_e9_long(root: Path, duration_days=60):
    """Long-time follow-up for near-locked base-J cases, including no-restore controls."""
    store=Store(root,"E9_long_followup",{"selected_for":"near-lock candidates in 10-day J/detuning sweep",
        "J_h-1":.01,"liver_period_h":[24.5,25.2],"kappa_h-1":[0,.05],
        "initial_phases_rad":[0,"pi/2"],"duration_days":duration_days})
    for tl in (24.5,25.2):
        for kappa in (0.0,.05):
            for ii,theta in enumerate((0.0,np.pi/2)):
                cfg=qcfg(24.5,tl,.01,theta,theta,duration_days*24,.5,.1)
                drive=lambda t:pulse_drive(t,(t//24.0)*24.0,.5,.3)
                store.run(f"J0.01_Tl{tl:g}_k{kappa:g}_ic{ii}_long",cfg,drive,kappa,
                          "60-day daily SCN-only pulse, targeted candidate follow-up")


def load_saved(path: Path):
    with np.load(path / "states.npz") as data:
        return data["times_h"], data["density_matrices"], data["bloch"]


def analyze_e8(root: Path):
    folder=root/"E8_prc"; status=json.loads((folder/"status.json").read_text())
    rows=[]; series={}
    for name,rec in status["runs"].items():
        if rec["status"]!="completed" or not (name.startswith("primary_") or name.startswith("sweep_")):continue
        out=folder/rec["output"]; t,rho,b=load_saved(out); phase,amp,length,y=quantum_phase(b[:,0])
        k=rec["restore_kappa"]
        if name.startswith("primary_"):
            ip=int(name.split("phi")[1].split("_")[0]); control_name=f"control_phi{ip:02d}_k{k:g}"
            tc,_,bc=load_saved(folder/status["runs"][control_name]["output"]); ctl_phase,ctl_amp,_,_=quantum_phase(bc[:,0])
            series[name]=(t,phase,amp,length,y,ctl_phase,ctl_amp)
        else:
            ip=int(name.split("phi")[1].split("_")[0]); cn=f"control_sweep_phi{ip:02d}_k{k:g}"
            _,_,bc=load_saved(folder/status["runs"][cn]["output"]);ctl_phase,ctl_amp,_,_=quantum_phase(bc[:,0])
        # Positive means phase advance: the pulsed state is ahead of the control.
        dp=np.angle(np.exp(1j*(phase-ctl_phase)))
        immediate_i=np.argmin(abs(t-.5));short_i=np.argmin(abs(t-24.5)); long_i=np.argmin(abs(t-t[-1]))
        dt_peak,valid=peak_phase_shift(t,bc[:,0,2],b[:,0,2],24.5)
        pulse_cfg=rec["protocol"]
        if name.startswith("primary_"):
            pulse_amp,pulse_width=.1,.5
        else:
            bits=name.split("_");pulse_amp=float(bits[2][1:]);pulse_width=float(bits[3][1:])
        theta0=ip*2*np.pi/(24 if name.startswith("primary_") else 8)
        classical_short=classical_pulse_response(24.5,theta0,pulse_width,pulse_amp,"phase")
        classical_long=classical_short
        sl_short=classical_pulse_response(24.5,theta0,pulse_width,pulse_amp,"stuart_landau")
        sl_long=sl_short
        rows.append({"run":name,"phi0_rad":float((ip*2*np.pi/(24 if name.startswith('primary') else 8))%(2*np.pi)),
                     "kappa_h-1":k,"pulse":rec["protocol"],"phase_shift_1cycle_rad":float(dp[short_i]),
                     "phase_shift_immediate_rad":float(dp[immediate_i]),
                     "phase_shift_final_rad":float(dp[long_i]),"short_amplitude":float(amp[short_i]),
                     "final_amplitude":float(amp[long_i]),"final_bloch_length":float(length[long_i]),
                     "final_purity":float(np.trace(rho[-1]@rho[-1]).real),"max_abs_y":float(np.max(abs(y))),
                     "peak_advance_h":float(dt_peak) if valid else None,"peak_valid":bool(valid),
                     "phase_valid_immediate":bool(amp[immediate_i]>.15 and ctl_amp[immediate_i]>.15),
                     "phase_valid_tail":bool(amp[long_i]>.15 and ctl_amp[long_i]>.15),
                     "classical_phase_shift_1cycle_rad":classical_short,"classical_phase_shift_final_rad":classical_long,
                     "StuartLandau_phase_shift_1cycle_rad":sl_short,"StuartLandau_phase_shift_final_rad":sl_long})
    with (folder/"summary.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ["run"]);w.writeheader();w.writerows(rows)
    trajectory=[]
    for name,rec in status["runs"].items():
        if rec["status"]!="completed" or not name.startswith("primary_"):continue
        ip=int(name.split("phi")[1].split("_")[0]);k=rec["restore_kappa"]
        t,rho,b=load_saved(folder/rec["output"]);p,a,l,y=quantum_phase(b[:,0])
        cr=status["runs"][f"control_phi{ip:02d}_k{k:g}"];_,_,bc=load_saved(folder/cr["output"]);pc,ac,_,_=quantum_phase(bc[:,0])
        delta=np.angle(np.exp(1j*(p-pc)))
        for i,ti in enumerate(t):
            trajectory.append({"run":name,"phi0_rad":ip*2*np.pi/24,"kappa_h-1":k,"time_h":float(ti),
                "phase_advance_rad":float(delta[i]),"pulse_XZ_amplitude":float(a[i]),
                "control_XZ_amplitude":float(ac[i]),"SCN_bloch_length":float(l[i]),
                "SCN_y":float(y[i]),"SCN_purity":float(np.trace(rho[i]@rho[i]).real)})
    with (folder/"phase_trajectory.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(trajectory[0]));w.writeheader();w.writerows(trajectory)
    return rows


def analyze_e9(root: Path):
    folder=root/"E9_entrainment";status=json.loads((folder/"status.json").read_text()); rows=[]
    for name,rec in status["runs"].items():
        if rec["status"]!="completed":continue
        t,rho,b=load_saved(folder/rec["output"]); ph1,a1,l1,y1=quantum_phase(b[:,0]); ph2,a2,l2,y2=quantum_phase(b[:,1])
        tail=t>=max(0,t[-1]-5*24)
        concurrence_t=np.asarray([concurrence(DensityMatrix(x)) for x in rho])
        def fit_period(phi):
            slope=np.polyfit(t[tail],phi[tail],1)[0]
            return float(2*np.pi/slope) if slope>0 else float("nan")
        # 24 h stroboscopic density-matrix convergence, only meaningful for 24 h-periodic input
        step=int(round(24/(t[1]-t[0])))
        ds=np.linalg.norm(rho[step:]-rho[:-step],axis=(1,2)) if step>0 else np.array([])
        late=ds[-min(len(ds),5*step):] if len(ds) else np.array([])
        per1,per2=fit_period(ph1),fit_period(ph2)
        phase_drive=np.angle(np.exp(1j*(ph1-2*np.pi*t/24)))
        phase_lag=np.angle(np.exp(1j*(ph2-ph1)))
        locked1=bool(a1[tail].mean()>.15 and abs(per1-24)<.15 and np.std(np.unwrap(phase_drive[tail]))<.5)
        phase_drive_liver=np.angle(np.exp(1j*(ph2-2*np.pi*t/24)))
        locked2=bool(a2[tail].mean()>.15 and abs(per2-24)<.15 and np.std(np.unwrap(phase_drive_liver[tail]))<.5)
        initial=(rec["config"]["initial"]["scn_theta"],rec["config"]["initial"]["liver_theta"])
        jq=rec["config"]["model"]["j_x_per_h"]
        if "daily SCN-only" in rec["protocol"]: cp="pulses"; cdrive=0.; cpulse=.3
        elif "main daylight" in rec["protocol"]: cp="daylight"; cdrive=.1; cpulse=0.
        else: cp="off"; cdrive=0.; cpulse=0.
        cph=classical_coupled_phase(t,(24.5,25.2),jq,drive_amp=cdrive,pulse_amp=cpulse,
                                    initial_phases=initial,protocol=cp)
        ctail=t>=max(0,t[-1]-5*24)
        cperiods=[]
        for qi in range(2):
            slope=np.polyfit(t[ctail],cph[ctail,qi],1)[0]
            cperiods.append(float(2*np.pi/slope) if slope>0 else float("nan"))
        rows.append({"run":name,"protocol":rec["protocol"],"J_h-1":jq,
                     "kappa_h-1":rec["restore_kappa"],"duration_h":float(t[-1]),
                     "SCN_period_tail_h":per1,"liver_period_tail_h":per2,
                     "SCN_amp_tail_mean":float(a1[tail].mean()),"liver_amp_tail_mean":float(a2[tail].mean()),
                     "SCN_phase_drive_std_rad":float(np.std(np.unwrap(phase_drive[tail]))),
                     "liver_phase_drive_std_rad":float(np.std(np.unwrap(phase_drive_liver[tail]))),
                     "SCN_Liver_phase_lag_circvar":float(1-abs(np.mean(np.exp(1j*phase_lag[tail])))),
                     "concurrence_max":float(concurrence_t.max()),
                     "concurrence_tail_mean":float(concurrence_t[tail].mean()),
                     "stroboscopic_D_mean_last5":float(np.mean(late)) if len(late) else None,
                     "SCN_lock_operational":locked1,"liver_lock_operational":locked2,
                     "initial_SCN_theta":rec["config"]["initial"]["scn_theta"],
                     "initial_liver_theta":rec["config"]["initial"]["liver_theta"],
                     "classical_K12_h-1":jq,"classical_SCN_period_tail_h":cperiods[0],
                     "classical_liver_period_tail_h":cperiods[1],
                     "classical_SCN_Liver_phase_lag_circvar":float(1-abs(np.mean(np.exp(1j*(cph[ctail,1]-cph[ctail,0]))))),
                     "classical_SCN_phase_drive_std_rad":float(np.std(np.unwrap(np.angle(np.exp(1j*(cph[tail,0]-2*np.pi*t[tail]/24))))))})
    with (folder/"summary.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ["run"]);w.writeheader();w.writerows(rows)
    return rows


def analyze_e9_sweep(root: Path):
    folder=root/"E9_parameter_sweep";status=json.loads((folder/"status.json").read_text());rows=[]
    for name,rec in status["runs"].items():
        if rec["status"]!="completed":continue
        t,rho,b=load_saved(folder/rec["output"]);p1,a1,_,_=quantum_phase(b[:,0]);p2,a2,_,_=quantum_phase(b[:,1])
        tail=t>=max(0,t[-1]-5*24)
        per=[]
        for p in (p1,p2):
            slope=np.polyfit(t[tail],p[tail],1)[0];per.append(float(2*np.pi/slope) if slope>0 else float("nan"))
        relative=np.unwrap(np.angle(np.exp(1j*(p2-2*np.pi*t/24))))
        lock=bool(a2[tail].mean()>.15 and abs(per[1]-24)<.15 and np.std(relative[tail])<.5)
        rows.append({"run":name,"J_h-1":rec["config"]["model"]["j_x_per_h"],
          "liver_period_h":rec["config"]["model"]["period_liver_h"],"kappa_h-1":rec["restore_kappa"],
          "initial_phase_rad":rec["config"]["initial"]["scn_theta"],"SCN_period_tail_h":per[0],"liver_period_tail_h":per[1],
          "SCN_amp_tail_mean":float(a1[tail].mean()),"liver_amp_tail_mean":float(a2[tail].mean()),
          "liver_drive_phase_std_rad":float(np.std(relative[tail])),"liver_lock_operational":lock,
          "concurrence_max":float(max(concurrence(DensityMatrix(x)) for x in rho)),
          "concurrence_tail_mean":float(np.mean([concurrence(DensityMatrix(x)) for x in rho[tail]]))})
    with (folder/"summary.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ["run"]);w.writeheader();w.writerows(rows)
    return rows


def analyze_e9_long(root: Path):
    folder=root/"E9_long_followup";status=json.loads((folder/"status.json").read_text());rows=[]
    for name,rec in status["runs"].items():
        if rec["status"]!="completed":continue
        t,rho,b=load_saved(folder/rec["output"]);p1,a1,_,_=quantum_phase(b[:,0]);p2,a2,_,_=quantum_phase(b[:,1])
        tail=t>=t[-1]-10*24
        per=[]
        for p in (p1,p2):
            slope=np.polyfit(t[tail],p[tail],1)[0];per.append(float(2*np.pi/slope) if slope>0 else float("nan"))
        step=int(round(24/(t[1]-t[0])));d=np.linalg.norm(rho[step:]-rho[:-step],axis=(1,2))
        late=d[-10*step:]
        rel=np.unwrap(np.angle(np.exp(1j*(p2-2*np.pi*t/24))))
        rows.append({"run":name,"duration_days":t[-1]/24,"J_h-1":.01,"liver_period_h":rec["config"]["model"]["period_liver_h"],
          "kappa_h-1":rec["restore_kappa"],"initial_phase_rad":rec["config"]["initial"]["scn_theta"],
          "SCN_period_last10d_h":per[0],"liver_period_last10d_h":per[1],
          "SCN_amp_last10d_mean":float(a1[tail].mean()),"liver_amp_last10d_mean":float(a2[tail].mean()),
          "liver_drive_phase_std_last10d_rad":float(np.std(rel[tail])),
          "D24_mean_last10d":float(np.mean(late)),"D24_max_last10d":float(np.max(late)),
          "concurrence_max":float(max(concurrence(DensityMatrix(x)) for x in rho)),
          "concurrence_last10d_mean":float(np.mean([concurrence(DensityMatrix(x)) for x in rho[tail]]))})
    with (folder/"summary.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ["run"]);w.writeheader();w.writerows(rows)
    return rows


def analyze_prc_map(root: Path):
    """Build an explicitly approximate E8-derived stroboscopic phase map for E9 pulse forcing."""
    rows=[]
    with (root/"E8_prc"/"summary.csv").open(encoding="utf-8") as f:
        data=list(csv.DictReader(f))
    source=[r for r in data if r["run"].startswith("sweep_") and r["kappa_h-1"]=="0.0"
            and "_A0.3_w0.5_k0" in r["run"]]
    source=sorted(source,key=lambda r:float(r["phi0_rad"]))
    phis=np.asarray([float(r["phi0_rad"]) for r in source]);prc=np.asarray([float(r["phase_shift_1cycle_rad"]) for r in source])
    grid=np.linspace(0,2*np.pi,1441);xp=np.r_[phis[-1]-2*np.pi,phis,phis[0]+2*np.pi];yp=np.r_[prc[-1],prc,prc[0]]
    z=np.interp(grid,xp,yp);drift=2*np.pi*24/24.5
    residual=np.angle(np.exp(1j*(drift+z)))
    roots=[]
    for i in range(len(grid)-1):
        if residual[i]==0 or residual[i]*residual[i+1]<0:
            x0,x1=grid[i],grid[i+1];y0,y1=residual[i],residual[i+1]
            root=float(x0-y0*(x1-x0)/(y1-y0)) if y1!=y0 else float(x0)
            roots.append({"phase_rad":root,"mapped_increment_rad":0.0,
              "local_PRC_rad":float(np.interp(root,xp,yp)),"stability_slope_estimate":float((np.interp(root+1e-3,xp,yp)-np.interp(root-1e-3,xp,yp))/.002),
              "stable":bool(abs(1+(np.interp(root+1e-3,xp,yp)-np.interp(root-1e-3,xp,yp))/.002)<1)})
    for phi,shift in zip(grid,z):
        rows.append({"phase_rad":float(phi),"PRC_advance_rad":float(shift),"intrinsic_daily_drift_rad":float(drift),
                     "map_increment_wrapped_rad":float(np.angle(np.exp(1j*(drift+shift))))})
    out=root/"E9_entrainment";out.mkdir(exist_ok=True)
    with (out/"prc_phase_map.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    with (out/"prc_phase_map_roots.json").open("w",encoding="utf-8") as f:
        json.dump({"pulse_protocol":"A=.3 h^-1,width=.5 h; E8 kappa=0, eight phase samples",
                   "intrinsic_period_h":24.5,"drive_period_h":24.0,"intrinsic_daily_drift_rad":drift,
                   "prc_min_rad":float(prc.min()),"prc_max_rad":float(prc.max()),"roots":roots,
                   "limitations":"8-point linear periodic interpolation; weakly perturbed phase-only map; no amplitude, coupling, restoration or history terms"},f,indent=2)
    return rows,roots


def make_figures(root: Path):
    """Create summary figures from stored run data; never changes raw run files."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out=root/"figures";out.mkdir(parents=True,exist_ok=True)
    with (root/"E8_prc"/"summary.csv").open(encoding="utf-8") as f:e8=list(csv.DictReader(f))
    primary=[r for r in e8 if r["run"].startswith("primary_")]
    fig,ax=plt.subplots(figsize=(8,5))
    for k in sorted(set(r["kappa_h-1"] for r in primary)):
        g=sorted((r for r in primary if r["kappa_h-1"]==k),key=lambda r:float(r["phi0_rad"]))
        ax.plot([float(r["phi0_rad"]) for r in g],[float(r["phase_shift_1cycle_rad"]) for r in g],"o-",label=fr"$\kappa={float(k):g}$ h$^{{-1}}$")
    ax.set(xlabel="Initial SCN phase (rad)",ylabel="Wrapped pulse-minus-control phase advance (rad)",
           title="E8: first-cycle phase response (XZ Bloch phase)")
    ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(out/"E8_prc_phase_response.png",dpi=180);fig.savefig(out/"E8_prc_phase_response.pdf");plt.close(fig)
    sweep=[r for r in e8 if r["run"].startswith("sweep_")]
    fig,axs=plt.subplots(1,2,figsize=(10,4.5))
    for k in sorted(set(r["kappa_h-1"] for r in sweep)):
        g=[r for r in sweep if r["kappa_h-1"]==k]
        axs[0].scatter([float(r["phi0_rad"]) for r in g],[float(r["phase_shift_1cycle_rad"]) for r in g],label=fr"$\kappa={float(k):g}$")
        axs[1].scatter([r["pulse"] for r in g],[float(r["phase_shift_1cycle_rad"]) for r in g],label=fr"$\kappa={float(k):g}$",alpha=.65)
    axs[0].set(xlabel="Initial phase (rad)",ylabel="First-cycle phase shift (rad)",title="Amplitude-duration sensitivity")
    axs[1].set(xlabel="Pulse protocol",ylabel="First-cycle phase shift (rad)",title="All pulse amplitudes and widths")
    axs[1].tick_params(axis="x",rotation=70,labelsize=7)
    for a in axs:a.grid(alpha=.2);a.legend()
    fig.tight_layout();fig.savefig(out/"E8_sensitivity.png",dpi=180);fig.savefig(out/"E8_sensitivity.pdf");plt.close(fig)
    with (root/"E8_prc"/"phase_trajectory.csv").open(encoding="utf-8") as f:traj=list(csv.DictReader(f))
    primary0=[r for r in e8 if r["run"].startswith("primary_") and float(r["kappa_h-1"])==0.0]
    analytic=[];alpha=.1*.5
    for r in sorted(primary0,key=lambda x:float(x["phi0_rad"])):
        phi=float(r["phi0_rad"]);v=next(x for x in traj if x["run"]==r["run"] and abs(float(x["time_h"])-.5)<1e-9)
        analytic.append({"phi0_rad":phi,"quantum_phase_shift_at_0.5h_rad":float(r["phase_shift_immediate_rad"]),
            "instantaneous_X_rotation_prediction_rad":float(np.angle(np.exp(1j*(math.atan2(math.sin(phi),math.cos(phi)*math.cos(alpha))-phi)))),
            "quantum_Y_at_0.5h":float(v["SCN_y"]),"instantaneous_X_rotation_Y_prediction":float(-math.cos(phi)*math.sin(alpha)),
            "quantum_Axz_at_0.5h":float(v["pulse_XZ_amplitude"]),
            "instantaneous_X_rotation_Axz_prediction":float(math.sqrt(1-math.cos(phi)**2*math.sin(alpha)**2))})
    with (root/"E8_prc"/"analytical_comparison.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(analytic[0]));w.writeheader();w.writerows(analytic)
    fig,axs=plt.subplots(1,2,figsize=(10,4.5))
    axs[0].plot([r["phi0_rad"] for r in analytic],[r["quantum_phase_shift_at_0.5h_rad"] for r in analytic],"o",label="Qiskit, finite 0.5 h pulse")
    axs[0].plot([r["phi0_rad"] for r in analytic],[r["instantaneous_X_rotation_prediction_rad"] for r in analytic],"--",label="instantaneous X rotation")
    axs[1].plot([r["phi0_rad"] for r in analytic],[r["quantum_Y_at_0.5h"] for r in analytic],"o",label="Qiskit, finite 0.5 h pulse")
    axs[1].plot([r["phi0_rad"] for r in analytic],[r["instantaneous_X_rotation_Y_prediction"] for r in analytic],"--",label="instantaneous X rotation")
    axs[0].set(xlabel="Initial phase (rad)",ylabel="Phase response (rad)",title="XZ phase")
    axs[1].set(xlabel="Initial phase (rad)",ylabel=r"$\langle Y\rangle$",title="Out-of-plane response")
    for a in axs:a.grid(alpha=.25);a.legend(fontsize=8)
    fig.suptitle("E8 weak pulse: finite-drive numerics and impulsive analytical limit")
    fig.tight_layout();fig.savefig(out/"E8_analytical_vs_quantum.png",dpi=180);fig.savefig(out/"E8_analytical_vs_quantum.pdf");plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5))
    for k in sorted(set(r["kappa_h-1"] for r in traj)):
        g=sorted((r for r in traj if r["kappa_h-1"]==k and abs(float(r["phi0_rad"])-np.pi/4)<1e-9),key=lambda r:float(r["time_h"]))
        if g:ax.plot([float(r["time_h"]) for r in g],[float(r["phase_advance_rad"]) for r in g],label=fr"$\kappa={float(k):g}$ h$^{{-1}}$")
    ax.axhline(0,color="black",lw=.8);ax.set(xlabel="Time after pulse (h)",ylabel="Pulse-minus-control phase (rad)",
       title="E8: phase-shift persistence at initial phase $\\pi/4$")
    ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(out/"E8_phase_persistence.png",dpi=180);fig.savefig(out/"E8_phase_persistence.pdf");plt.close(fig)
    with (root/"E9_entrainment"/"summary.csv").open(encoding="utf-8") as f:e9=list(csv.DictReader(f))
    protocols=sorted(set(r["run"].split("_G")[0] for r in e9))
    for protocol in protocols:
        sub=[r for r in e9 if r["run"].startswith(protocol+"_G")]
        fig,ax=plt.subplots(figsize=(9,5))
        for ic in sorted(set(r["run"].split("_ic")[-1] for r in sub)):
            g=sorted((r for r in sub if r["run"].endswith("_ic"+ic)),key=lambda r:int(r["run"].split("_G")[1].split("_")[0]))
            x=[int(r["run"].split("_G")[1].split("_")[0]) for r in g]
            ax.plot(x,[float(r["SCN_period_tail_h"]) for r in g],"o-",label=f"SCN IC {ic}")
            ax.plot(x,[float(r["liver_period_tail_h"]) for r in g],"s--",label=f"Liver IC {ic}")
        ax.axhline(24,color="black",lw=1,alpha=.5,label="24 h drive")
        ax.set(xlabel="Control group (drive/coupling/restoration bitmask)",ylabel="Tail fitted period (h)",title=f"E9: {protocol} periodic forcing")
        ax.legend(ncol=2,fontsize=8);ax.grid(alpha=.25);fig.tight_layout()
        fig.savefig(out/f"E9_{protocol}_periods.png",dpi=180);fig.savefig(out/f"E9_{protocol}_periods.pdf");plt.close(fig)
    with (root/"E9_parameter_sweep"/"summary.csv").open(encoding="utf-8") as f:sw=list(csv.DictReader(f))
    js=sorted(set(float(r["J_h-1"]) for r in sw));tls=sorted(set(float(r["liver_period_h"]) for r in sw))
    fig,axs=plt.subplots(1,2,figsize=(10,4.5),sharey=True)
    for ax,k in zip(axs,(0.,.05)):
        mat=np.zeros((len(tls),len(js)))
        for iy,tl in enumerate(tls):
            for ix,j in enumerate(js):
                g=[r for r in sw if float(r["kappa_h-1"])==k and float(r["liver_period_h"])==tl and float(r["J_h-1"])==j]
                mat[iy,ix]=sum(r["liver_lock_operational"]=="True" for r in g)/max(1,len(g))
        im=ax.imshow(mat,vmin=0,vmax=1,origin="lower",aspect="auto",cmap="viridis")
        ax.set(xticks=np.arange(len(js)),xticklabels=[f"{v:g}" for v in js],yticks=np.arange(len(tls)),
               yticklabels=[f"{v:g}" for v in tls],xlabel="Coupling J (h⁻¹)",title=fr"$\kappa={k:g}$ h$^{{-1}}$")
        for iy in range(len(tls)):
            for ix in range(len(js)):ax.text(ix,iy,f"{mat[iy,ix]:.1f}",ha="center",va="center",color="white" if mat[iy,ix]<.6 else "black")
    axs[0].set_ylabel("Intrinsic Liver period (h)")
    fig.suptitle("E9 targeted sweep: operational lock fraction (10-day runs)");fig.subplots_adjust(top=.82,wspace=.12,right=.83)
    cax=fig.add_axes([.86,.2,.025,.6]);fig.colorbar(im,cax=cax,label="Fraction of two initial states classified locked")
    fig.savefig(out/"E9_parameter_lock_map.png",dpi=180);fig.savefig(out/"E9_parameter_lock_map.pdf");plt.close(fig)
    e9folder=root/"E9_entrainment";e9status=json.loads((e9folder/"status.json").read_text())
    fig,ax=plt.subplots(figsize=(8,5))
    for name,label in (("pulse_G4_ic0","SCN drive only"),("pulse_G6_ic0","drive + coupling"),("pulse_G7_ic0","drive + coupling + restoration")):
        rec=e9status["runs"][name];t,_,b=load_saved(e9folder/rec["output"])
        for q,qname,style in ((0,"SCN","-"),(1,"Liver","--")):
            a=np.hypot(b[:,q,0],b[:,q,2]);ax.plot(t/24,a,style,label=f"{label}: {qname}")
    ax.set(xlabel="Time (days)",ylabel=r"$A_{XZ}=\sqrt{\langle X\rangle^2+\langle Z\rangle^2}$",title="E9: driven quantum rhythm amplitudes (initial phase 0)")
    ax.legend(fontsize=8,ncol=2);ax.grid(alpha=.25);fig.tight_layout();fig.savefig(out/"E9_representative_amplitudes.png",dpi=180);fig.savefig(out/"E9_representative_amplitudes.pdf");plt.close(fig)
    longfolder=root/"E9_long_followup";longstatus=json.loads((longfolder/"status.json").read_text())
    fig,ax=plt.subplots(figsize=(8,5))
    for k,style in ((0.0,"--"),(.05,"-")):
        name=f"J0.01_Tl25.2_k{k:g}_ic0_long";rec=longstatus["runs"][name];t,_,b=load_saved(longfolder/rec["output"])
        for q,qname in ((0,"SCN"),(1,"Liver")):
            a=np.hypot(b[:,q,0],b[:,q,2]);ax.plot(t/24,a,style,label=fr"$\kappa={k:g}$: {qname}")
    ax.axhline(.15,color="black",lw=.8,alpha=.5,label="phase reliability threshold")
    ax.set(xlabel="Time (days)",ylabel=r"$A_{XZ}$",title="E9: 60-day amplitude in a near-lock candidate")
    ax.legend(fontsize=8,ncol=2);ax.grid(alpha=.25);fig.tight_layout();fig.savefig(out/"E9_long_amplitude_decay.png",dpi=180);fig.savefig(out/"E9_long_amplitude_decay.pdf");plt.close(fig)
    with (root/"E9_entrainment"/"prc_phase_map.csv").open(encoding="utf-8") as f:pm=list(csv.DictReader(f))
    fig,ax=plt.subplots(figsize=(8,5));ax.plot([float(r["phase_rad"]) for r in pm],[float(r["map_increment_wrapped_rad"]) for r in pm])
    ax.axhline(0,color="black",lw=1);ax.set(xlabel="Phase before daily pulse (rad)",ylabel="Wrapped daily phase-map increment (rad)",title="E8 PRC map predicts no 24-hour fixed point")
    ax.grid(alpha=.25);fig.tight_layout();fig.savefig(out/"E9_prc_map.png",dpi=180);fig.savefig(out/"E9_prc_map.pdf");plt.close(fig)
    with (root/"validation"/"driven_reference_convergence.csv").open(encoding="utf-8") as f:vr=list(csv.DictReader(f))
    fig,ax=plt.subplots(figsize=(6,4.5))
    for k in sorted(set(float(r["kappa_h-1"]) for r in vr)):
        g=sorted((r for r in vr if float(r["kappa_h-1"])==k),key=lambda r:float(r["dt_h"]))
        ax.loglog([float(r["dt_h"]) for r in g],[float(r["rho_frobenius_error"]) for r in g],"o-",label=fr"$\kappa={k:g}$ h$^{{-1}}$")
    ax.set(xlabel="Maximum integration step dt (h)",ylabel="Final density-matrix Frobenius error",title="Driven Lindblad reference convergence")
    ax.grid(which="both",alpha=.25);ax.legend();fig.tight_layout();fig.savefig(out/"validation_convergence.png",dpi=180);fig.savefig(out/"validation_convergence.pdf");plt.close(fig)


def validate_driven_reference(root: Path):
    """Three-step-size convergence against independent time-dependent master equation."""
    rows=[];duration=2.0;drive=lambda t:.3 if .5<=t<1.0 else 0.0
    for kappa in (0.0,.05):
        for dt in (.1,.05,.025):
            cfg=qcfg(period1=24.5,period2=25.2,j=.01,theta1=.6,theta2=-.4,
                     duration=duration,output=.25,dt=dt)
            start=time.perf_counter();r=simulate_protocol(cfg,drive,kappa)
            ref=scipy_reference(cfg,drive,kappa,r.times_h,breaks=(.5,1.0))
            err=float(np.linalg.norm(r.density_matrices[-1]-ref[-1]))
            # phase and amplitude from SCN XZ Bloch components
            ph,amp,_,_=quantum_phase(r.bloch[:,0]); rp=np.array([np.trace(ref[i]@np.kron(np.eye(2),np.array([[0,1],[1,0]]))).real for i in range(len(ref))])
            rz=np.array([np.trace(ref[i]@np.kron(np.eye(2),np.diag([1.,-1.]))).real for i in range(len(ref))])
            ph_ref=np.unwrap(np.arctan2(rp,rz));am_ref=np.hypot(rp,rz)
            rows.append({"kappa_h-1":kappa,"dt_h":dt,"steps":r.integration_steps,"runtime_seconds":time.perf_counter()-start,
                         "rho_frobenius_error":err,"phase_final_error_rad":float(np.angle(np.exp(1j*(ph[-1]-ph_ref[-1])))),
                         "amplitude_final_error":float(amp[-1]-am_ref[-1]),"trace_error_max":float(r.trace_error.max()),
                         "min_eigenvalue":float(r.min_eigenvalue.min())})
    out=root/"validation";out.mkdir(parents=True,exist_ok=True)
    with (out/"driven_reference_convergence.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    return rows


def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("study",choices=["E8","E9","E9-sweep","E9-long","analyze"])
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--pilot",action="store_true")
    parser.add_argument("--days",type=int,default=10)
    parser.add_argument("--validate",action="store_true")
    args=parser.parse_args()
    args.root.mkdir(parents=True,exist_ok=True)
    if args.study=="E8":run_e8(args.root,full=not args.pilot)
    elif args.study=="E9":run_e9(args.root,args.days)
    elif args.study=="E9-sweep":run_e9_sweep(args.root,args.days)
    elif args.study=="E9-long":run_e9_long(args.root,args.days)
    else:
        analyze_e8(args.root);analyze_e9(args.root);analyze_e9_sweep(args.root);analyze_e9_long(args.root);analyze_prc_map(args.root);make_figures(args.root)
        if args.validate:validate_driven_reference(args.root)


if __name__=="__main__":main()

