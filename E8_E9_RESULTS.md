# E8–E9 Overnight Research Results

## Executive summary

**Repository snapshot:** branch `experiments-e1-e7`, commit `d5d52a5c96d1a5bbd594c0073a31b843374f5b3f`. The E8/E9 work was developed in the existing working tree; no branch, commit, push, merge, or cherry-pick was performed.

**Model:** two qubits represent SCN and Liver. The free Hamiltonian is
\[
H_0=\frac{\omega_S}{2}Y_S+\frac{\omega_L}{2}Y_L+J_xX_SX_L+J_zZ_SZ_L,
\quad \omega_i=2\pi/T_i.
\]
The time-dependent light term is \(b_S(t)X_S/2\), applied only to SCN. The optional SCN restoration channel resets SCN toward a prescribed free-running state with period 24.5 h. This reset is a model input, not an emergent biological limit cycle.

**Completed outputs:** 352 E8 runs, 40 E9 control runs, 48 targeted E9 coupling/detuning/restoration runs, and 8 60-day E9 follow-ups. All 448 stored runs are marked completed. Six short driven/dissipative numerical-reference cases were compared with a SciPy DOP853 master-equation solution. The final test suite passed **20 tests**.

**Main findings:**

1. For the original weak SCN X pulse \(A=0.1\,\mathrm{h}^{-1}\), width 0.5 h, the quantum XZ phase response is phase dependent but only about \(\pm6.46\times10^{-4}\) rad. It is second order in pulse area because the leading response is an out-of-plane Y rotation. A canonical classical phase oscillator gives about \(\pm0.05\) rad under the selected, illustrative \(Z(\theta)=\sin\theta\) benchmark.
2. Restoration barely changes the immediate weak-pulse response, then pulls it back toward the built-in reference trajectory. At \(\kappa=0.05\,\mathrm{h}^{-1}\), the largest phase shift falls from about \(1.91\times10^{-4}\) rad after one cycle to \(1.23\times10^{-7}\) rad at 7 cycles. At \(\kappa=0.1\), the final shift is about \(2.33\times10^{-11}\) rad.
3. E9 found no robust Liver entrainment. Three of 48 ten-day parameter-sweep runs passed a deliberately permissive operational lock rule, but the Liver amplitude was only 0.25–0.32. In 60-day follow-ups, the apparent candidates either drifted in phase or their Liver XZ amplitude fell below the 0.15 phase-validity threshold; results depended on initial state.
4. The E8-derived weak-pulse phase map predicts no 24-hour fixed point: its largest phase advance is 0.00583 rad, while a 24 h schedule must compensate approximately 0.1282 rad per day for a 24.5 h oscillator.
5. Coupling creates strong **qubit–qubit entanglement** in some E9 conditions (maximum concurrence 0.969 in the basic pulse protocol and 0.987 in the daylight protocol; up to 0.99999 in the targeted sweep). This is a quantum property of the two-qubit model, not evidence for entanglement between biological organs.

**Interpretation:** E8/E9 support a useful negative conclusion. The current qubit model has a phase-dependent geometric pulse response and can create entanglement, but its weak-pulse PRC is far smaller and structurally different from a typical biological light PRC. The model can produce forced transients and apparent short-window locking, but the current tests do not establish stable circadian entrainment or autonomous mutual synchronization.

## 1. Repository, environment, and execution record

### Repository and environment

| Item | Recorded value |
|---|---|
| Branch / commit | `experiments-e1-e7` / `d5d52a5c96d1a5bbd594c0073a31b843374f5b3f` |
| Python | 3.12.3 |
| `qc-clock-model` | 0.1.0, editable install from `Experiment/src/qc_clock` |
| Qiskit / Qiskit Aer | 2.6.2 / 0.18.2 |
| NumPy / SciPy | 2.4.6 / 1.17.1 |
| Matplotlib / pytest | 3.11.2 / 9.2.0 |
| Test command | `MPLCONFIGDIR=/tmp/qc_mpl_cache .venv/bin/python -m pytest -q` from `Experiment/` |
| Final test result | 20 passed in 5.57 s |
| Stored runs | 448 completed; no failed/pending entries |
| Sum of per-run simulation runtimes | 1705.4 s (28.4 min; excludes analysis, tests, and the wall-clock gaps between stages) |
| Output size at final manifest | About 152 MB |

The first output manifest was created at 2026-12-24 01:59 local time and the 60-day follow-up manifest was finalized at 12:25 local time, a 10 h 26 min wall-clock window including unattended gaps. That is not CPU time. The per-run runtime total is the sum stored in manifests.

The simulation outputs are under [`Experiment/outputs/overnight_e8_e9_20261224/`](Experiment/outputs/overnight_e8_e9_20261224/). [`experiment_manifest.json`](Experiment/outputs/overnight_e8_e9_20261224/experiment_manifest.json) records versions, commands, source hashes, run counts, configuration hashes, and `states.npz` hashes. Each run folder also includes `config.toml`, `metadata.json`, `observables.csv`, and `states.npz`. Status updates were written per run, so completed runs are skipped by the same runner on resume.

Source and tests are [`Experiment/src/qc_clock/experiments/e8e9.py`](Experiment/src/qc_clock/experiments/e8e9.py) and [`Experiment/tests/test_e8_e9.py`](Experiment/tests/test_e8_e9.py). The E1–E7 output directory was not used or overwritten. The code hash in per-run metadata varies across stages because analysis and metadata code were extended while experiments were being run; the Hamiltonian stepping/restoration implementation was not changed after its initial smoke/reference checks. The manifest preserves each run's recorded source hash.

### Actual commands

The substantive run commands were:

```bash
cd Experiment
MPLCONFIGDIR=/tmp/qc_mpl_cache .venv/bin/python -m qc_clock.experiments.e8e9 E8 --root outputs/overnight_e8_e9_20261224
MPLCONFIGDIR=/tmp/qc_mpl_cache .venv/bin/python -m qc_clock.experiments.e8e9 E9 --root outputs/overnight_e8_e9_20261224 --days 10
MPLCONFIGDIR=/tmp/qc_mpl_cache .venv/bin/python -m qc_clock.experiments.e8e9 E9-sweep --root outputs/overnight_e8_e9_20261224 --days 10
MPLCONFIGDIR=/tmp/qc_mpl_cache .venv/bin/python -m qc_clock.experiments.e8e9 E9-long --root outputs/overnight_e8_e9_20261224 --days 60
MPLCONFIGDIR=/tmp/qc_mpl_cache .venv/bin/python -m qc_clock.experiments.e8e9 analyze --root outputs/overnight_e8_e9_20261224 --validate
MPLCONFIGDIR=/tmp/qc_mpl_cache .venv/bin/python -m pytest -q
```

To resume, rerun any unfinished experiment command with the same `--root`; entries with `status=completed` are skipped. The `analyze` command rewrites only analysis summaries/figures and does not change raw `states.npz` files.

## 2. Physical model and circuit

Use tensor order \(|L,S\rangle\) (Liver is the high-order tensor factor; SCN is the low-order factor / Qiskit qubit 0):
\[
H(t)=\frac{\omega_S}{2}(I_L\otimes Y_S)+\frac{\omega_L}{2}(Y_L\otimes I_S)
 +J_x(X_L\otimes X_S)+J_z(Z_L\otimes Z_S)
 +\frac{b_S(t)}2(I_L\otimes X_S).
\]
In the E9 base and sweep, \(J_x=J_z=J\). E8 sets \(J_x=J_z=0\) to make an independent SCN oscillator; the Liver qubit is decoupled.

The initial state is a product of the two states created by Qiskit `RY(theta)` then `RZ(phi)` from \(|0\rangle\). The E8 phase grid uses \(\theta_S=\phi_0\), \(\phi_S=0\), and a Liver state with \(\theta_L=0\). E9 pulse controls use \((\theta_S,\theta_L)=(0,0),(\pi/2,\pi/2),(-\pi/2,\pi/2)\). The targeted sweep and long follow-up use \((0,0)\) and \((\pi/2,\pi/2)\).

The light field is a local X drive. The daily pulse is \(b_S(t)=0.3\,\mathrm{h}^{-1}\) for 0.5 h at each 24 h boundary. The smooth profile is the main-branch 07:00–19:00 SCN-only profile, \(b_S(t)=0.1\sin^2[\pi(t_{\rm day}-7)/12]\,\mathrm{h}^{-1}\), zero outside that window. These are model parameters, not calibrated lux values.

The restoration channel is a local reset of SCN to a free-running reference state \(|\psi_{S,ref}(t)\rangle\) with period 24.5 h:
\[
\dot\rho\big|_{\rm restore}=\kappa\bigl(\rho_{S,ref}(t)\otimes\mathrm{Tr}_S\rho-\rho\bigr).
\]
It is implemented as jump operators \(L_j(t)=\sqrt{\kappa}\,|\psi_{S,ref}(t)\rangle\langle j|\), \(j\in\{0,1\}\), on SCN. The discrete channel probability per step is \(p=1-e^{-\kappa\Delta t}\). E8 uses \(\kappa=0,0.01,0.05,0.1\,\mathrm{h}^{-1}\) in the weak-pulse phase grid and \(0,0.05\) in the amplitude-duration sensitivity grid. E9 uses \(\kappa=0,0.05\,\mathrm{h}^{-1}\).

E8/E9 do **not** add the E1–E7 local Z, collective Z, or lowering dissipators. They use the restoration channel only. Thus “dissipation” in these runs means this specific SCN reset mechanism, not generic environmental noise.

### Qiskit and observables

`simulate_protocol()` builds an Aer density-matrix circuit. Each maximum step uses midpoint-sampled SCN drive, local rotations for \(Y\) precession plus X drive, `rxx(2 J_x dt)` and `rzz(2 J_z dt)`, and the second local half-step. The symmetric local/coupling sequence is a second-order split for the unitary terms. Restoration is applied once after each step. Aer uses CPU density-matrix evolution with exact expectation snapshots, not shot sampling.

Stored subsystem observables are \(\langle X\rangle,\langle Y\rangle,\langle Z\rangle\) for SCN and Liver. Analysis defines
\[
\phi_{XZ}=\mathrm{unwrap}\,\mathrm{atan2}(\langle X\rangle,\langle Z\rangle),\quad
A_{XZ}=\sqrt{\langle X\rangle^2+\langle Z\rangle^2},\quad
|\mathbf r|=\sqrt{X^2+Y^2+Z^2}.
\]
Purity is \(\mathrm{Tr}(\rho^2)\); E9 concurrence is Qiskit’s two-qubit Wootters concurrence. Phase is considered interpretable only when \(A_{XZ}>0.15\); a fitted frequency by itself is not a lock claim.

## 3. E8 — Phase response curve

### 3.1 Analytical single-qubit response

For a short, impulsive X pulse with area \(\alpha=\int b_S(t)dt\), let the pre-pulse Bloch vector be \(\mathbf r=(\sin\phi,0,\cos\phi)\). The X rotation is
\[
R_X(\alpha)=\begin{pmatrix}1&0&0\\0&\cos\alpha&-\sin\alpha\\0&\sin\alpha&\cos\alpha\end{pmatrix},
\quad \mathbf r'=R_X\mathbf r=(\sin\phi,-\cos\phi\sin\alpha,\cos\phi\cos\alpha).
\]
Therefore
\[
\phi'=\operatorname{atan2}(\sin\phi,\cos\phi\cos\alpha),\quad
A'_{XZ}=\sqrt{1-\cos^2\phi\sin^2\alpha},\quad |\mathbf r'|=1.
\]
For weak pulses,
\[
\Delta\phi=\phi'-\phi\simeq\tfrac12\sin\phi\cos\phi\,\alpha^2,
\quad \Delta Y\simeq-\cos\phi\,\alpha,
\quad A'_{XZ}\simeq1-\tfrac12\cos^2\phi\,\alpha^2.
\]
Thus the leading-order response is out of the XZ plane, while the XZ phase response begins at second order. Bloch length remains one for the unitary pulse. This is not the standard first-order phase kick of a biological phase oscillator. The formula is an impulsive/short-pulse approximation; finite free Y precession during a 0.5–2 h pulse explains small deviations.

For the main pulse, \(\alpha=0.1\times0.5=0.05\), predicting a maximum magnitude \(\alpha^2/4=6.25\times10^{-4}\) rad. The measured maximum is \(6.46\times10^{-4}\) rad. For the map pulse \(A=0.3\), width 0.5 h, the approximation predicts \(5.63\times10^{-3}\) rad; the measured maximum is \(5.83\times10^{-3}\) rad. This is close agreement in the intended weak/short regime.

### 3.2 Experimental design and results

| E8 component | Setting | Runs |
|---|---|---:|
| Weak-pulse phase curve | 24 independent phases; \(A=0.1\), width 0.5 h; \(\kappa=0,0.01,0.05,0.1\); matched no-pulse control for every phase/rate | 192 |
| Pulse sensitivity | 8 phases; \(A\in\{0.1,0.3,0.5\}\,\mathrm{h}^{-1}\); width \(\in\{0.5,1,2\}\) h; \(\kappa\in\{0,0.05\}\); matched controls | 160 |
| **Total** | 96 pulsed primary + 96 controls + 144 pulsed sensitivity + 16 sensitivity controls | **352** |

All E8 runs use \(T_S=24.5\) h, \(T_L=25.2\) h, \(J=0\), duration 171.5 h (seven intrinsic cycles), maximum step 0.1 h and output cadence 0.25 h. Each phase is a separate run. The phase advance sign is \(\Delta\phi=\mathrm{wrap}(\phi_{pulse}-\phi_{control})\); positive means the pulsed oscillator is ahead. Both the immediate post-pulse sample at 0.5 h and the first-cycle/final shifts are stored.

Largest absolute quantum phase shifts in the primary grid:

| \(\kappa\) (h⁻¹) | Immediate / first-cycle maximum \(|\Delta\phi|\) (rad) | Final maximum \(|\Delta\phi|\) (rad) | Minimum final \(A_{XZ}\) | Minimum final purity |
|---:|---:|---:|---:|---:|
| 0 | 6.46×10⁻⁴ | 6.46×10⁻⁴ | 0.99876 | 0.999999999999 |
| 0.01 | 6.44×10⁻⁴ | 1.16×10⁻⁴ | 0.99978 | 0.999816 |
| 0.05 | 6.34×10⁻⁴ | 1.23×10⁻⁷ | 1.00000 | 0.99999976 |
| 0.1 | 6.22×10⁻⁴ | 2.33×10⁻¹¹ | 1.00000 | 0.99999999995 |

For \(\kappa=0\), the phase shift persists through seven cycles. Restoration progressively removes the phase offset relative to the prescribed reference. This is restoration of the chosen trajectory, not evidence that a biological oscillator repairs phase errors in the same way.

At the weak pulse, the illustrative classical phase oscillator with \(\dot\theta=\omega+Z(\theta)I(t)\), \(Z(\theta)=\sin\theta\), gives a response range of approximately \([-0.04995,0.04974]\) rad. The additive-forcing Stuart–Landau benchmark gives about \([-0.04997,0.04968]\) rad. These are around 77 times larger in peak magnitude than the quantum result. The sinusoidal PRC and unit amplitude restoration parameter \(\mu=1\,\mathrm{h}^{-1}\) are canonical modeling choices, not fitted biological data. Equal numerical forcing coefficients do not imply equal physical light intensity across models.

Across the 144 sensitivity pulses, the XZ phase shift ranged from −0.2359 to +0.2565 rad; minimum XZ amplitude was 0.5968, while minimum total Bloch length was 0.999918. Stronger pulses can rotate a substantial component into Y while leaving the qubit nearly pure. The large response is not automatically a realistic phase reset.

Peak-based shifts were also computed from the final available Z peaks. With 0.25 h output spacing, the weak-pulse estimates quantize to 0 or −0.25 h and do not resolve the sub-minute-to-minute XZ phase shift. The peak-based result is therefore too coarsely sampled to validate the small Bloch-phase response. The detailed time series is [`E8_prc/phase_trajectory.csv`](Experiment/outputs/overnight_e8_e9_20261224/E8_prc/phase_trajectory.csv).

### 3.3 Biological comparison

Khalsa et al. (2003) measured a human light PRC in 21 healthy entrained subjects using a 6.7 h bright-light exposure with alternating fixed-gaze exposure near 10,000 lux and free-gaze exposure around 5,000–9,000 lux. Their melatonin-midpoint PRC had 5.02 h peak-to-trough amplitude; delays occurred before the critical phase around core-body-temperature minimum, advances after it, and near-zero shift at the critical phase. This is a **qualitative reference only**. The qubit’s dimensionless Bloch phase and \(b\) in h⁻¹ cannot be mapped to DLMO/CBT phase or lux without a calibrated biological observation model. No biological validation is claimed.

## 4. E9 — SCN-only external drive and rhythm transmission

### 4.1 Controls and locking rule

The 8-bit group ID uses drive=bit 2, coupling=bit 1, restoration=bit 0: G0 none; G1 restore only; G2 coupling only; G3 coupling+restore; G4 drive only; G5 drive+restore; G6 drive+coupling; G7 all three. The basic E9 experiment includes all 8 groups with three initial phase pairs for daily pulses (24 runs) and all 8 with two initial phase pairs for the daylight profile (16 runs), totaling 40. Each lasts 10 days, outputs every 0.5 h, with max integration step 0.1 h.

Tail periods are linear fits to unwrapped \(\phi_{XZ}\) over the last five days. The operational lock flag requires all of: mean XZ amplitude >0.15, fitted period within 0.15 h of 24 h, and SD of unwrapped drive-relative phase <0.5 rad. This is an analysis threshold, not a universal definition. Values near the amplitude threshold are flagged as fragile. No SCN run passed this criterion in the base experiment. One of 24 pulse cases and one of 16 daylight cases passed it for Liver, both in G7 and only one initial state each; this is insufficient for a robust lock claim.

### 4.2 Base control results

Group averages across the relevant initial phase pairs (h for periods, unitless amplitudes):

| Protocol | Group | SCN period | Liver period | SCN \(A_{XZ}\) | Liver \(A_{XZ}\) | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| Daily pulses | G0 off | 24.50 | 25.20 | 1.000 | 1.000 | Independent free precession |
| Daily pulses | G2 coupling | 23.64 | 26.18 | 0.706 | 0.706 | Strong coherent mixing; no period lock in the 10-day window |
| Daily pulses | G4 SCN drive | 24.63 | 25.20 | 0.808 | 1.000 | Forced SCN response; uncoupled Liver remains free-running |
| Daily pulses | G6 drive+coupling | 24.91 | 26.52 | 0.692 | 0.673 | Coupling changes both local signals; no stable external lock |
| Daily pulses | G7 all | 24.50 | 23.69 | 0.859 | 0.292 | One short-window Liver lock flag, low-amplitude and initial-state-sensitive |
| Smooth daylight | G4 SCN drive | 24.55 | 25.20 | 0.836 | 1.000 | Forced SCN response; no indirect Liver response without coupling |
| Smooth daylight | G6 drive+coupling | 24.59 | 24.02 | 0.693 | 0.630 | Period shifts but not a reliable lock |
| Smooth daylight | G7 all | 24.47 | 24.65 | 0.813 | 0.241 | One short-window Liver lock flag, low-amplitude and initial-state-sensitive |

The short-pulse group G2 quantum runs reach maximum concurrence 0.969 and mean Liver-SCN phase-lag circular variance 0.284. The matched classical phase model with \(K=J=0.01\,\mathrm{h}^{-1}\) gives fitted periods 24.83 and 24.86 h and circular variance about 4.2×10⁻⁵ for two equal-phase initial conditions; the third tested phase pair is less settled. This shows that the chosen classical phase coupling can phase-lock where the two-qubit trajectories do not over ten days. The numerical mapping \(K=J\) is illustrative, not derived from the Hamiltonian, and the quantum reduced XZ signals lose amplitude as entanglement grows. It is not a quantum-advantage result.

### 4.3 Targeted frequency/coupling sweep

The 48-run pulse sweep uses \(J\in\{0,0.005,0.01,0.02\}\,\mathrm{h}^{-1}\), Liver periods \(T_L\in\{24.5,25.2,26.0\}\) h, \(\kappa\in\{0,0.05\}\,\mathrm{h}^{-1}\), and two initial phase pairs. The SCN-only daily pulse stays at 0.3 h⁻¹ for 0.5 h. At \(\kappa=0\), no run passes the Liver lock rule. At \(\kappa=0.05\), three runs pass: both initial conditions at \(J=0.01,T_L=24.5\) h and one of two at \(J=0.01,T_L=25.2\) h. Their Liver tail amplitudes are 0.246–0.322, only modestly above the 0.15 cutoff. No other coupling/detuning point passes.

Concurrence reaches 0.99999 for some no-restoration cases. At large coupling, the local XZ amplitude can be reduced or strongly modulated, making a single-frequency phase fit physically ambiguous. A large fitted period shift or high Pearson correlation is not sufficient to establish locking.

### 4.4 Sixty-day candidate follow-up

Eight 60-day runs targeted \(J=0.01\), \(T_L=24.5\) or 25.2 h, \(\kappa=0\) or 0.05 h⁻¹, and two initial phase pairs. Periods are fit over the last ten days; stroboscopic distance is \(D_{24}(t)=\|\rho(t+24\,h)-\rho(t)\|_F\).

| \(T_L\) | \(\kappa\) | Initial phase | SCN/Liver fitted periods (h) | Mean Liver \(A_{XZ}\) | Drive-relative Liver phase SD (rad) | Mean \(D_{24}\) | Finding |
|---:|---:|---|---:|---:|---:|---:|---|
| 24.5 | 0 | 0 | 23.015 / 22.748 | 0.695 | 1.258 | 0.3667 | Drift; no lock |
| 24.5 | 0 | π/2 | 23.066 / 22.909 | 0.649 | 1.186 | 0.3589 | Drift; no lock |
| 24.5 | 0.05 | 0 | 24.502 / 24.500 | 0.089 | 0.371 | 0.0603 | Amplitude below valid-phase threshold |
| 24.5 | 0.05 | π/2 | 24.498 / 23.297 | 0.039 | 1.045 | 0.0599 | Low amplitude and initial-state dependence |
| 25.2 | 0 | 0 | 23.681 / 27.160 | 0.610 | 2.183 | 0.4101 | Strong drift |
| 25.2 | 0 | π/2 | 25.503 / 26.985 | 0.605 | 2.044 | 0.4035 | Strong drift |
| 25.2 | 0.05 | 0 | 24.503 / 24.648 | 0.100 | 0.478 | 0.0610 | Apparent period proximity, amplitude invalid |
| 25.2 | 0.05 | π/2 | 24.497 / 25.662 | 0.049 | 1.195 | 0.0607 | Low amplitude and no stable relative phase |

Restoration keeps the SCN near its reference period, but it does not maintain a Liver oscillation under coupling. The three short-window lock flags do not survive as valid Liver phase measurements after 60 days. In no-restoration cases, Liver remains visible but phase drifts substantially. This directly separates a forced SCN trajectory from entrainment of Liver.

The 24 h stroboscopic distance remains nonzero. More fundamentally, with \(\kappa>0\) the restoration target itself rotates at 24.5 h while the light input repeats at 24 h; the complete generator is not 24 h periodic. Thus a 24 h Floquet steady-state claim is not appropriate for this channel combination. For \(\kappa=0\), the system is driven-unitary and has no dissipative contraction to guarantee a unique attracting periodic state.

## 5. PRC-derived daily phase map

Using the eight E8 phase samples for \(A=0.3\,\mathrm{h}^{-1}\), width 0.5 h, \(\kappa=0\), the approximate map is
\[
\phi_{n+1}=\phi_n+\frac{2\pi T_d}{T_0}+\Delta\phi_{E8}(\phi_n)\pmod{2\pi},\quad
T_d=24\,h,\ T_0=24.5\,h.
\]
The wrapped intrinsic daily drift is −0.12823 rad (equivalent to +6.15496 rad before wrapping), whereas the measured PRC spans only −0.00536 to +0.00583 rad. Periodic interpolation finds **no fixed point**. It therefore predicts no 24 h entrainment for this pulse and uncoupled/no-restoration phase-only model, consistent with the direct E9 SCN-only pulse runs.

This map is explicitly approximate: it has eight phase samples, uses a phase-only reduction, and omits coupling, amplitude, history and restoration. It cannot predict the 60-day two-qubit trajectory. Files are [`E9_entrainment/prc_phase_map.csv`](Experiment/outputs/overnight_e8_e9_20261224/E9_entrainment/prc_phase_map.csv) and [`prc_phase_map_roots.json`](Experiment/outputs/overnight_e8_e9_20261224/E9_entrainment/prc_phase_map_roots.json).

## 6. Numerical validation and limitations

The Qiskit driven simulator was compared against a separate SciPy DOP853 integration of the time-dependent Lindblad master equation for a 2 h coupled drive case, with pulse edges aligned at 0.5 and 1.0 h. End-state Frobenius errors were:

| \(\kappa\) (h⁻¹) | max dt (h) | End density-matrix error | Final phase error (rad) | Trace error max |
|---:|---:|---:|---:|---:|
| 0 | 0.1 | 2.10×10⁻⁷ | −5.94×10⁻⁸ | 5.11×10⁻¹⁵ |
| 0 | 0.05 | 7.57×10⁻⁸ | −2.14×10⁻⁸ | 2.46×10⁻¹⁴ |
| 0 | 0.025 | 1.90×10⁻⁸ | −5.35×10⁻⁹ | 8.22×10⁻¹⁵ |
| 0.05 | 0.1 | 1.02×10⁻⁴ | −1.10×10⁻⁵ | 4.88×10⁻¹⁵ |
| 0.05 | 0.05 | 6.14×10⁻⁵ | −6.74×10⁻⁶ | 2.35×10⁻¹⁴ |
| 0.05 | 0.025 | 3.07×10⁻⁵ | −3.42×10⁻⁶ | 7.99×10⁻¹⁵ |

Errors decrease under refinement. Short-step state checks found trace/positivity errors at numerical roundoff. The validation establishes local implementation consistency, not convergence of every 10–60 day result. No long-run dt-halving study was performed. Results at max dt 0.1 h should be treated as finite-step numerical evidence, especially for long accumulated phase estimates.

The phase-validity threshold of 0.15 and lock tolerances are operational choices. The phase map and phase-derived periods can fail when the XZ amplitude is low; notably, restoration-related apparent locks have amplitudes below threshold and are not called synchronization. External light is only a model drive term; no explicit biological phototransduction, meal schedule, jet lag protocol, or calibrated light intensity is represented.

## 7. Scientific conclusions and project narrative

### What the results establish

- **Analytical derivation:** X-axis pulses on a Y-precessing qubit rotate Bloch weight into Y at first order; the chosen XZ phase changes only at second order for weak pulses.
- **Verified numerical result:** weak-pulse quantum PRC agrees with the derived scale and depends on initial phase; no restoration preserves the shift, while the prescribed reset removes it.
- **Verified numerical result:** coupling can generate large two-qubit concurrence and suppress/mix local rhythm observables.
- **Verified numerical result:** SCN-only forcing does not yield robust Liver entrainment in the tested finite grids. Long follow-ups show low-amplitude false positives and initial-condition dependence.
- **Interpretation:** the model is useful for quantum information/dynamics questions (coherence, entanglement, reduced-state observables) but does not currently function as a validated biological circadian oscillator.

### What remains unsupported

- Quantitative physiological PRC reproduction or biological parameter fitting.
- Stable periodic steady state under the nonperiodic drive-plus-restoration generator.
- Robust external entrainment or autonomous mutual synchronization.
- A claim that all possible two-qubit parameters cannot entrain; only the documented finite parameter grid was tested.
- A biological interpretation of concurrence as SCN–Liver entanglement.

### Recommended final-project storyline

Present E1–E7 as a study of coupled-qubit exchange, correlations, approximation error and noise. Then use E8 to show that the existing X drive produces a mathematically constrained, mostly out-of-plane quantum response rather than a strong biological PRC. Use E9 to show the difference between coherent coupling, forced SCN response, local-signal amplitude loss, and robust entrainment. State plainly that the classical phase baseline can synchronize under its assumed phase coupling while the tested quantum model does not robustly transmit a rhythm. The resulting scientific conclusion is about model validity and limits, not quantum superiority.

The most useful presentation figures are the E8 PRC curve, E8 phase-persistence plot, E9 control periods, E9 parameter map, 60-day amplitude plot, and PRC-map prediction. Figure/data paths are indexed below.

## 8. Figure and data index

All figures have PNG and PDF versions in `Experiment/outputs/overnight_e8_e9_20261224/figures/`.

| Figure | File | Main content |
|---|---|---|
| E8 weak PRC | `figures/E8_prc_phase_response.png` | 24 phase samples for four restoration rates |
| Analytical vs numerical pulse | `figures/E8_analytical_vs_quantum.png` | Finite 0.5 h Qiskit pulse compared with impulsive X-rotation prediction |
| E8 phase persistence | `figures/E8_phase_persistence.png` | Seven-cycle phase shift after pulse at \(\phi_0=\pi/4\) |
| E8 sensitivity | `figures/E8_sensitivity.png` | 144 amplitude-duration/restoration pulse cases |
| E9 pulse control periods | `figures/E9_pulse_periods.png` | Tail SCN/Liver periods over all pulse control groups and initial phases |
| E9 daylight periods | `figures/E9_daylight_periods.png` | Same for smooth daylight input |
| E9 operational lock map | `figures/E9_parameter_lock_map.png` | Fraction of two initial states passing short-window lock thresholds |
| E9 representative amplitude traces | `figures/E9_representative_amplitudes.png` | SCN/Liver XZ amplitude under drive-only, drive+coupling, and all controls |
| E9 long candidate | `figures/E9_long_amplitude_decay.png` | 60-day amplitude and phase-validity threshold |
| E9 PRC map | `figures/E9_prc_map.png` | Daily wrapped phase increment; no crossing/fixed point |
| Numerical validation | `figures/validation_convergence.png` | Reference error vs max dt |

Raw run folders contain `states.npz`, `observables.csv`, `metadata.json`, and `config.toml`.

| Data | Path |
|---|---|
| E8 run status and raw states | `Experiment/outputs/overnight_e8_e9_20261224/E8_prc/` |
| E8 analyzed summary | `.../E8_prc/summary.csv` |
| E8 full primary phase trajectories | `.../E8_prc/phase_trajectory.csv` |
| E8 analytical comparison values | `.../E8_prc/analytical_comparison.csv` |
| E9 base controls and raw states | `.../E9_entrainment/` |
| E9 targeted sweep and raw states | `.../E9_parameter_sweep/` |
| E9 60-day follow-up and raw states | `.../E9_long_followup/` |
| Reference/convergence CSV | `.../validation/driven_reference_convergence.csv` |
| Hashes, versions, run counts and commands | `.../experiment_manifest.json` |

## 9. Assumptions, decisions, and unfinished work

1. Kept the existing two-qubit Hamiltonian and main-branch restoration semantics. No model term was changed to force positive biological results.
2. Used sinusoidal \(Z(\theta)=\sin\theta\) and additive Stuart–Landau forcing as canonical classical illustrations. Neither is a fitted biological PRC.
3. Compared the 2003 human PRC qualitatively only because model drive coefficients have no lux calibration and model phase has no DLMO/CBT mapping.
4. Ran the full primary 24-phase restoration grid and a smaller 8-phase amplitude-duration sensitivity grid instead of every Cartesian combination. E9 uses the complete 2³ control matrix, a 48-run targeted coupling/detuning sweep, and selected 60-day follow-ups.
5. The E9 map is phase-only and does not include coupling or restoration. It is a consistency check, not a full prediction of the two-qubit system.
6. Jet-lag recovery, meal-induced phase shift, explicit meal forcing, a calibrated biological oscillator, a full forcing-frequency sweep, and long-time convergence for every parameter point remain unperformed.
7. No claim is made that the two-qubit model is mathematically incapable of entrainment for every parameter choice. The result is negative for the tested regimes and protocols.

## 10. Reference

Khalsa, S. B. S., Jewett, M. E., Cajochen, C., & Czeisler, C. A. (2003). “A Phase Response Curve to Single Bright Light Pulses in Human Subjects.” *The Journal of Physiology*, 549, 945–952. [DOI: 10.1113/jphysiol.2003.040477](https://doi.org/10.1113/jphysiol.2003.040477). The paper reports 21 healthy entrained subjects and the qualitative advance/delay regions and pulse conditions summarized above.
