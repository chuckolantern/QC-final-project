# E11 — Classical vs Quantum Benchmark of Coupled Circadian Oscillators

## Executive summary

E11 compares the E10 two-qubit model with (i) its six-variable product-state Bloch mean-field closure, (ii) a classical phase oscillator, and (iii) a classical Stuart–Landau (SL) oscillator pair. The full quantum model is the two-qubit density-matrix dynamics from E10. The matched mean-field model uses the same periods, coupling (J), SCN light replacement, Liver relaxation, initial local Bloch vectors, and observables; it removes only inter-qubit correlations.

The strongest verified findings are:

1. At zero coupling the mean-field and quantum local Bloch trajectories agree to (2.44×10^{-11}) for the tested one-cycle trajectory. The isolated SCN affine classical reset reproduces the E10 quantum PRC to (2.22×10^{-16}) rad over 120 cases. These results show that important E10 behaviors are not uniquely quantum.
2. In the 52-case E10.3 grid (48 light-driven combinations plus four no-light controls), the operational joint-lock counts at minimum-amplitude threshold 0.2 were 11 for mean-field and 10 for quantum. At thresholds 0.1 and 0.3 the counts were 17/17 and 7/4, respectively. This is a small classification disagreement, not a universal quantum/classical ranking.
3. For the selected (p=.25,γ_L=.02) trajectories, connected-correlation corrections grow with coupling and correlate strongly with the quantum–mean-field local-state discrepancy (Pearson (r=.992,.983,.925) for (J=.001,.005,.01 h^{-1})). At (J=.005), their RMS norm is .00278 and the RMS local Bloch discrepancy is .1765. Correlation is implicated in the closure error, but this is not a causal intervention and not proof that all classical models fail.
4. The classical phase model matched the isolated E10 PRC closely (RMSE .0098 rad at (p=.15)), but none of 10 ((p,K)) cases passed the three-initial-condition 180-day stroboscopic convergence test. That is a finite-horizon nonconvergence result, not proof that locking is impossible.
5. The isolated SL oscillator has a stable autonomous amplitude: from (r_0=.2), it reaches (r≥.99) in 354, 71, and 35.5 h for (mu=.01,.05,.1 h^{-1}), while retaining a pulse-induced phase offset of about (-.118) rad through 30 dark days. The tested coupled SL grid (six cases) did not establish a common 24 h attractor within 180 days, so it was properly excluded from jet-lag comparisons.
6. In the selected (J=.005 h^{-1}) 6 h schedule-delay run, the quantum and mean-field models both respond. At day 20, SCN/Liver phase offsets from their own unshifted trajectories are (-1.545/-1.565) rad for quantum and (-1.538/-1.562) rad for mean-field. Both represent forced adaptation; the phase and SL models were skipped because their pre-perturbation joint periodic states were not validated.
7. Removing light causes both selected trajectories to lose their driven amplitudes over 20 days: quantum SCN/Liver amplitudes reach .083/.045 and mean-field reaches .218/.115. Neither meets the stated final-cycle convergence criterion. This is a finite-time observation from each model’s driven-state initial condition, not a theorem about asymptotic behavior.

No quantum advantage, biological organ entanglement, or physiological calibration is established. The quantum simulator runs on a classical computer. All model parameters are illustrative and inherited from E10.

## 1. Objective and evidence labels

E11 asks which E10 behaviors are reproducible classically, where a product-state approximation fails, whether connected correlations accompany those failures, and whether classical oscillators with explicit amplitude restoration provide a useful functional comparison.

Throughout this report:

- **Analytical derivation** means an equation follows from the stated model assumptions.
- **Verified numerical result** means a saved output was computed and cross-checked by a stated numerical test.
- **Unverified claim** means the available runs do not establish it.
- **Physical interpretation** means a cautious reading of a verified result.
- **Speculation** means a hypothesis that requires additional experiments or biological calibration.

The run was performed on branch `experiments-e1-e7`, commit `d5d52a5c96d1a5bbd594c0073a31b843374f5b3f`. No branch switch, merge, commit, or push was performed. The complete data and executable implementation are under [`Experiment/outputs/e11_classical_quantum_benchmark_20261224/`](Experiment/outputs/e11_classical_quantum_benchmark_20261224/); the added implementation is [`Experiment/src/qc_clock/experiments/e11.py`](Experiment/src/qc_clock/experiments/e11.py), and tests are [`Experiment/tests/test_e11.py`](Experiment/tests/test_e11.py).

## 2. Quantum reference model

### 2.1 Hamiltonian and units

**Analytical model.** The E10 reference Hamiltonian is

\[
H=\frac{\omega_S}{2}Y_S+\frac{\omega_L}{2}Y_L+J(X_SX_L+Z_SZ_L),
\qquad \omega_i=\frac{2\pi}{T_i}.
\]

The periods are (T_S=24.5) h and (T_L=25.2) h; the forcing period is (T_d=24) h. The tested light pulse width is .5 h. The matched grid uses (p∈{.15,.25}), (J∈{0,.0005,.001,.002,.005,.01} h^{-1}), and (γ_L∈{0,.01,.02,.05} h^{-1}). The E11.6 selected point is (p=.25,J=.005,γ_L=.02).

### 2.2 Dissipation and driving

The SCN pulse is a local partial-replacement channel toward |0⟩:

\[
\mathcal L_S(\rho)=k(t)(\mathcal R_{|0\rangle}(\rho)-\rho),\quad
k=-\frac{\ln(1-p)}{0.5\,\mathrm h}
\]

inside each pulse and (k=0) outside. Equivalently, a pulse of duration .5 h has net replacement probability (p). The Liver relaxes toward |−Y⟩ with

\[
\mathcal L_L(\rho)=\gamma_L(\mathcal R_{|-Y\rangle}(\rho)-\rho),\quad
|-Y\rangle\langle-Y|=(I-Y)/2.
\]

For a pure target |ψ⟩, the local replacement channel has Kraus operators (K_0=\sqrt{1-p}I), (K_1=\sqrt p|\psi\rangle\langle0|), and (K_2=\sqrt p|\psi\rangle\langle1|). Thus this is a phenomenological reset model; it is not a calibrated biochemical light-transduction model.

### 2.3 Initial states, observables, and Qiskit

The matched sweep uses local pure equatorial Bloch vectors

\[
\mathbf r_i(0)=(\sin\phi_i,0,\cos\phi_i),
\]

for phase pairs ((0,0),(π/2,π/2),(π,-π/2)). Quantum trajectories retain the full (4×4) density matrix. The local circadian-plane observable is

\[
w_i=\langle Z_i\rangle+i\langle X_i\rangle,\quad r_i=|w_i|,\quad
\phi_i=\arg w_i.
\]

Phase is treated as invalid if the measured amplitude is at or below the selected threshold. Fourier amplitudes are computed at the 24 h drive frequency. Frequency locking requires a stable daily strobe, valid amplitudes, one phase winding per forcing cycle, and negligible frequency mismatch; mere amplitude or correlation does not pass this test.

E10 implements the evolution in Qiskit Aer density-matrix mode. Each step uses local (R_y(ω_i dt/2)), `rxx(2Jdt)`, `rzz(2Jdt)`, then the remaining local half rotations, with local replacement Kraus maps split across the step. This is a symmetric product-step implementation of the unitary and local channels. The exact piecewise-constant SciPy Liouvillian/Floquet map is an independent reference; E11 reuses saved E10 Floquet data for the matched quantum grid.

### 2.4 Trotter and numerical validation

**Verified numerical results.** The E10 Aer integrator was previously checked against independent SciPy full-master-equation/Floquet results. The E11 validation file reports:

| Check | Saved result |
|---|---:|
| (J=0), quantum versus mean-field local Bloch trajectory | max absolute error (2.4394×10^{-11}) |
| E10.1 isolated replacement PRC, 120 cases | max phase error (2.2204×10^{-16}) rad |
| E10.2 exact stroboscopic map, 1,830 comparisons | max complex error (1.4697×10^{-14}) |
| Independent classical Bloch-map check, 1,800 steps | max complex error (2.1123×10^{-15}) |
| DOP853 tighter-vs-looser tolerance comparison | max difference (3.7685×10^{-9}) |
| Bloch-vector norm range in validation trajectory | .7268 to 1.0000 |

These validate the listed implementation checks. They do not make every simulated parameter point an exact solution, and the Qiskit finite-step propagation still has a discretization error. The E10 convergence evidence and E11 values are in `E11_1_validation/validation.csv` and the E10 output manifest.

## 3. Matched product-state mean-field equations

### 3.1 Derivation

**Analytical derivation.** Define ( r_i=(x_i,y_i,z_i)), and close two-site expectations by

\[
\langle A_SB_L\rangle\approx\langle A_S\rangle\langle B_L\rangle,
\quad\text{equivalently }\rho_{SL}\approx\rho_S\otimes\rho_L.
\]

The resulting six real equations are

\[
\dot{\mathbf r}_S=\mathbf B_S\times\mathbf r_S+k(t)(\hat z-\mathbf r_S),
\quad \mathbf B_S=(2Jx_L,\omega_S,2Jz_L),
\]

\[
\dot{\mathbf r}_L=\mathbf B_L\times\mathbf r_L+\gamma_L(-\hat y-\mathbf r_L),
\quad \mathbf B_L=(2Jx_S,\omega_L,2Jz_S).
\]

The reset terms contract the relevant Bloch vector toward the target. The Hamiltonian produces precession in a field containing the other oscillator’s (x,z) components. The factor (2J) follows from the Pauli commutators and was checked against direct density-matrix derivatives with tensor ordering used by E10.

The ODE uses SciPy DOP853 and segments every integration interval at light-pulse edges. Default E11 tolerances are (rtol=2×10^{-9}, atol=2×10^{-11}); daily stroboscopic residual tolerance is (10^{-7}), requiring three consecutive passing cycles. A nonconverged 180-day case remains “not demonstrated,” not “impossible.”

### 3.2 What this comparison can establish

The quantum–mean-field comparison tests whether the specific product-state closure reproduces the quantum model’s one-body observables. A mismatch establishes that correlations matter to this closure in that regime. It does **not** establish that all classical oscillator models fail: the phase and SL models below are separate functional comparisons with independently chosen (K) and μ, not a one-to-one mapping of (J).

## 4. E11.1 and E11.2: validation and matched grid

### 4.1 Isolated PRC

**Verified numerical result.** At (J=0), the local SCN affine Bloch update is exactly the same partial replacement rule as the quantum channel. Over 120 E10.1 phase/pulse cases, maximum classical–quantum PRC discrepancy is (2.22×10^{-16}) rad. This is an algebraically expected equality, not evidence of quantum advantage. The classical map preserves the full vector update ( r'=(1-p) r+pẑ); its phase shift depends on the phase extraction from (z+ix).

### 4.2 Grid protocol and locking counts

The matched set contains 48 driven cases and four no-light controls. The quantum side reuses saved E10.3 Floquet results; mean-field is integrated from each of three initial phase pairs for up to 180 days. Classification is threshold-sensitive and additionally requires stable strobes, valid phase amplitude, 1:1 winding and frequency agreement.

| Minimum amplitude threshold | Quantum classified joint-locked | Mean-field classified joint-locked | Disagreement count (symmetric difference) |
|---:|---:|---:|---:|
| .1 | 17 | 17 | 0 |
| .2 | 10 | 11 | 1 |
| .3 | 4 | 7 | 3 |

**Interpretation.** The close counts at .1/.2 show broad functional overlap on this grid. Differences at .2/.3 are concentrated near amplitude cutoffs; they should not be treated as a robust model-level superiority. The threshold changes are evidence that classification depends on the operational amplitude criterion.

At threshold .2, the recorded disagreement is `p0.15_J0.01_g0.05`: mean-field Liver minimum amplitude is about .229 (passes) while the quantum value is about .179 (fails). Other cases that did not converge within 180 days are explicitly retained as nonconverged; finite simulation does not prove that an attractor is absent.

The largest sweep is not a matched jet-lag experiment: quantum grid values come from E10’s Floquet map and mean-field uses independent ODE dynamics. The detailed per-case metrics, complex Fourier coefficient, phase winding, mismatch, initial-state spread, convergence and runtime are in `E11_2_matched_sweep/runs/matched_sweep.csv`.

## 5. E11.3: connected correlations and mean-field discrepancy

### 5.1 Exact local correction terms

Let

\[
C_{ab}=\langle\sigma_a^S\sigma_b^L\rangle-
\langle\sigma_a^S\rangle\langle\sigma_b^L\rangle,
\quad a,b\in\{x,y,z\}.
\]

**Analytical derivation.** The exact quantum local equations split into the mean-field right-hand side plus

\[
\mathbf f_{\rm corr}=2J(-C_{yz},-C_{zx}+C_{xz},C_{yx},
-C_{zy},-C_{xz}+C_{zx},C_{xy}),
\]

ordered as ((\dot x_S,\dot y_S,\dot z_S,\dot x_L,\dot y_L,\dot z_L)). The Liver complex equation is

\[
\dot w_L=(i\omega_L-\gamma_L)w_L-2iJ\langle Y_L\rangle w_S
+2J(C_{xy}-iC_{zy}).
\]

The report’s tests compare the direct quantum local derivative with `mf_rhs + correlation_correction` for a random physical density matrix and verify all six components to near machine precision. Connected correlations are not synonymous with entanglement: separable states may have (C_{ab}\ne0).

### 5.2 Selected trajectories

For (p=.25,γ_L=.02), three couplings were analyzed. Means are over the saved trajectory; concurrence and mutual information are quantum diagnostics. “Correction vs deviation” is temporal Pearson correlation between the correction norm and local state difference, not a causal estimate.

| (J\ (h^{-1})) | mean \(\|C\|_F | RMS \(\|f_{corr}\| | RMS Q–MF Bloch difference | Pearson (r) | mean local purity | mean global purity | mean concurrence | mean MI (bits) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .001 | .0782 | .000217 | .01523 | .9923 | .9121 | .9080 | .0398 | .0139 |
| .005 | .2277 | .002784 | .17648 | .9829 | .8520 | .7835 | .0659 | .0705 |
| .01 | .1966 | .005092 | .24812 | .9253 | .7702 | .6402 | .0000 (trajectory mean) | .0533 |

The mean concurrence of zero at (J=.01) despite nonzero connected correlations and mutual information is a useful reminder that the three quantities are distinct. Correlation corrections and Q–MF deviations increase over this selected range, although the raw correlation Frobenius norm is not monotonic from .005 to .01. No “correlation-removal” nonlinear diagnostic was run.

## 6. E11.4: classical phase oscillator

The functional phase model is

\[
\dot\phi_S=\omega_S+K\sin(\phi_L-\phi_S)+F(t)\sin(\phi_*-\phi_S),
\quad
\dot\phi_L=\omega_L+K\sin(\phi_S-\phi_L).
\]

Here φ*=0, (K) is independent of quantum (J), and the same 24 h schedule and .5 h pulse width are used. (F) is fit against isolated E10.1 PRC data; for (p=.25), the fit instead uses the analytical E10 single-reset formula extrapolated over 24 phase samples. This is not an independent biological calibration.

| Pulse probability (p) | fitted (F\ (h^{-1})) | PRC RMSE | max absolute residual | Calibration source |
|---:|---:|---:|---:|---|
| .15 | .35476 | .00980 rad | .01831 rad | E10.1 Qiskit PRC |
| .25 | .68184 | .02574 rad | .05287 rad | E10 analytic reset map, extrapolated |

The sweep uses (p=.15,.25), (K=.001,.005,.01,.02,.05 h^{-1}), three initial phase pairs, and 180 days. All 10 combinations failed the requirement that all initial states converge to the same strobe within tolerance. They all have one rounded winding in the selected trajectory, but several retain measurable frequency mismatch and large initial-condition spread. Therefore none is reported as validated joint 1:1 locking. This finite-horizon result does not show that a phase model cannot lock; it shows that this parameterization and tested horizon did not demonstrate a unique common periodic state.

## 7. E11.5: Stuart–Landau benchmark

The model is

\[
\dot w_S=[\mu_S(1-|w_S|^2)+i\omega_S]w_S+K(w_L-w_S)
+k(t)(e^{i\phi_*}-w_S),
\]

\[
\dot w_L=[\mu_L(1-|w_L|^2)+i\omega_L]w_L+K(w_S-w_L).
\]

Symmetric (K) is used; (mu=.01,.05,.1 h^{-1}) are illustrative, not physiological. Diffusive coupling is not asserted to equal the quantum XX+ZZ interaction. The light coefficient is calibrated against the (p=.15) isolated E10 PRC; calibration RMSE is .00834, .00834, and .00833 rad for the three μ values. The (p=.25) coupled sweep uses the calibrated scale and the p-derived pulse rate, not a fresh fit to the coupled outputs.

For an isolated dark oscillator, (w=re^{i\phi}) gives

\[
\dot r=\mu(1-r^2)r,\qquad \dot\phi=\omega.
\]

The analytical radial solution is

\[
r(t)=\left[1+(r_0^{-2}-1)e^{-2\mu t}\right]^{-1/2}.
\]

Starting from (r_0=.2), numerical maximum radial error versus this formula is (2.4×10^{-11},3.6×10^{-11},4.1×10^{-10}); time to (r≥.99) is 354, 71, and 35.5 h. The pulse shifts phase by about (-.118) rad, retained through day 30 while amplitude returns to about one. The numerical period check gives 24.4902 h for μ=.01 and 24.5 h for .05/.1 (the .0098 h offset is consistent with the .049 h sampling grid).

The coupled SL grid has six cases (μ=.01,.05,.1; (K=.005,.01)); none of the cases passed the common 1:1 stroboscopic convergence criterion in 180 days. Some individual oscillation amplitudes remain large, but amplitude alone is not frequency locking. These cases are not used for jet-lag comparison.

## 8. E11.6: jet lag and light removal

The selected E10 point is (p=.25,J=.005,γ_L=.02). The quantum trajectory starts from its saved E10 Floquet state; mean-field starts from its own converged fixed point. Each model therefore has its own baseline state. Conditions are unshifted, 6 h delay, 6 h advance, light off, and (J=0) control. Phase and SL models were skipped because their tested parameter sweeps did not establish a pre-perturbation common 1:1 state. This is a reported negative/blocked comparison, not missing data silently filled in.

### 8.1 Schedule shifts

At day 20, offsets are computed against each model’s own unshifted run and are wrapped to π. The common observable recovery criterion is distance of daily Bloch strobes to the final-five-day mean below .01 for three consecutive days. The exact E10 density-matrix strobe Frobenius change is reported separately.

| Model / condition | SCN phase offset (rad) | Liver phase offset (rad) | final SCN/Liver amplitudes | First 3-day observable criterion |
|---|---:|---:|---:|---:|
| Quantum, +6 h delay | −1.5449 | −1.5653 | .7694 / .2994 | day 13 |
| Mean-field, +6 h delay | −1.5384 | −1.5615 | .8811 / .3290 | day 16 |
| Quantum, −6 h advance | +1.6481 | +1.5765 | .7946 / .2987 | day 13 |
| Mean-field, −6 h advance | +1.6594 | +1.5762 | .8873 / .3289 | day 16 |

**Interpretation.** Both descriptions transmit the external schedule shift to the Liver in this selected forced case. Agreement is fairly close for phase offsets. It is not autonomous mutual synchronization: the SCN remains directly driven, and the observation is a new forced periodic response. The values are model outputs, not biological phase-response measurements.

### 8.2 Light-off and no-coupling controls

The light-off quantum control explicitly sets `pulse_p=0` in the E10 configuration. It begins from the previously driven quantum density matrix. After 20 days, quantum SCN/Liver amplitudes fall to .08335/.04505; the daily Bloch strobe change is .01338 and density-matrix strobe change is .00982, so the trajectory does not satisfy the .01 observable recovery criterion. The mean-field dark run ends at amplitudes .2184/.1154 and strobe change .03215; it also does not satisfy the criterion. Both models therefore show finite-time loss of the driven response after light removal in this selected setup, with faster amplitude loss in the quantum trajectory. This does not establish their asymptotic behavior.

The (J=0) control has Liver amplitude approximately zero in both models (about (1.7×10^{-16}) quantum and (6.1×10^{-16}) mean-field), so Liver phase is invalid. SCN is still externally driven. This control illustrates that the Liver response in the selected E11.6 case requires coupling under this setup.

## 9. Interpretation and limitations

### Evidence-supported conclusions

- **Verified numerical result:** E10 isolated replacement PRC and (J=0) local dynamics are reproduced by an exact classical affine/Bloch description.
- **Verified numerical result:** At stronger tested couplings, connected-correlation correction terms accompany larger deviations from the product-state quantum mean-field closure.
- **Verified numerical result:** Both the full quantum model and matched mean-field model produce similar selected forced jet-lag phase shifts.
- **Verified numerical result:** An SL model has a genuine autonomous stable amplitude cycle and retains a pulse-induced phase offset after amplitude recovery in isolation.

### Claims not established

- **Unverified claim:** Quantum correlations improve circadian entrainment or jet-lag recovery. No causal correlation-removal experiment or matched statistically calibrated functional benchmark establishes that.
- **Unverified claim:** The phase or coupled SL model cannot frequency-lock. Tested cases did not converge within 180 days; this is not an impossibility proof.
- **Unverified claim:** The quantum light-off response is an asymptotically stable autonomous rhythm. Only 20 days were examined from one driven-state initial condition.
- **Unverified claim:** Quantum dynamics provide computational advantage. All quantum results are simulated on classical hardware.
- **Unverified claim:** These qubit observables represent actual SCN/Liver biological variables, organ entanglement, or measured physiology. No mapping or calibration supports those statements.

### Fairness and scope

The matched Bloch closure is a controlled approximation test, not a universal classical baseline. The phase-only and SL models have different state spaces and independent coupling parameter (K); both are functional benchmarks. The phase-only model has no amplitude dynamics, so unit amplitude cannot be counted as an amplitude advantage. The SL model has amplitude restoration but its parameters are illustrative. Runtime is not quantum advantage because the quantum reference is run with Qiskit Aer on CPU.

## 10. Reproducibility

Environment: Python 3.12.3, NumPy 2.4.6, SciPy 1.17.1, Matplotlib 3.11.2, Qiskit 2.6.2, Qiskit Aer .18.2, pytest 9.2.0, `qc-clock-model` .1.0. The final full-suite run finished with **31 passed in 8.71 s**. The exact commands, input/output hashes, and per-stage metadata are stored in `Experiment/outputs/e11_classical_quantum_benchmark_20261224/experiment_manifest.json`; a source snapshot and config are adjacent to the raw outputs. No E1–E10 source/results were edited. E11 data files are incrementally saved; the final report and manifest describe finite-time limits and skipped cases.

## 11. Figures

Each listed figure is available as both PNG and PDF in `Experiment/outputs/e11_classical_quantum_benchmark_20261224/figures/`.

1. `E11_1_isolated_PRC_validation` — quantum versus affine classical PRC.
2. `E11_2_quantum_vs_mean_field_amplitude` — paired Liver Fourier amplitude maps.
3. `E11_2_entrainment_classification` — threshold-sensitive joint-lock counts.
4. `E11_3_correlation_corrections` — correction and observable deviations over time.
5. `E11_3_weak_to_strong_coupling` — RMS corrections and Q–MF difference by (J).
6. `E11_4_classical_phase_benchmark` — PRC fit and frequency residuals.
7. `E11_5_amplitude_recovery` — isolated SL amplitude recovery and un-restored fixed-radius reference.
8. `E11_6_jetlag_comparison` — phase change after a 6 h delay.
9. `E11_6_light_off_comparison` — amplitude after light removal.
10. `E11_numerical_validation` — saved numerical error checks.

## 12. Project conclusion

E11 supports a balanced narrative: the two-qubit model is a useful quantum simulation representation, but several core single-oscillator and forced-response features are reproduced by classical dynamics. Inter-qubit correlations measurably alter local trajectories relative to product-state closure in selected stronger-coupling cases. That is a real quantum-model distinction from this particular mean-field approximation, while its biological relevance and uniqueness relative to richer classical models remain unknown. The best-supported project result is therefore a careful comparison of representations and limitations, not quantum superiority.
