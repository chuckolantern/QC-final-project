# E12 — Biological Validation of Quantum and Classical Circadian Oscillator Models

## Executive summary

E12 compares four descriptions against the young-rat SCN and liver phase-resetting data in Davidson et al. (2008): the E10 full two-qubit density-matrix model (Q), its E11 six-variable product-state Bloch closure (MF), the E11 phase model (P), and the E11 Stuart–Landau model (SL). The primary split was fixed in advance: fit the six `delay6` tissue/day phase shifts and evaluate frozen parameters on the four `advance6` shifts.

**Main evidence.** The published data were copied as group summaries, transformed with the stated circular phase convention, and their shared-baseline uncertainty covariance was retained. At the selected finite-budget fits, Q and MF both predicted the delay training set reasonably closely (RMSE 1.123 h and 1.204 h) and both had larger advance holdout error (1.652 h and 2.040 h). Q has the lower nominal holdout RMSE by 0.388 h, but the optimizer hit its evaluation cap, the dataset contains only four held-out group means, the prediction uncertainty overlaps substantially, and the frozen Q fit does not consistently outperform MF under matched parameter controls. This is **not sufficient evidence of quantum predictive advantage**.

P did not establish a stable periodic state from the tested initial conditions; its listed RMSE is a penalty artifact and is not a meaningful performance score. SL had valid phases for delay, but its selected fit also stopped at the evaluation cap; its advance Liver day-6 phase was below the phase-amplitude threshold. Q and MF did reproduce a rapid SCN response and delayed Liver response qualitatively, while missing important details, especially early Liver phase and the large Liver day-6 delay overshoot in the delay protocol.

The E12 quantum trajectory was independently checked against the exact piecewise-constant master-equation map at three timesteps. Maximum density-matrix absolute difference was `1.97×10⁻⁵` at `dt=0.1 h` and decreased to `1.23×10⁻⁶` at `dt=0.025 h`; trace, Hermiticity, and positivity checks passed for the saved samples. The simulation is still a classical Qiskit Aer simulation, not a quantum-hardware result.

**Status labels used below:** *Analytical derivation* is an equation implied by the model; *verified numerical result* is computed from saved output and checked; *unverified claim* is not established by this run; *physical interpretation* is a cautious reading; *speculation* is a hypothesis.

## 1. Run identity, provenance, and reproducibility

- Branch: `experiments-e1-e7`
- HEAD: `d5d52a5c96d1a5bbd594c0073a31b843374f5b3f`
- Primary new implementation: [`Experiment/src/qc_clock/experiments/e12.py`](Experiment/src/qc_clock/experiments/e12.py)
- New tests: [`Experiment/tests/test_e12.py`](Experiment/tests/test_e12.py)
- E12 output directory: [`Experiment/outputs/e12_biological_validation_20261224/`](Experiment/outputs/e12_biological_validation_20261224/)
- E1–E11 definitions/results were not edited by this E12 implementation. No branch switch, merge, commit, or push was done.
- Python 3.12.3; NumPy 2.4.6; SciPy 1.17.1; Matplotlib 3.11.2; Qiskit 2.6.2; Qiskit Aer 0.18.2; pytest 9.2.0; local `qc-clock-model` 0.1.0 (from the existing environment).
- Tests: `.venv/bin/python -m pytest -q tests/test_e12.py` → 4 passed; `.venv/bin/python -m pytest -q tests` → 35 passed in 8.47 s.
- Main run: `.venv/bin/python -m qc_clock.experiments.e12 --root outputs/e12_biological_validation_20261224 --max-nfev 12`.
- Qiskit and correlation continuation after the first runner stopped at a CSV schema error: `.venv/bin/python -c 'import json; from pathlib import Path; from qc_clock.experiments.e12 import _save_qiskit_validation,run_correlations; o=Path("outputs/e12_biological_validation_20261224"); p=json.loads((o/"fitted_parameters.json").read_text()); _save_qiskit_validation(o,p["Q"]); run_correlations(o,{"Q_fit":p["Q"],"MF_fit":p["MF"]})'` (same calls and arguments; source now also fixes the schema error and supports reuse of saved fitted parameters).
- Figures: `MPLCONFIGDIR=/tmp/e12-mpl .venv/bin/python outputs/e12_biological_validation_20261224/make_figures.py`.

This is a constrained pilot, not a fully converged global calibration. The optimizer was capped at 12 function evaluations per start (three starts per model). Q, the selected MF run, and the selected SL run report `max_nfev` termination. The E12 fit values are therefore finite-budget best candidates, not settled parameter estimates. Results and this limitation are recorded rather than hidden.

## 2. Biological data and phase convention

### 2.1 Source and experimental meaning

The source is Davidson, Yamazaki, Arble, Menaker, and Block, “Resetting of central and peripheral circadian oscillators in aged rats,” *Neurobiology of Aging* 29(3), 471–477 (2008), DOI [10.1016/j.neurobiolaging.2006.10.018](https://doi.org/10.1016/j.neurobiolaging.2006.10.018). The primary article is [available at PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC1635489/). We used Table 1 young control columns and Figure 1C as specified.

The measured quantity is the first Per1-luciferase peak from cultured tissue explants after more than 24 h in vitro. The article describes detrending and smoothing the bioluminescence time series and using the first post-24-h peak as the phase marker. Figure 1C sets the baseline group peak to phase zero and plots other group peaks relative to it. Consequently, subtracting the young baseline mean separately within each tissue is consistent with the reported baseline-relative convention. These are group-level explant peak-time summaries, not individual animals, continuous in-vivo phase trajectories, or measurements of a quantum observable.

### 2.2 Source values and derived shifts

The raw file [`biological_data_raw.csv`](Experiment/outputs/e12_biological_validation_20261224/biological_data_raw.csv) retains the supplied Table 1 values and sample counts unchanged. The processed file [`biological_phase_shifts.csv`](Experiment/outputs/e12_biological_validation_20261224/biological_phase_shifts.csv) contains the derived values. For each tissue,

\[
\Delta t=\operatorname{wrap}_{24}(t_{\rm peak,condition}-t_{\rm peak,baseline}),\qquad
\operatorname{wrap}_{24}(x)=((x+12)\bmod 24)-12.
\]

Positive means a delay; negative means an advance. `day 0` is defined as zero relative to that tissue’s baseline.

| Protocol | Day | SCN shift (h) | SCN SEM (h) | Liver shift (h) | Liver SEM (h) |
|---|---:|---:|---:|---:|---:|
| delay6 | 0 | 0 | 0 | 0 | 0 |
| delay6 | 1 | +5.4890 | 0.8825 | −0.6860 | 0.5303 |
| delay6 | 6 | +5.8003 | 1.0467 | +7.7337 | 1.2602 |
| advance6 | 0 | 0 | 0 | 0 | 0 |
| advance6 | 1 | −7.7230 | 1.6355 | +0.1726 | 1.2888 |
| advance6 | 6 | −6.3710 | 1.0561 | −5.0108 | 0.7829 |

Independent circular transformation tests reproduce all expected numbers. `SEM_shift = sqrt(SEM_condition² + SEM_baseline²)`. Since day-1 and day-6 shifts share the same estimated baseline within a tissue, their covariance is `SEM_baseline²`. Cross-tissue covariance is unknown and set to zero. The shared-baseline covariance is used in fitting and in the uncertainty draws.

**Phase timing caveat.** Model sampling begins at schedule perturbation day 0 and extracts a baseline-relative phase from a stable, forced periodic state. The study’s day-1/day-6 values are the first explant peaks after culture, grouped by post-shift sampling day. Those are related phase markers but not identical observation processes. The day-0 subtraction and Figure 1C normalization support the circular branch used here; they do not eliminate possible explant/culture-time alignment uncertainty. No extra 24 h was added to optimize agreement.

The primary stimulus was a six-hour shift in a 12 h light/12 h dark schedule. The E10 model’s existing light mechanism is a 0.5 h partial reset pulse, placed at schedule onset (delay at +6 h; advance at −6 h / 18 h modulo 24). This is a documented schedule mapping, not a reconstruction of the full 12:12 light waveform.

### 2.3 Secondary dataset

Kiessling, Eichele, and Oster (2010), [JCI 120(7), 2600–2609](https://www.jci.org/articles/view/41192), contains relevant mouse resetting curves. The accessible material did not provide reliably extractable day-specific Per1 peak means and covariance for a defensible independent numerical prediction. No points were digitized or fabricated, and no cross-species data were pooled. E12.6 is **skipped**; the primary model was not recalibrated to the mouse study.

## 3. Models and observation map

### 3.1 Shared periods and units

The E10/E11 illustrative oscillator periods are retained: `T_S=24.5 h`, `T_L=25.2 h`, and forcing period `T_d=24 h`, with `ω_i=2π/T_i`. These are not calibrated rat free-running periods. Time is in hours; rates and couplings are in `h⁻¹`.

### 3.2 Q: full two-qubit model

**Analytical model.**

\[
H=\frac{\omega_S}{2}Y_S+\frac{\omega_L}{2}Y_L+J(X_SX_L+Z_SZ_L).
\]

The initial state for the reference is the unique physical fixed point of the unshifted 24 h dissipative Floquet map. A light reset pulse acts only on SCN and replaces the local SCN state toward `|0⟩` with net probability `p` over the existing 0.5 h pulse. The Liver relaxes toward `|-Y⟩` at rate `γ_L`. In the existing E10 channel notation,

\[
\dot\rho=-i[H,\rho]+k(t)(\mathcal R_{|0\rangle,S}(\rho)-\rho)
 +\gamma_L(\mathcal R_{|-Y\rangle,L}(\rho)-\rho),\quad
k=-\frac{\ln(1-p)}{0.5\,\mathrm h}\;\text{during the pulse}.
\]

The observable is `w_i=<Z_i>+i<X_i>`, with phase `φ_i=arg(w_i)` and amplitude `|w_i|`. Because free `Y` rotation gives `w(t)∝exp(iωt)`, a positive phase angle means an earlier peak: the model peak-time shift is `Δt=−(24/2π) wrap_rad(φ−φ_baseline)`, then wrapped to 24 h. A phase is invalid if `|w_i|≤0.2`.

The optimizer evaluates a piecewise-constant Liouvillian with SciPy matrix exponentials and a Floquet fixed point. The selected final parameter point is independently propagated with Qiskit Aer using the E10 two-qubit gate/channel implementation; Qiskit is validation, not the fitting backend.

### 3.3 MF: matched Bloch product-state closure

The six real local Bloch coordinates are `r_i=(x_i,y_i,z_i)`, with `ρ_SL≈ρ_S⊗ρ_L` and

\[
\dot{\mathbf r}_S=\mathbf B_S\times\mathbf r_S+k(t)(\hat z-\mathbf r_S),\quad
\mathbf B_S=(2Jx_L,\omega_S,2Jz_L),
\]
\[
\dot{\mathbf r}_L=\mathbf B_L\times\mathbf r_L+\gamma_L(-\hat y-\mathbf r_L),\quad
\mathbf B_L=(2Jx_S,\omega_L,2Jz_S).
\]

The intended structural approximation is the product-state factorization. The same periods, schedule, observable, parameters, and light/Liver reset definitions apply as in Q. Optimizer search uses the E11 fast RK4 daily map; final reported predictions use the DOP853 model function. A direct RK4-versus-DOP853 selected-point comparison is saved in `classical_solver_validation.csv`.

### 3.4 P: classical phase model

\[
\dot\phi_S=\omega_S+K\sin(\phi_L-\phi_S)+F(t)\sin(\phi_* -\phi_S),\quad
\dot\phi_L=\omega_L+K\sin(\phi_S-\phi_L),\quad \phi_*=0.
\]

This model has no amplitude state. Its two parameters are `K` and light-response strength `F`; `K` is not assumed equal to quantum `J`. A valid reportable trajectory requires a phase-valid periodic prestate from multiple initial conditions.

### 3.5 SL: Stuart–Landau model

\[
\dot w_S=[\mu(1-|w_S|^2)+i\omega_S]w_S+K(w_L-w_S)+k(t)(e^{i\phi_*}-w_S),
\]
\[
\dot w_L=[\mu(1-|w_L|^2)+i\omega_L]w_L+K(w_S-w_L).
\]

The restricted fit has shared `μ`, symmetric diffusive coupling `K`, and light probability/strength scale `p`. It is an amplitude-restoring functional benchmark, not an exact reduction of the quantum Hamiltonian or a biologically calibrated model.

### 3.6 Initial conditions, periodic state, and objective

For Q, the pre-shift state is the unique Floquet fixed point. MF, P, and SL use the model’s unshifted driven one-period map and the E11 initial family `((0,0),(π/2,π/2),(π,−π/2))` for convergence checks. Candidate predictions use the periodic state returned by the respective map solver, and a phase amplitude threshold of 0.2. Q and MF each have three free fit parameters; P has two; SL has three. The period values and observable convention remain fixed.

The delay fit minimizes the four whitened circular residuals in order SCN day 1/day 6, Liver day 1/day 6, using the shared-baseline covariance. Invalid phase observations receive an explicit penalty and are not silently removed. This is a small-data least-squares calibration with three starts, not a Bayesian posterior or animal-level likelihood.

## 4. Calibration and held-out predictions

### 4.1 Parameter candidates

| Model | Fitted candidate | Three-start status | Prestate check | Interpretation |
|---|---|---|---|---|
| Q | `p=0.30299`, `J=0.01282`, `γ_L=0.01388 h⁻¹` | best cost; `max_nfev=12` | unique Q Floquet attractor; residual `6.33×10⁻¹⁶`, subleading radius 0.7074 | finite-budget candidate, optimizer not converged |
| MF | `p=0.39751`, `J=0.02581`, `γ_L=0.01349 h⁻¹` | best cost; `max_nfev=12` | two initial states converge; one fails (radius 1.175) | candidate’s basin dependence remains unresolved |
| P | `K=0.01`, `F=0.35` | all three returned fixed penalty / no improvement | all three fail; residual ≈0.179, radius ≈1.0001 | no valid periodic-state prediction; parameters not identified |
| SL | `p=0.59997`, `K=0.00480`, `μ=0.00104 h⁻¹` | best cost; `max_nfev=12` | all three converge; radius ≈0.9219 | finite-budget candidate, near lower `μ` bound; not converged |

The actual bounds in `e12.py` are Q/MF: `p∈[0.01,0.6]`, `J∈[0,0.05]`, `γ_L∈[0.001,0.1]`; P: `K∈[0,0.05]`, `F∈[0.001,2]`; SL: `p∈[0.01,0.6]`, `K∈[0,0.05]`, `μ∈[0.001,0.1]`. The optimizer log records P starts `(0.01,0.35)`, `(0.025,0.8)`, `(0.045,0.15)` in `(K,F)` order. Its apparent zero-cost progress is a fixed invalid-state penalty plateau, not fit success. **Do not treat the P parameter fit as valid.** P is excluded from ranking because the periodic-state/phase check fails.

### 4.2 Scores (descriptive only)

| Model | delay6 training RMSE (h) | delay6 MAE (h) | advance6 holdout RMSE (h) | advance6 MAE (h) | Valid phases? |
|---|---:|---:|---:|---:|---|
| Q | 1.123 | 0.932 | 1.652 | 1.260 | yes, all four outputs |
| MF | 1.204 | 1.000 | 2.040 | 1.496 | yes, all four outputs |
| P | 5.569* | 4.927* | 5.598* | 4.819* | no; scores are invalid-phase penalty artifacts |
| SL | 1.948 | 1.585 | 3.317 | 2.314 | no on advance Liver day 6 |

`*` P scores must not be used as model errors because all reported phases failed validity. SL holdout RMSE also mixes an invalid phase with valid ones and is descriptive only. Q’s nominal holdout difference from MF is 0.388 h over four summary observations, without a valid inferential test.

| Protocol/day | Tissue | Observed (h) | Q (h) | MF (h) | SL (h) | P |
|---|---|---:|---:|---:|---:|---|
| delay6 / 1 | SCN | +5.489 | +5.668 | +5.645 | +3.798 | invalid |
| delay6 / 6 | SCN | +5.800 | +6.345 | +6.344 | +5.873 | invalid |
| delay6 / 1 | Liver | −0.686 | +1.137 | +1.079 | +0.642 | invalid |
| delay6 / 6 | Liver | +7.734 | +6.553 | +6.197 | +4.485 | invalid |
| advance6 / 1 | SCN | −7.723 | −4.621 | −3.825 | −4.753 | invalid |
| advance6 / 6 | SCN | −6.371 | −5.655 | −5.690 | −6.619 | invalid |
| advance6 / 1 | Liver | +0.173 | −0.308 | −0.517 | +0.284 | invalid |
| advance6 / 6 | Liver | −5.011 | −5.753 | −5.727 | −10.937 (invalid amp) | invalid |

Model predictions at all daily samples are in `prediction_trajectories.csv`; the table above is only at observed days. No interpolation is represented as biological data.

### 4.3 Interpretation of the observed dynamics

**Verified numerical result:** the Q and MF candidate models predict SCN day-1 delay close to the observed +5.489 h, maintain a roughly six-hour SCN delay by day 6, and carry a delayed response to the Liver by day 6. They both miss the small/negative Liver day-1 delay observation and underpredict the delay6 Liver day-6 shift (+7.734 h). For advance, they underpredict the magnitude of SCN day-1 advance (−7.723 h), but give closer day-6 SCN and Liver shifts. That is a mixed prediction pattern, not a global fit success.

The holdout data are not a “new animal” sample; they are different schedule conditions from the same published aggregate table. The mean/SEM uncertainty propagation draws preserve the within-tissue shared-baseline covariance but do not recover experimental animals.

## 5. Uncalibrated reference and matched-parameter comparisons

Existing E10/E11 settings (`Q/MF: p=.25,J=.005,γ=.02`; `P: K=.02,F=.681843...`; `SL: p=.25,K=.01,μ=.05`) are saved in `uncalibrated_parameters.json`. Q and MF delay RMSEs are 2.467 h and 2.677 h; advance RMSEs are 3.131 h and 3.361 h. P and SL reference points fail the required periodic-state/phase-validity checks in parts of the comparison, so their raw penalized scores are not meaningful. The candidate fit improves delay scores for Q and MF but has not converged fully.

Matched controls are saved in `matched_parameter_predictions.csv`. With Q-fit parameters, Q has delay RMSE 1.123 h, while MF at the same parameters has RMSE 2.026 h. With MF-fit parameters, Q has RMSE 6.202 h and some invalid phases, while MF has 1.204 h. These same-parameter differences show that retaining correlations can change local trajectories; they do not yet establish that correlations consistently improve experimental prediction. Independent optimization also allows parameter confounding.

## 6. Quantum correlation diagnostics

For `C_ab=<σ_a^Sσ_b^L>−<σ_a^S><σ_b^L>`, E11’s exact decomposition is reused:

\[
\dot w_L=(i\omega_L-\gamma_L)w_L-2iJ\langle Y_L\rangle w_S+2J(C_{xy}-iC_{zy}).
\]

The related full local Bloch correction vector is the connected-correlation term added to the product-state right-hand side. E11 tests verify the six derivative components against direct density-matrix derivatives to floating-point precision; E12 uses those same implementations. Connected correlation is not synonymous with entanglement.

E12 records 1,152 time samples across both parameter sets (`Q_fit`, `MF_fit`) and both protocols. Across these runs, the largest saved correlation Frobenius norm is 0.3342, largest correction norm 0.01884 (model units per hour), and largest Q–MF local Bloch distance 0.7182. Those maxima combine different parameter sets/protocols and are not a single trajectory summary. The key caution is that the MF model’s validity depends on starting state for the MF-fit parameter candidate, while its same-parameter trajectories may diverge substantially from Q. This demonstrates model-structure sensitivity in the tested settings, not causal proof that a correlation term explains the biological residuals.

No evidence here supports entanglement between real SCN and liver organs. Concurrence, local/global purity, and mutual information are diagnostics of the modeled two-qubit density matrix only.

## 7. Robustness, identifiability, and model limitations

- **Published SEMs:** 1,000 multivariate Gaussian draws of group-mean shifts were made with the shared-baseline covariance. Median RMSE ranges overlap; for example Q/MF delay median 1.396/1.453 h and advance median 1.854/2.195 h. These are fixed-prediction uncertainty propagation draws, not animal bootstrap or parameter posterior samples. See `summary_uncertainty_sensitivity.csv`.
- **Initial conditions:** Q has a unique Floquet attractor at its candidate point. MF’s fitted candidate converges from two of three E11 initial states and fails from one. SL converges from all three listed starts. P fails all three. More basin testing is needed before asserting unique long-time response for MF/SL.
- **Optimizer starts/bounds:** all three starts and optimizer messages are in `optimizer_runs.csv`. Q/MF/SL best runs reached 12-call caps, so parameters and ranking may move with budget. P failed to make progress and has a parameter/bounds inconsistency as noted above. Parameter identifiability is weak with only four delay-fit phase shifts (three parameters for Q/MF/SL) and no measured amplitudes.
- **Periods and schedule:** periods are illustrative; 0.5 h pulse is not a six-hour light exposure. Sensitivity to biologically measured rat periods, pulse width, actual 12:12 waveform, and phase-alignment uncertainty was not completed.
- **Observation model:** phase is inferred from a single complex Bloch observable and thresholded at amplitude 0.2. The biological marker is an ex-vivo gene-expression peak; its waveform, amplitude, culture delay, and tissue-specific phase relation are not fitted.
- **Protocol split:** only delay6 is used for calibration; advance6 is held out and not retuned. The small held-out set is four aggregate values, so no significance claim is made. Reverse validation was not run.
- **Secondary dataset:** omitted due unavailable reliable machine-readable phase means/covariance; no claims of cross-species validation.
- **Biology:** an illustrative two-qubit “SCN/Liver” encoding is not evidence that real organs behave as qubits. No physiological calibration, microscopic quantum mechanism, human validation, or quantum computational advantage is established.

## 8. Numerical validation

### 8.1 Qiskit Aer versus exact reference

Qiskit Aer trajectories from the same Q Floquet prestate were compared with independent exact piecewise-constant SciPy master-equation propagation at `dt=0.1, 0.05, 0.025 h`, for delay and advance at days 1 and 6.

| `dt` (h) | Maximum density-matrix absolute error | Trace error max | Hermiticity Frobenius error max | Minimum eigenvalue min |
|---:|---:|---:|---:|---:|
| 0.1 | 1.973×10⁻⁵ | <7.2×10⁻¹³ | <1.1×10⁻¹⁵ | 0.0318 |
| 0.05 | 4.932×10⁻⁶ | <7.7×10⁻¹³ | <2.7×10⁻¹⁵ | 0.0318 |
| 0.025 | 1.232×10⁻⁶ | <6.3×10⁻¹³ | <2.0×10⁻¹⁵ | 0.0318 |

The approximately fourfold error reduction when halving `dt` is consistent with the expected second-order symmetric product-step error. Density matrices remain trace-one to numerical precision, Hermitian to numerical precision, and positive in the sampled checks. The Qiskit implementation uses the E10 circuit tensor ordering and two-qubit `rxx/rzz` interaction sequence; the independent superoperator benchmark provides an external numerical reference. The saved file is `qiskit_validation.csv`.

### 8.2 Classical numerical checks

E11’s DOP853 versus tighter-tolerance validation and independent Bloch-map checks are retained in E11 output. E12 optimizer uses fast RK4 for MF search and DOP853 for reported MF predictions; `classical_solver_validation.csv` records a selected-point RK4 versus DOP853 comparison. The largest circular phase difference at observed days was `3.62×10⁻⁴ h` (SCN day 1); the other three were below `3.4×10⁻⁵ h`. This validates the selected candidate’s search-step approximation at those sample times, not optimizer convergence elsewhere in parameter space.

### 8.3 Test evidence

New tests cover circular shifts, phase-sign convention, shared-baseline covariance, and raw-table preservation. The full existing test suite reports 35 passed in 8.47 s. Tests validate implementation invariants; they do not validate the biological model or prove fit identifiability.

## 9. Required figures

All nine priority figures have PNG and PDF versions under `Experiment/outputs/e12_biological_validation_20261224/figures/`:

1. `E12_biological_phase_shift_data` — source group means and SEM.
2. `E12_uncalibrated_model_comparison` — E10/E11 reference settings; invalid phases marked.
3. `E12_calibration_delay6` — fitted candidate trajectories and delay data.
4. `E12_holdout_advance6` — frozen delay-fit candidates versus held-out advance data.
5. `E12_model_error_comparison` — descriptive training/holdout RMSE; invalid points omitted.
6. `E12_internal_desynchronization` — model SCN-minus-Liver phase response.
7. `E12_correlation_diagnostics` — connected corrections and Q–MF local-state distance.
8. `E12_parameter_robustness` — summary-mean SEM propagation.
9. `E12_numerical_validation` — Aer timestep convergence against exact propagation.

The plots use only the two measured post-shift days and the model’s explicitly labeled daily simulation samples. The lines between measured day markers are simulations, not interpolated biological measurements.

## 10. Scientific conclusions

### Supported by this run

- The supplied young-rat Table 1 means reproduce the specified circular phase shifts, and the baseline-relative interpretation is consistent with the paper’s Figure 1C convention.
- Under the finite-budget candidate fits, both Q and MF capture much of the delay6 phase response and predict broadly similar advance6 response. Their nominal holdout errors are of the same order as the reported SEMs.
- The selected Q candidate has a unique physical Floquet steady state, and its Qiskit Aer trajectory converges toward the independent exact master-equation result as timestep decreases.
- Inter-qubit connected correlations modify model-local dynamics relative to product-state closure in the tested settings.

### Not established

- A robust quantum predictive advantage over MF or other classical models.
- Converged, identifiable biological parameter estimates.
- A valid phase-model periodic response for the tested P parameterization.
- Robust long-time MF attractor independence from initial state at the fitted candidate.
- Physiological calibration of the two-qubit Hamiltonian, actual organ entanglement, a quantum mechanism for circadian resetting, human relevance, or quantum computational advantage.

**Overall assessment:** this E12 pilot narrows the biological claim. Q and MF both give plausible but imperfect phase predictions; their held-out performance is not decisively different with this dataset. The most responsible narrative is a preliminary comparison of a quantum representation against a matched product-state closure, with explicit evidence that the quantum representation is not yet shown to predict biological resetting better. More optimizer budget alone is not enough: model-period and light-waveform calibration, phase-observation alignment, identifiability, and independent biological replication are also required.
