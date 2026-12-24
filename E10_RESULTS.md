# E10 Results — Phase-Sensitive Dissipative Driving and Entrainment

**執行 branch:** `experiments-e1-e7`  
**Git HEAD:** `d5d52a5c96d1a5bbd594c0073a31b843374f5b3f`  
**E10 output root:** [`Experiment/outputs/e10_phase_sensitive_20261224/`](Experiment/outputs/e10_phase_sensitive_20261224/)  
**主要實作:** [`Experiment/src/qc_clock/experiments/e10.py`](Experiment/src/qc_clock/experiments/e10.py)  
**E10 tests:** [`Experiment/tests/test_e10.py`](Experiment/tests/test_e10.py)

本文件區分 **Analytical derivation**、**Verified numerical result**、**Physical interpretation**、**Unverified claim** 和 **Speculation**。所有數值來自上述 branch 的 E10 CSV/NPZ 輸出；沒有把圖表上的趨勢當成未量化的證明。

## Executive summary

- **模型：** two-qubit driven-dissipative model，保留 (H_0=(\omega_S/2)Y_S+(\omega_L/2)Y_L+J(X_SX_L+Z_SZ_L))。SCN 每 24 h 接受 0.5 h 固定 target partial-replacement pulse；Liver 只透過 (J) 耦合，並可受 local replacement relaxation 至 (|-Y\rangle\langle-Y|=(I-Y)/2)。連續 SCN restoration 不在主模型，只作 control。
- **E10.1：** 120 個 Qiskit single-qubit PRC cases。Partial-reset phase response 與解析 map 符合至約 (2.2\times10^{-16}) rad；weak-(p) scaling exponent 為 1.0246。無 restoration 時 phase offset 在 7 cycles 保持；加入舊 restoration 後衰減至約 (1.33\times10^{-5}) rad。
- **E10.2：** 30 組 Qiskit daily map trajectories 對解析 stroboscopic map 的最大複數誤差 (1.47\times10^{-14})。(p=0) 沒有唯一吸引 fixed point。弱 pulse 的 convergence 很慢，60 天時 (p=.05) 尚未到 fixed point。
- **E10.3：** 52 個 exact one-period Floquet cases（48 個 light parameter sweep + 4 個 no-light controls）；48 個具唯一、physical Floquet fixed point。以 (r_{L,XZ}>0.2) 為預先指定的主要 phase-validity 門檻，10 個 coupled driven cases 通過；門檻 0.1/0.3 時分別為 17/4 個。(J=0) 的 Liver XZ response 約為零。這支持**部分參數區的外力驅動 periodic Liver response**，不支持 autonomous synchronization。
- **E10.4：** 在選定 (p=.25,J=.005,\gamma_L=.02\,h^{-1}) Floquet state 上施加 +6 h light schedule shift。SCN 與 Liver 最後相對 unshifted control 分別偏移約 (-1.545) 和 (-1.565) rad，振幅全程高於 0.2；每日 density-matrix strobe change 連續三天低於 (10^{-3}) 的第一天為 day 16。這是新 forced periodic orbit 的收斂，不是回到原 phase。
- **數值驗證：** Qiskit finite-pulse vs exact Floquet Frobenius error 隨 (dt=.1,.05,.025) h 以約四倍比例下降；SciPy DOP853 master-equation reference 顯示相同趨勢。完整測試為 **25 passed**。
- **主要限制：** reset channel 是 phenomenological light hypothesis；沒有 lux、生物 PRC 或時計輸出標定；只對選定 case 做直接多 initial-state evolution；沒有完整、獨立的 classical two-oscillator benchmark；phase validity 以 XZ amplitude 門檻操作性定義。Floquet periodicity 是 periodic forcing 的數學結果，不是暗處自主 limit cycle。

## 1. Repository、環境與可重現性

### 1.1 狀態

執行時 branch/HEAD 如文件開頭所列。開始前 E1–E9 baseline 測試為 20 passed；實作 E10 後完整 suite 為 25 passed in 10.07 s。Git 中沒有被修改的 tracked files；E10 新程式、E10 test 和輸出位於新路徑。未切換 branch、merge、commit 或 push。E1–E9 output 未覆寫。

環境是 repository 現有 `Experiment/.venv`：Python 3.12.3、`qc-clock-model` 0.1.0、Qiskit 2.6.2、Qiskit Aer 0.18.2、NumPy 2.4.6、SciPy 1.17.1、Matplotlib 3.11.2、pytest 9.2.0。版本與執行命令記於 [`experiment_manifest.json`](Experiment/outputs/e10_phase_sensitive_20261224/experiment_manifest.json)，pytest 輸出在 [`pytest_full.log`](Experiment/outputs/e10_phase_sensitive_20261224/pytest_full.log)。

### 1.2 Reproduction commands

從 repository root 執行：

```bash
MPLCONFIGDIR=/tmp/qc_mpl_cache PYTHONPATH=Experiment/src Experiment/.venv/bin/pytest -q Experiment/tests
MPLCONFIGDIR=/tmp/qc_mpl_cache PYTHONPATH=Experiment/src Experiment/.venv/bin/python -m qc_clock.experiments.e10 --root Experiment/outputs/e10_phase_sensitive_20261224 --stage e10.1
MPLCONFIGDIR=/tmp/qc_mpl_cache PYTHONPATH=Experiment/src Experiment/.venv/bin/python -m qc_clock.experiments.e10 --root Experiment/outputs/e10_phase_sensitive_20261224 --stage e10.2 --days 60
MPLCONFIGDIR=/tmp/qc_mpl_cache PYTHONPATH=Experiment/src Experiment/.venv/bin/python -m qc_clock.experiments.e10 --root Experiment/outputs/e10_phase_sensitive_20261224 --stage e10.3
MPLCONFIGDIR=/tmp/qc_mpl_cache PYTHONPATH=Experiment/src Experiment/.venv/bin/python -m qc_clock.experiments.e10 --root Experiment/outputs/e10_phase_sensitive_20261224 --stage e10.4
MPLCONFIGDIR=/tmp/qc_mpl_cache Experiment/.venv/bin/python Experiment/outputs/e10_phase_sensitive_20261224/make_figures.py
```

Run statuses、parameters、runtime、raw-file SHA-256 在各階段 `status.json`；全域版本與 hashes 在 `experiment_manifest.json`。各 stage 具有 incremental per-run checkpoint（E10.1 kicks、E10.2 initial-condition maps、E10.3 Floquet cases、E10.4 conditions）。

## 2. Physical model and implementation

### 2.1 Hamiltonian、初態、observable

**Analytical model definition：**

\[
H_0=\frac{\omega_S}{2}Y_S+\frac{\omega_L}{2}Y_L+J(X_SX_L+Z_SZ_L),\quad
\omega_S=\frac{2\pi}{24.5\,h},\quad \omega_L=\frac{2\pi}{25.2\,h}.
\]

External forcing period (T_d=24\,h)。這些都是 illustrative parameters，沒有被擬合成生理常數。初始 local pure states 為 (R_Y(\phi_S)|0\rangle\)、(R_Y(\phi_L)|0\rangle)，可用 local depolarizing mixture 指定初始 XZ amplitude；兩 qubits 合成 product state。Floquet initial-convergence check 使用三組 phase pairs ((0,0),(\pi/2,\pi/2),(\pi,-\pi/2))。

對每個 subsystem 定義
\[
w=z+ix=\langle Z\rangle+i\langle X\rangle,\quad r_{XZ}=|w|,\quad \phi=\operatorname{atan2}(x,z).
\]
當 (r_{XZ}\le0.2) 時，phase 不視作可靠的 operational oscillator phase；低振幅控制仍保存數值，但不作 locking 解讀。

### 2.2 Light channel and Liver relaxation

SCN fixed target 為 
\[
|\psi_*\rangle=R_Y(0)|0\rangle=|0\rangle,
\quad L_0(t)=\sqrt{k(t)}|\psi_*\rangle\langle0|,\quad
L_1(t)=\sqrt{k(t)}|\psi_*\rangle\langle1|.
\]
白天 pulse 內 (k=-\ln(1-p)/\tau)，外部 light pulse 以外 (k=0)。主設定 (\tau=0.5\,h)，每日同一 schedule 時點；E10.4 將 pulse start 後移 6 h。其有限時間 channel 是
\[
\mathcal E_p(\rho)=(1-p)\rho+p\rho_*\operatorname{Tr}\rho,
\quad K_0=\sqrt{1-p}I,\ K_{1,2}=\sqrt p|\psi_*\rangle\langle0,1|.
\]
固定 target 不依賴當前狀態或其 phase。這是 **phenomenological dissipative light hypothesis**，不是 retinal light signaling 的 microscopic derivation。

Liver local phase-covariant replacement target 為 
\[
\tau_L=(I-Y)/2=|-Y\rangle\langle-Y|,
\quad\mathcal L_L(\rho)=\gamma_L(\mathcal R_L(\rho)-\rho).
\]
它保留 SCN reduced marginal 並把 Liver 拉向正 (\omega_L) 的 local ground state。這與舊 E8/E9 `+Y` amplitude-damping implementation 不同，也不是 autonomous amplitude stabilization。主 sweep (\gamma_L=.01,.02,.05\,h^{-1})，並含 (\gamma_L=0) controls。

### 2.3 Qiskit 與 reference implementation

Qiskit Aer density-matrix backend 以 full (4\times4\) density matrix 跑 two-qubit cases。Local (Y) precession 使用 `ry(omega*dt/2)`；coupling gates 使用 `rxx(2*J*dt)` 和 `rzz(2*J*dt)`。對 SCN pulse 和 Liver reset 採對稱 half-channel / Hamiltonian / half-channel splitting；時間步與 0.5 h pulse boundary 對齊。Qiskit tensor order 按 (|q_1q_0\rangle)，unit tests 以 Bell state、partial trace 和 composing replacements 驗證。

Floquet reference 直接建構 column-major vectorization 的 (16\times16) Liouvillian superoperator，對 pulse-on 和 pulse-off constant segments 使用 matrix exponential，再組成一週期 channel。它保留完整 two-qubit state，不是 product-state replacement。另以獨立 SciPy DOP853 master-equation solver 積分 full (4\times4) density matrix並在 pulse edges 分段。Floquet map 是數值精度下的 segment-exact exponential；Qiskit finite pulse 仍是 timestep splitting。

測試包括 Kraus completeness/CP、(p=0,1) limits、trace/positivity、partial replacement on Bell state、composition、Liver target (\langle Y\rangle=-1)、PRC formula，以及 Qiskit/SciPy dt refinement。完整結果見 `pytest_full.log`。

## 3. E10.1 — Phase response curve

### Setup

SCN isolated ((J=0))，無連續 restoration；24 initial phases (\phi_n=2\pi n/24)，(p=.01,.025,.05,.10,.15)。共 120 Qiskit kick runs。Phase shift 以 wrapped difference 計算：
\[
\Delta\phi=\arg(w'/w),\qquad w'=(1-p)w+p e^{i\phi_*}.
\]
初態 (r=1\)、(\phi_*=0)。

### Analytical derivation and verified result

對 (w=e^{i\phi})：
\[
\Delta\phi=\arg[(1-p)+pe^{-i\phi}],\quad
r'=|(1-p)e^{i\phi}+p|,
\quad \Delta\phi\simeq p\sin(-\phi)\quad(p\ll1).
\]
Qiskit 與 exact replacement prediction 最大絕對差在所有 120 cases 中約 (2.2\times10^{-16}\) rad。最大 phase-response magnitude：

| (p) | max (|\Delta\phi|) (rad) | minimum (\Delta r_{XZ}) |
|---:|---:|---:|
| .01 | .0101007 | −.02 |
| .025 | .0256354 | −.05 |
| .05 | .0525831 | −.10 |
| .10 | .1106572 | −.20 |
| .15 | .1767516 | −.30 |

在 (p=.01,.025,.05) 三點的 log-log fit exponent 為 **1.02462**，支持 weak-(p) 一階相位反應。替換機制也會改變 amplitude；它不只是 phase kick。

### Original X-drive control

程式另外模擬原 Hamiltonian Y precession 加 0.5 h X drive，取 α=0.05 rad，並扣除同時間 free-running control。理想 instantaneous isolated (R_X(\alpha)) 的短 pulse 展開為 (\Delta\phi\simeq\alpha^2\sin(2\phi)/4)，最大值 ≈ (6.25\times10^{-4}) rad；Qiskit finite-pulse maximum 為 (6.459\times10^{-4}) rad。全 phase grid 上最大點對點偏差 (1.07\times10^{-4}) rad，且 φ=0 有小的非零 finite-background correction。故只可說最大尺度吻合近似；同時 Y drift 的有限 pulse 不等於 isolated instantaneous (R_X)，不能宣稱每個 phase point 精確符合簡式。

### Persistence and interpretation

單次 (p=.10,\phi=\pi/4) kick 後，無 restoration 的 wrapped phase offset 約 (-0.0727158) rad，7 cycles 幾乎不變（最後 (-0.0727158)）。加入舊 SCN continuous-restoration (\kappa=.05\,h^{-1}) 時，offset 第 1 cycle (-.020949)、第 3 cycle (-.001794)、第 7 cycle (-1.335\times10^{-5}) rad；振幅同步回到約 1。這顯示 channel 拉回指定 reference，不代表一般 dissipative restoration 保留永久 phase adjustment。

### Data / figures

- Raw 120 kicks and observables: [`E10_1_prc/prc.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_1_prc/prc.csv)
- Kick states/config/status: [`E10_1_prc/runs/`](Experiment/outputs/e10_phase_sensitive_20261224/E10_1_prc/runs/), [`E10_1_prc/status.json`](Experiment/outputs/e10_phase_sensitive_20261224/E10_1_prc/status.json)
- Persistence: [`E10_1_prc/phase_persistence.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_1_prc/phase_persistence.csv)
- Fit: [`E10_1_prc/weak_scaling.json`](Experiment/outputs/e10_phase_sensitive_20261224/E10_1_prc/weak_scaling.json)
- Figures: [`E10_1_prc_comparison.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_1_prc_comparison.png), [`E10_1_amplitude_change.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_1_amplitude_change.png), [`E10_1_weak_scaling.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_1_weak_scaling.png)

## 4. E10.2 — Analytically predicted SCN entrainment map

### Derivation

Between daily instantaneous pulses, (w\mapsto e^{i\omega_ST_d}w=e^{i\delta}w), where
\[
\delta=2\pi(24/24.5-1)=-0.1282283\;\mathrm{rad}.
\]
After target replacement:
\[
w_{n+1}=q w_n+p e^{i\phi_*},\quad q=(1-p)e^{i\delta},\quad
w_*={p e^{i\phi_*}\over1-q},\quad |q|=1-p.
\]
For φ*=0,
\[
r_*={p\over\sqrt{p^2+2(1-p)(1-\cos\delta)}}.
\]
For (p=0), (q=e^{i\delta}), (|q|=1): there is no unique attracting fixed point.

### Verified results

Thirty Qiskit circuits cover five pulse values and six initial phase/amplitude combinations, each through 60 daily kicks. Across saved days/cases, Qiskit-vs-map complex (w) maximum error is **(1.47\times10^{-14})**. Analytical fixed amplitudes:

| (p) | (|q|) | analytical (r_*) | Qiskit final amplitude, 60 days, one φ=π/4,r=1 case |
|---:|---:|---:|---:|
| 0 | 1.00 | no unique attractor | 1.0000 (rotation; not convergence) |
| .05 | .95 | .37166 | .41118 |
| .10 | .90 | .63528 | .63687 |
| .15 | .85 | .78560 | .78565 |
| .25 | .75 | .91400 | .91400 |

The (p=.05) mismatch after 60 days is a slow-transient effect: the recurrence is exact and (q) contracts slowly. It is not map failure. Finite 0.5 h pulses were separately run for 30 days. For (p=.05), final amplitude .4751 has not reached the instantaneous-map .3717 fixed point; for (p=.15), final .78478 is close to .78560. This finite-pulse comparison is not a proof of long-time convergence.

### Files

[`E10_2_entrainment_map/fixed_point_comparison.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_2_entrainment_map/fixed_point_comparison.csv), [`map_trajectories.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_2_entrainment_map/map_trajectories.csv), [`finite_duration_comparison.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_2_entrainment_map/finite_duration_comparison.csv), per-case checkpoint/raw states in [`E10_2_entrainment_map/runs/`](Experiment/outputs/e10_phase_sensitive_20261224/E10_2_entrainment_map/runs/), and [`E10_2_fixed_point_amplitude.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_2_fixed_point_amplitude.png).

## 5. E10.3 — Coupled SCN-to-Liver periodic response

### Sweep and operational interpretation

Grid: (p=.15,.25), (J=0,.0005,.001,.002,.005,.01\,h^{-1}), (\gamma_L=0,.01,.02,.05\,h^{-1}), plus four no-light controls. Thus 48 light cases and 4 controls. Each Floquet map contains 16×16 complex superoperator, its eigenvalues, fixed state and intra-period trajectory. `floquet_sweep.csv` reports trace preservation, fixed residual, eigenvalue multiplicity, physicality, Fourier coefficients and minimum amplitudes.

The map has 48/52 unique physical fixed points. Four cases have non-unique/nonphysical chosen fixed-vector behavior (including undamped/no-light cases); they are not called periodic attractors. At the primary phase-validity cutoff (r_{L,XZ}>.2), **10 coupled light cases** pass, with 17 at .1 and 4 at .3. All 10 primary candidates also have SCN minimum XZ amplitude (>.2). Candidate means: unique physical Floquet attractor, (J>0), and within-cycle Liver amplitude above the specified threshold. Floquet invariance gives a 24 h forced periodic response and fixed phase relative to the input after convergence; it does not imply a self-sustained dark rhythm.

| (p) | (J) (h⁻¹) | γL (h⁻¹) | minimum Liver XZ amplitude | status at cutoff .2 |
|---:|---:|---:|---:|---|
| .15 | .005 | .01 | .330 | candidate |
| .15 | .005 | .02 | .253 | candidate |
| .15 | .005 | .05 | .132 | fails amplitude |
| .15 | .01 | .01 | .247 | candidate |
| .15 | .01 | .02 | .251 | candidate |
| .15 | .01 | .05 | .179 | fails amplitude |
| .25 | .002 | .01 | .208 | candidate |
| .25 | .005 | .01 | .370 | candidate |
| .25 | .005 | .02 | .299 | candidate |
| .25 | .005 | .05 | .158 | fails amplitude |
| .25 | .01 | .01 | .326 | candidate |
| .25 | .01 | .02 | .338 | candidate |
| .25 | .01 | .05 | .234 | candidate |

The table lists all candidates and selected failures; full grid is in CSV. At (J=0), Liver XZ amplitude is numerically zero despite SCN forcing. No-light (p=0,J=.005/.01,\gamma=.02) controls converge to no driven Liver rhythm; no-light (J=0) SCN does not have unique driven periodic state. Gamma-zero cases do not establish a stable Liver phase. These controls support dependence on coupling plus dissipative operating regime.

### Weak-coupling approximation

To first order in (J), with Liver mean (m_L\simeq-1),
\[
\dot w_L=(i\omega_L-\gamma_L)w_L-2iJm_Lw_S+O(J^2),
\quad c_L\simeq{-2iJm_Lc_S\over \gamma_L+i(\Omega-\omega_L)},\quad \Omega=2\pi/24.
\]
For (p=.25,\gamma_L=.02\), the complex fundamental comes from reconstructed Floquet-periodic trajectory. Numerical and (O(J)) magnitudes:

| (J) (h⁻¹) | (|c_L|) Floquet | (|c_L|) (O(J)) | relative complex error (|c_L-c_L^{(1)}|/|c_L|) |
|---:|---:|---:|---:|
| .0005 | .03861 | .03854 | .00176 |
| .001 | .07653 | .07600 | .00687 |
| .002 | .14779 | .14409 | .02516 |
| .005 | .29910 | .27120 | .09574 |
| .01 | .34119 | .30610 | .13971 |

The perturbative expression is accurate at smaller (J) and degrades as expected as coupling increases. It is a reference, not the primary quantum simulation. Full density matrix is retained in each Floquet channel. Maximum steady-period concurrence across the grid is about .1014 (case `p0.25_J0.005_g0.05`); concurrence is secondary and is not the response criterion.

### Numerical validation

Representative Qiskit period evolution vs matrix-exponential Floquet result:

| (p,J,\gamma_L) | dt (h) | final Frobenius error | trace error |
|---|---:|---:|---:|
| .15,.005,.02 | .10 | (6.08\times10^{-6}) | (7.24\times10^{-14}) |
| .15,.005,.02 | .05 | (1.52\times10^{-6}) | (1.89\times10^{-13}) |
| .15,.005,.02 | .025 | (3.80\times10^{-7}) | (3.35\times10^{-13}) |
| .25,.01,.05 | .10 | (1.335\times10^{-5}) | (1.36\times10^{-13}) |
| .25,.01,.05 | .05 | (3.337\times10^{-6}) | (2.58\times10^{-13}) |
| .25,.01,.05 | .025 | (8.342\times10^{-7}) | (4.77\times10^{-13}) |

Independent SciPy reference for (p=.15,J=.005,\gamma=.02): final Frobenius errors are (6.08\times10^{-6},1.52\times10^{-6},3.80\times10^{-7}) at the same dt values; max over output trajectory at dt=.1 is (6.87\times10^{-6}). At dt=.1 final Liver amplitude is .5658474 (Qiskit) vs .5658469 (SciPy); phase error is reported in the CSV. Trace/Hermiticity errors are ∼(10^{-13})/(10^{-15}) and minimum eigenvalues are nonnegative to numerical tolerance. This validates representative cases and timestep trend, **not every sweep case at all dt values**.

For selected (p=.25,J=.005,\gamma=.02), 3 distinct initial phase pairs evolved 20 days with final Frobenius distances from Floquet fixed point (5.45\times10^{-4},3.95\times10^{-4},6.62\times10^{-4}). This is direct convergence evidence for that case, combined with exact spectral fixed-point results across the grid; direct Qiskit trajectories were not separately run for every initial state/case.

### Data and figures

- Complete sweep/checkpoints: [`E10_3_floquet/floquet_sweep.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_3_floquet/floquet_sweep.csv), [`E10_3_floquet/status.json`](Experiment/outputs/e10_phase_sensitive_20261224/E10_3_floquet/status.json), [`E10_3_floquet/cases/`](Experiment/outputs/e10_phase_sensitive_20261224/E10_3_floquet/cases/)
- Convergence: [`qiskit_floquet_validation.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_3_floquet/qiskit_floquet_validation.csv), [`scipy_master_convergence.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_3_floquet/scipy_master_convergence.csv), [`initial_condition_convergence.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_3_floquet/initial_condition_convergence.csv)
- Figures: [`E10_3_liver_amplitude_map.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_3_liver_amplitude_map.png), [`E10_3_weak_coupling.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_3_weak_coupling.png), [`E10_numerical_convergence.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_numerical_convergence.png), [`E10_3_initial_convergence.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_3_initial_convergence.png)

## 6. E10.4 — +6 h light schedule perturbation

The starting state is the physical periodic fixed point for (p=.25,J=.005,\gamma=.02\). It is compared with unshifted input, +6 h shifted input, shifted input with (J=0), light off, and old continuous restoration. Analysis output cadence is 0.5 h over 20 days. Phase is interpreted only for cases whose minimum amplitude remains (>.2).

| condition | min SCN amp | min Liver amp | final SCN phase offset vs unshifted | final Liver phase offset vs unshifted | first day with 3 successive strobe changes <1e−3 |
|---|---:|---:|---:|---:|---:|
| unshifted | .755 | .299 | 0 | 0 | 1 (already at PSS) |
| +6 h light, (J=.005) | .627 | .292 | −1.545 rad | −1.565 rad | 16 |
| +6 h light, (J=0) | .697 | (2.0\times10^{-5}) | −1.687 rad | invalid | not reached by day 20 |
| light off, (J=.005) | .083 | .045 | invalid | invalid | not reached by day 20 |
| old restoration control | .699 | .294 | −2.060 rad | −1.889 rad | not reached by day 20 |

For the +6 h condition, daily strobe density-matrix change at day 20 is (2.09\times10^{-4}); by day 16 the change remained below (10^{-3}) for three consecutive transitions. Final wrapped phase changes correspond roughly to (-5.9) h for both local rhythms when expressed on a 24 h cycle. This is a sizeable schedule-induced phase adjustment and Liver follows the new driven schedule in the selected coupled case. It does not return to the old unshifted phase. J=0 Liver phase is invalid because amplitude decays to nearly zero, even though its raw `atan2` values are saved.

The old restoration control has strobe change ∼.0759 at day 20: its moving free-reference target and shifted pulse setup are not a 24 h Floquet-periodic model, so it is not expected to converge to the same periodic orbit. This comparison is mechanistic context, not an apples-to-apples entrainment control.

Raw per-condition full density matrices and Bloch vectors are under [`E10_4_jetlag/runs/`](Experiment/outputs/e10_phase_sensitive_20261224/E10_4_jetlag/runs/). Summary and trajectories: [`jetlag_summary.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_4_jetlag/jetlag_summary.csv), [`jetlag_recovery.csv`](Experiment/outputs/e10_phase_sensitive_20261224/E10_4_jetlag/jetlag_recovery.csv). Figures: [`E10_4_jetlag_amplitudes.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_4_jetlag_amplitudes.png), [`E10_4_jetlag_phase.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_4_jetlag_phase.png).

## 7. Quantum effects, classical baseline, and claims

### Verified

1. The fixed-target CP channel creates a phase-dependent PRC, with exact analytical agreement in the isolated one-qubit cases.
2. The daily reset map has the stated unique attracting fixed point only for (p>0), and Qiskit follows it; convergence time depends strongly on (p).
3. Coupling plus Liver relaxation produces nonzero forced Liver fundamental response for part of the grid. No-coupling controls do not.
4. Selected parameter cases have physical, unique Floquet periodic states with robust nonzero XZ amplitudes throughout a cycle. A +6 h schedule shift produces a persistent new phase offset and coupled Liver follows it.
5. Representative timestep convergence, Qiskit/Floquet agreement and independent Qiskit/SciPy reference agreement are verified.

### What is and is not quantum-specific

The isolated SCN PRC and E10.2 (w)-map are exactly classical affine dynamics on the Bloch (X)-(Z) plane. Their predictions do not require entanglement or quantum advantage. The E10.3/E10.4 primary implementation evolves a full two-qubit density matrix and can contain quantum correlations, but the weak-(J) Liver response is already explained by a linear complex-amplitude equation. The present work did **not** run a fully matched classical two-oscillator benchmark over the complete grid; hence it cannot establish a uniquely quantum synchronization effect or quantum advantage. Concurrence values are correlations of two model qubits, not organ entanglement evidence.

### Claims to avoid / limitations

- “The model has autonomous synchronization” — unsupported. All reported functional rhythms depend on periodic light pulses; light-off amplitudes decay below threshold.
- “Liver is entrained for all parameters” — contradicted by (J=0), high-γ/weak-(J) and low-amplitude cases.
- “High concurrence proves synchronization” — invalid inference; response criteria use phase-valid XZ amplitudes and Floquet behavior.
- “E10 models biological light signaling” — not established; target reset is phenomenological and uncalibrated.
- “Every case was checked against SciPy and multiple initial states” — false. Direct multi-initial Qiskit comparison and timestep reference were selected subsets; Floquet maps cover grid cases.
- “External entrainment is a biological prediction” — speculative. It is a mathematical property of this illustrative driven model and selected parameter regime.

A more defensible narrative is: **a fixed-target dissipative pulse gives a controllable phase response; its exact stroboscopic map predicts isolated SCN forced periodicity; coupling and Liver relaxation transfer a measurable 24 h response in a subset of two-qubit Floquet regimes; a shifted light schedule moves both phases.** The result is forced periodic response in a phenomenological quantum-simulation model, not biological validation or autonomous synchronization.

## 8. Most useful figures and raw files

1. PRC comparison: [`figures/E10_1_prc_comparison.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_1_prc_comparison.png)
2. Weak response scaling: [`figures/E10_1_weak_scaling.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_1_weak_scaling.png)
3. SCN fixed point: [`figures/E10_2_fixed_point_amplitude.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_2_fixed_point_amplitude.png)
4. Liver amplitude map: [`figures/E10_3_liver_amplitude_map.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_3_liver_amplitude_map.png)
5. Weak-(J) response: [`figures/E10_3_weak_coupling.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_3_weak_coupling.png)
6. Numerical convergence: [`figures/E10_numerical_convergence.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_numerical_convergence.png)
7. Initial-state convergence: [`figures/E10_3_initial_convergence.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_3_initial_convergence.png)
8. Jetlag amplitude: [`figures/E10_4_jetlag_amplitudes.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_4_jetlag_amplitudes.png)
9. Jetlag phase: [`figures/E10_4_jetlag_phase.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_4_jetlag_phase.png)
10. PRC amplitude change: [`figures/E10_1_amplitude_change.png`](Experiment/outputs/e10_phase_sensitive_20261224/figures/E10_1_amplitude_change.png)

All plots can be rebuilt with output-root `make_figures.py`. Full CSV, NPZ, config, checkpoint, metadata, tests, command list and file hashes are documented in the output directory's `experiment_manifest.json`.
