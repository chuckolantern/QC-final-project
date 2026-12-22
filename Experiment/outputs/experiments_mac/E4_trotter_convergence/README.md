# E4：Trotter error: Lie-Trotter vs Strang

這份 README 只描述實驗做了什麼、為什麼做、參考資料，以及和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）的差異；不含結果判讀。數字結果在 `RESULTS.md` 與 `summary.csv`。

## 1. 這個實驗在做什麼

用一階 Lie–Trotter 與二階 Strang 分解，以 dt ∈ {0.8, 0.4, 0.2, 0.1, 0.05, 0.025} h 模擬 48 h，和精確解比較最終 density matrix 的誤差；情況包含 J = 0.01、J = 0.05 與加上局部 dephasing。

**問題（`manifest.json`）：** How does the integration error at 48 h scale with the step size for first-order Lie-Trotter and second-order Strang splitting, how does it depend on the coupling (the commutator [A, B]), and how close is it to the Childs et al. commutator bound?

## 2. 為什麼做

計畫書第 6 節的必要檢查包含「求解容差收斂」。原本的程式採用 Strang 分解（README 記為 O(dt²)），本實驗量測兩種分解的誤差與步長的關係，並與 Childs et al. 的交換子誤差上界比較。

## 3. 參考資料

- 研究計畫 `Plan/plan.typ`（量子形式晝夜節律模型：計算研究方法 v2.0），第 6 節
- Nielsen, M. A. & Chuang, I. L., *Quantum Computation and Quantum Information*（第 4.7 節，量子系統模擬與 Trotter 公式）
- Childs, A. M., Su, Y., Tran, M. C., Wiebe, N. & Zhu, S. (2021). Theory of Trotter error with commutator scaling. *Phys. Rev. X* 11, 011020. https://doi.org/10.1103/PhysRevX.11.011020

## 4. 參數和原本不同的地方

比較基準：`configs/baseline.toml`。只列出不同的設定；沒有列出的都和原本相同。

**所有 run 共同的改動**：`simulation.output_step_h` 0.1 → 48

| run | 說明 | 其他改動（原本 → 本實驗） |
|---|---|---|
| `unitary_J0p01_order1_dt0p8` | H0, J = 0.01 (original defaults); order 1; dt 0.8 h | `simulation.max_step_h` 0.05 → 0.8；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p01_order1_dt0p4` | H0, J = 0.01 (original defaults); order 1; dt 0.4 h | `simulation.max_step_h` 0.05 → 0.4；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p01_order1_dt0p2` | H0, J = 0.01 (original defaults); order 1; dt 0.2 h | `simulation.max_step_h` 0.05 → 0.2；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p01_order1_dt0p1` | H0, J = 0.01 (original defaults); order 1; dt 0.1 h | `simulation.max_step_h` 0.05 → 0.1；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p01_order1_dt0p05` | H0, J = 0.01 (original defaults); order 1; dt 0.05 h | `simulation.trotter_order` 2 → 1 |
| `unitary_J0p01_order1_dt0p025` | H0, J = 0.01 (original defaults); order 1; dt 0.025 h | `simulation.max_step_h` 0.05 → 0.025；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p01_order2_dt0p8` | H0, J = 0.01 (original defaults); order 2; dt 0.8 h | `simulation.max_step_h` 0.05 → 0.8 |
| `unitary_J0p01_order2_dt0p4` | H0, J = 0.01 (original defaults); order 2; dt 0.4 h | `simulation.max_step_h` 0.05 → 0.4 |
| `unitary_J0p01_order2_dt0p2` | H0, J = 0.01 (original defaults); order 2; dt 0.2 h | `simulation.max_step_h` 0.05 → 0.2 |
| `unitary_J0p01_order2_dt0p1` | H0, J = 0.01 (original defaults); order 2; dt 0.1 h | `simulation.max_step_h` 0.05 → 0.1 |
| `unitary_J0p01_order2_dt0p05` | H0, J = 0.01 (original defaults); order 2; dt 0.05 h | — |
| `unitary_J0p01_order2_dt0p025` | H0, J = 0.01 (original defaults); order 2; dt 0.025 h | `simulation.max_step_h` 0.05 → 0.025 |
| `unitary_J0p05_order1_dt0p8` | H0, J = 0.05; order 1; dt 0.8 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.8；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p05_order1_dt0p4` | H0, J = 0.05; order 1; dt 0.4 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.4；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p05_order1_dt0p2` | H0, J = 0.05; order 1; dt 0.2 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.2；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p05_order1_dt0p1` | H0, J = 0.05; order 1; dt 0.1 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.1；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p05_order1_dt0p05` | H0, J = 0.05; order 1; dt 0.05 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p05_order1_dt0p025` | H0, J = 0.05; order 1; dt 0.025 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.025；`simulation.trotter_order` 2 → 1 |
| `unitary_J0p05_order2_dt0p8` | H0, J = 0.05; order 2; dt 0.8 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.8 |
| `unitary_J0p05_order2_dt0p4` | H0, J = 0.05; order 2; dt 0.4 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.4 |
| `unitary_J0p05_order2_dt0p2` | H0, J = 0.05; order 2; dt 0.2 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.2 |
| `unitary_J0p05_order2_dt0p1` | H0, J = 0.05; order 2; dt 0.1 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.1 |
| `unitary_J0p05_order2_dt0p05` | H0, J = 0.05; order 2; dt 0.05 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05 |
| `unitary_J0p05_order2_dt0p025` | H0, J = 0.05; order 2; dt 0.025 h | `model.j_x_per_h` 0.01 → 0.05；`model.j_z_per_h` 0.01 → 0.05；`simulation.max_step_h` 0.05 → 0.025 |
| `local_dephasing_J0p01_order1_dt0p8` | H0 + local dephasing γ = 0.01, J = 0.01; order 1; dt 0.8 h | `simulation.max_step_h` 0.05 → 0.8；`simulation.trotter_order` 2 → 1；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order1_dt0p4` | H0 + local dephasing γ = 0.01, J = 0.01; order 1; dt 0.4 h | `simulation.max_step_h` 0.05 → 0.4；`simulation.trotter_order` 2 → 1；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order1_dt0p2` | H0 + local dephasing γ = 0.01, J = 0.01; order 1; dt 0.2 h | `simulation.max_step_h` 0.05 → 0.2；`simulation.trotter_order` 2 → 1；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order1_dt0p1` | H0 + local dephasing γ = 0.01, J = 0.01; order 1; dt 0.1 h | `simulation.max_step_h` 0.05 → 0.1；`simulation.trotter_order` 2 → 1；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order1_dt0p05` | H0 + local dephasing γ = 0.01, J = 0.01; order 1; dt 0.05 h | `simulation.trotter_order` 2 → 1；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order1_dt0p025` | H0 + local dephasing γ = 0.01, J = 0.01; order 1; dt 0.025 h | `simulation.max_step_h` 0.05 → 0.025；`simulation.trotter_order` 2 → 1；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order2_dt0p8` | H0 + local dephasing γ = 0.01, J = 0.01; order 2; dt 0.8 h | `simulation.max_step_h` 0.05 → 0.8；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order2_dt0p4` | H0 + local dephasing γ = 0.01, J = 0.01; order 2; dt 0.4 h | `simulation.max_step_h` 0.05 → 0.4；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order2_dt0p2` | H0 + local dephasing γ = 0.01, J = 0.01; order 2; dt 0.2 h | `simulation.max_step_h` 0.05 → 0.2；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order2_dt0p1` | H0 + local dephasing γ = 0.01, J = 0.01; order 2; dt 0.1 h | `simulation.max_step_h` 0.05 → 0.1；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order2_dt0p05` | H0 + local dephasing γ = 0.01, J = 0.01; order 2; dt 0.05 h | `dissipation.gamma_phi_per_h` 0 → 0.01 |
| `local_dephasing_J0p01_order2_dt0p025` | H0 + local dephasing γ = 0.01, J = 0.01; order 2; dt 0.025 h | `simulation.max_step_h` 0.05 → 0.025；`dissipation.gamma_phi_per_h` 0 → 0.01 |

## 5. 程式與模型和原本不同的地方

- **新增模型選項** `simulation.trotter_order`：2 = Strang（預設，和原本完全相同），1 = Lie–Trotter；只有 E4 用到 1。有耗散時一階版本是 U(dt) 之後接 D(dt)。
- 精確參考解用 SciPy `expm`（unitary 用 H，耗散用完整 Liouvillian），和 Childs et al. 2021 的交換子誤差上界比較。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

## 6. 和當初建議做法的差異

「當初建議」指執行前列出的實驗設計（各實驗的參數範圍與方法）；以下列出實際做法與它的不同之處及原因。

- 依建議比較一階 Lie–Trotter 與二階 Strang，並和精確解比較。
- 步長用 {0.8, 0.4, 0.2, 0.1, 0.05, 0.025} h（建議是 0.4–0.025，多加 0.8）；只取一個輸出區間（48 h），讓實際步長剛好等於設定值。
- 多加 J = 0.05 與局部 dephasing 兩種情況，分別改變交換子大小與加入耗散。
- 多和 Childs et al. 的一階、二階交換子上界比較（建議只引用了這篇，沒有要求比較）。

## 7. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 4 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同。2026-12 比對時，同一設定在 Linux x86 與 macOS ARM 上的 `summary.csv` 最大相對差為 3.6×10⁻⁶（E7）。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E4 --root <new-folder>`。
- **這次的執行環境：** macOS-27.3-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-22T11:44:26+00:00（UTC）。
