# E3：Initial SCN-liver phase difference

這份 README 只描述實驗做了什麼、為什麼做、參考資料，以及和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）的差異；不含結果判讀。數字結果在 `RESULTS.md` 與 `summary.csv`。

## 1. 這個實驗在做什麼

讓肝臟的初始相位比 SCN 晚 δ ∈ {−6, 0, 3, 6, 12} h（δ > 0 為肝臟峰值較晚），在 J = 0、0.002、0.01/h 下演化 240 h，記錄每個週期的內部相位差 d_n = t_liver,n − t_SCN,n 與最大 concurrence。

**問題（`manifest.json`）：** If the liver starts delta hours behind (delta > 0) or ahead (delta < 0) of the SCN, how does the internal phase difference d_n = t_liver,n - t_scn,n (plan 5.2) evolve without coupling, with weak coupling and with the default coupling, and does the offset change how strongly the two qubits entangle?

## 2. 為什麼做

計畫書第 3.1 節要求「另比較不同初始相位」；第 5.2 節定義內部相位差 d_n（正值為肝臟較晚），第 5.3 節要求振幅過小或多峰時標記為無法可靠判定。

## 3. 參考資料

- 研究計畫 `Plan/plan.typ`（量子形式晝夜節律模型：計算研究方法 v2.0），第 3.1、5.2、5.3 節

## 4. 參數和原本不同的地方

比較基準：`configs/baseline.toml`。只列出不同的設定；沒有列出的都和原本相同。

**所有 run 共同的改動**：`simulation.duration_h` 48 → 240；`simulation.max_step_h` 0.05 → 0.1

| run | 說明 | 其他改動（原本 → 本實驗） |
|---|---|---|
| `J_p0_delta_m6h` | J=0, liver lag -6 h | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0；`initial.liver_theta` 0 → 1.496 |
| `J_p0_delta_p0h` | J=0, liver lag +0 h | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0 |
| `J_p0_delta_p3h` | J=0, liver lag +3 h | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0；`initial.liver_theta` 0 → -0.747998 |
| `J_p0_delta_p6h` | J=0, liver lag +6 h | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0；`initial.liver_theta` 0 → -1.496 |
| `J_p0_delta_p12h` | J=0, liver lag +12 h | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0；`initial.liver_theta` 0 → -2.99199 |
| `J_p0_002_delta_m6h` | J=0.002, liver lag -6 h | `model.j_x_per_h` 0.01 → 0.002；`model.j_z_per_h` 0.01 → 0.002；`initial.liver_theta` 0 → 1.496 |
| `J_p0_002_delta_p0h` | J=0.002, liver lag +0 h | `model.j_x_per_h` 0.01 → 0.002；`model.j_z_per_h` 0.01 → 0.002 |
| `J_p0_002_delta_p3h` | J=0.002, liver lag +3 h | `model.j_x_per_h` 0.01 → 0.002；`model.j_z_per_h` 0.01 → 0.002；`initial.liver_theta` 0 → -0.747998 |
| `J_p0_002_delta_p6h` | J=0.002, liver lag +6 h | `model.j_x_per_h` 0.01 → 0.002；`model.j_z_per_h` 0.01 → 0.002；`initial.liver_theta` 0 → -1.496 |
| `J_p0_002_delta_p12h` | J=0.002, liver lag +12 h | `model.j_x_per_h` 0.01 → 0.002；`model.j_z_per_h` 0.01 → 0.002；`initial.liver_theta` 0 → -2.99199 |
| `J_p0_01_delta_m6h` | J=0.01, liver lag -6 h | `initial.liver_theta` 0 → 1.496 |
| `J_p0_01_delta_p0h` | J=0.01, liver lag +0 h | — |
| `J_p0_01_delta_p3h` | J=0.01, liver lag +3 h | `initial.liver_theta` 0 → -0.747998 |
| `J_p0_01_delta_p6h` | J=0.01, liver lag +6 h | `initial.liver_theta` 0 → -1.496 |
| `J_p0_01_delta_p12h` | J=0.01, liver lag +12 h | `initial.liver_theta` 0 → -2.99199 |

## 5. 程式與模型和原本不同的地方

- 只用原本的模型 A；只改肝臟初態角度 `liver_theta`（原本程式就支援）。
- 新增的分析：`peak_times`、`internal_phase_difference`（計畫書 5.2 節的 d_n，以追蹤方式展開，低振幅的點保留但標記為不可靠，對應 5.3 節）。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

## 6. 和當初建議做法的差異

「當初建議」指執行前列出的實驗設計（各實驗的參數範圍與方法）；以下列出實際做法與它的不同之處及原因。

- 依建議讓肝臟一開始落後 δ 小時，但**正負號改成和計畫書 5.2 節一致**：δ > 0 代表肝臟峰值較晚，因此 `liver_theta = −2πδ/T₂`（當初建議寫成 +2πδ/25.2，那會變成肝臟超前）。
- δ 用 {−6, 0, 3, 6, 12} h：建議的 {0, 3, 6, 12} 再加上計畫書時差實驗用的 −6 h。
- 耦合用 J = 0、0.002、0.01 三組：J = 0 是對照，0.002 是 E6 的弱耦合，0.01 是原本預設。
- Y 本徵態示範（建議的 (b)）沒有重做，已包含在 E2 的 B 組網格。
- 相位差用峰值時間差 d_n，並加上低振幅標記（任一峰高度 < 0.5 時標為不可靠）；峰值門檻 0.2、追蹤視窗 ±6 h、低振幅門檻 0.5 都是實作時才定的。

## 7. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 4 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同。2026-12 比對時，同一設定在 Linux x86 與 macOS ARM 上的 `summary.csv` 最大相對差為 3.6×10⁻⁶（E7）。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E3 --root <new-folder>`。
- **這次的執行環境：** macOS-27.3-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-22T11:44:11+00:00（UTC）。
