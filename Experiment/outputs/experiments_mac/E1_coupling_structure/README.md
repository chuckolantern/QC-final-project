# E1：Coupling operator form at equal strength

這份 README 只描述實驗做了什麼、為什麼做、參考資料，以及和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）的差異；不含結果判讀。數字結果在 `RESULTS.md` 與 `summary.csv`。

## 1. 這個實驗在做什麼

在相同耦合強度 |J| = 0.01/h 下，比較 Jx = Jz（XX+ZZ）、Jx = −Jz（XX−ZZ）與 J = 0 三種情況，從 |00⟩ 開始演化 240 h，記錄兩個 qubit 的 ⟨X⟩⟨Y⟩⟨Z⟩ 與局部 purity。

**問題（`manifest.json`）：** With |Jx| = |Jz| = 0.01/h fixed, how do XX+ZZ (exchange) and XX-ZZ (counter-rotating in the Y basis) differ from no coupling over 10 days?

## 2. 為什麼做

計畫書第 1 節註明 XX＋ZZ coupling 是「待測試的有效模型，尚無一對一生理推導」；第 3.1 節採用 J_x X₁X₂ + J_z Z₁Z₂。本實驗只改變耦合算符的正負號，記錄耦合形式這個假設對動力學的影響。

## 3. 參考資料

- 研究計畫 `Plan/plan.typ`（量子形式晝夜節律模型：計算研究方法 v2.0），第 1、3.1 節
- Qiskit 文件：[RXXGate](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.RXXGate)、[AerSimulator](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.AerSimulator.html)

## 4. 參數和原本不同的地方

比較基準：`configs/baseline.toml`。只列出不同的設定；沒有列出的都和原本相同。

**所有 run 共同的改動**：`simulation.duration_h` 48 → 240；`simulation.output_step_h` 0.1 → 0.5；`simulation.max_step_h` 0.05 → 0.1

| run | 說明 | 其他改動（原本 → 本實驗） |
|---|---|---|
| `flip_flop` | XX+ZZ (Jx=Jz=0.01) | — |
| `counter_rotating` | XX-ZZ (Jx=-Jz=0.01) | `model.j_z_per_h` 0.01 → -0.01 |
| `uncoupled` | J=0 | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0 |

## 5. 程式與模型和原本不同的地方

- 只用原本的模型 A（unitary H₀），沒有用到新的物理功能。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

## 6. 和當初建議做法的差異

「當初建議」指執行前列出的實驗設計（各實驗的參數範圍與方法）；以下列出實際做法與它的不同之處及原因。

- 依建議：Jz = ±0.01、240 h、每 0.5 h 輸出；多加一組 J = 0 當對照。
- `max_step_h` 用 0.1（原本 0.05），以縮短執行時間；Strang 分解的全域誤差和 dt² 成正比，誤差與步長的關係在 E4 量測。

## 7. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 4 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同。2026-12 比對時，同一設定在 Linux x86 與 macOS ARM 上的 `summary.csv` 最大相對差為 3.6×10⁻⁶（E7）。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E1 --root <new-folder>`。
- **這次的執行環境：** macOS-27.2.1-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-07T04:11:53+00:00（UTC）。
