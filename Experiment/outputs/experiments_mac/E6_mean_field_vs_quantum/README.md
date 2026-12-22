# E6：Mean-field (product state) vs full quantum dynamics

這份 README 說明本實驗和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）有哪些不同，方便組員互相比較。數字結果見 `RESULTS.md` 與 `summary.csv`。

**問題：** If the two clocks are forced to stay in a product state (two classical Bloch vectors in each other's mean field), how far do they drift from the full quantum result, and does the drift track entanglement?

## 1. 參數和原本不同的地方

比較基準：`configs/baseline.toml`。只列出不同的設定；沒有列出的都和原本相同。

**所有 run 共同的改動**：`simulation.duration_h` 48 → 240；`simulation.output_step_h` 0.1 → 0.5；`simulation.max_step_h` 0.05 → 0.1

| run | 說明 | 其他改動（原本 → 本實驗） |
|---|---|---|
| `J_0p002` | Jx = Jz = 0.002 | `model.j_x_per_h` 0.01 → 0.002；`model.j_z_per_h` 0.01 → 0.002 |
| `J_0p01` | Jx = Jz = 0.01 | — |

## 2. 程式與模型和原本不同的地方

- 量子部分只用原本的模型 A。
- 新增：`qc_clock.analysis.mean_field`，乘積態（古典）近似，用 SciPy DOP853 積分，不經過 Qiskit。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

## 3. 和當初建議做法的差異

- 依建議比較 mean-field 與完整量子模擬；耦合選 J = 0.002（弱）與 0.01（原本預設）兩組。

## 4. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 1 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同；不同平台（ARM／x86）的數值差異約在 10⁻⁶ 以內屬正常。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E6 --root <new-folder>`。
- **這次的執行環境：** macOS-27.2.1-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-07T04:12:22+00:00（UTC）。
