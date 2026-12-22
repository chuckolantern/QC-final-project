# E7：Model C: local vs collective dephasing

這份 README 說明本實驗和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）有哪些不同，方便組員互相比較。數字結果見 `RESULTS.md` 與 `summary.csv`。

**問題：** Does a shared (collective) dephasing environment make the SCN and liver signals lock in phase, compared with independent (local) dephasing, with and without the direct XX+ZZ coupling?

## 1. 參數和原本不同的地方

比較基準：`configs/baseline.toml`。只列出不同的設定；沒有列出的都和原本相同。

**所有 run 共同的改動**：`simulation.output_step_h` 0.1 → 1；`simulation.max_step_h` 0.05 → 0.25

| run | 說明 | 其他改動（原本 → 本實驗） |
|---|---|---|
| `unitary_J0` | J=0, no dissipation | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0；`simulation.duration_h` 48 → 720 |
| `local_J0` | J=0, local dephasing | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0；`simulation.duration_h` 48 → 720；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `collective_J0` | J=0, collective dephasing | `model.j_x_per_h` 0.01 → 0；`model.j_z_per_h` 0.01 → 0；`simulation.duration_h` 48 → 720；`dissipation.gamma_collective_per_h` 0 → 0.01 |
| `unitary_J` | J=0.01, no dissipation | `simulation.duration_h` 48 → 720 |
| `local_J` | J=0.01, local dephasing | `simulation.duration_h` 48 → 720；`dissipation.gamma_phi_per_h` 0 → 0.01 |
| `collective_J` | J=0.01, collective dephasing | `simulation.duration_h` 48 → 720；`dissipation.gamma_collective_per_h` 0 → 0.01 |
| `collective_J_long` | J=0.01, collective dephasing, 90 days | `simulation.duration_h` 48 → 2160；`dissipation.gamma_collective_per_h` 0 → 0.01 |

## 2. 程式與模型和原本不同的地方

- **用到新的物理功能**：Lindblad 耗散（`qc_clock.dissipation`）。每個 Strang 單步前後各接一個 exp(𝒟 dt/2) 的精確 Kraus 通道，整體仍為 O(dt²)；已與完整 Liouvillian 的 `expm` 比對（`test_lindblad_reference_and_second_order`）。
- 新增的分析：滑動 Pearson 係數（Giorgi et al. 2013）、FFT 主週期、連通關聯 ⟨Z₁Z₂⟩ − ⟨Z₁⟩⟨Z₂⟩。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

## 3. 和當初建議做法的差異

- 依建議比較局部與集體 dephasing；另外加上有無耦合（J = 0 / 0.01）的交叉設計，才能分開「耦合」與「環境」的效應。
- γ = 0.01/h 是**試跑後**才定的：γ = 0.05/h 時局部 dephasing 的訊號在 240 h 內就 < 0.003，無法分析（記在 `manifest.json` 的 `pilot_note`）。
- 多跑一組 90 天（2160 h）的集體 dephasing，因為 30 天內還分不出反相傾向是暫態還是會穩定。
- 第一版分析用 Hilbert 相位差斜率衡量鎖相，因強交換時振幅會經過零點、相位沒有定義，**改用 FFT 主週期**。
- 程式支援 γ₋（基底轉移），但這次沒有使用，先只看計畫書的 dephasing 通道。

## 4. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 1 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同；不同平台（ARM／x86）的數值差異約在 10⁻⁶ 以內屬正常。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E7 --root <new-folder>`。
- **這次的執行環境：** macOS-27.2.1-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-07T04:12:23+00:00（UTC）。
