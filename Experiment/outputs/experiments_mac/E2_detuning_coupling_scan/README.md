# E2：Period mismatch vs exchange coupling

這份 README 說明本實驗和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）有哪些不同，方便組員互相比較。數字結果見 `RESULTS.md` 與 `summary.csv`。

**問題：** How do entanglement (|00> start) and excitation transfer (Y-eigenstate start) depend on the frequency mismatch Delta and on J, and does transfer follow the two-level formula 16J^2/(16J^2+Delta^2)?

## 1. 參數和原本不同的地方

比較基準：`configs/baseline.toml`。只列出不同的設定；沒有列出的都和原本相同。

**所有 run 共同的改動**：`simulation.duration_h` 48 → 1000；`simulation.output_step_h` 0.1 → 1；`simulation.max_step_h` 0.05 → 0.25

| run | 說明 | 其他改動（原本 → 本實驗） |
|---|---|---|
| `A_T2_24p5_J_0p001` | \|00> start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001 |
| `B_T2_24p5_J_0p001` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_25p2_J_0p001` | \|00> start | `model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001 |
| `B_T2_25p2_J_0p001` | +y SCN, -y liver start | `model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_26_J_0p001` | \|00> start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001 |
| `B_T2_26_J_0p001` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_27_J_0p001` | \|00> start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001 |
| `B_T2_27_J_0p001` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_28_J_0p001` | \|00> start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001 |
| `B_T2_28_J_0p001` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.001；`model.j_z_per_h` 0.01 → 0.001；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_24p5_J_0p003` | \|00> start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003 |
| `B_T2_24p5_J_0p003` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_25p2_J_0p003` | \|00> start | `model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003 |
| `B_T2_25p2_J_0p003` | +y SCN, -y liver start | `model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_26_J_0p003` | \|00> start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003 |
| `B_T2_26_J_0p003` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_27_J_0p003` | \|00> start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003 |
| `B_T2_27_J_0p003` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_28_J_0p003` | \|00> start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003 |
| `B_T2_28_J_0p003` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.003；`model.j_z_per_h` 0.01 → 0.003；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_24p5_J_0p01` | \|00> start | `model.period_liver_h` 25.2 → 24.5 |
| `B_T2_24p5_J_0p01` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 24.5；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_25p2_J_0p01` | \|00> start | — |
| `B_T2_25p2_J_0p01` | +y SCN, -y liver start | `initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_26_J_0p01` | \|00> start | `model.period_liver_h` 25.2 → 26 |
| `B_T2_26_J_0p01` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 26；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_27_J_0p01` | \|00> start | `model.period_liver_h` 25.2 → 27 |
| `B_T2_27_J_0p01` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 27；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_28_J_0p01` | \|00> start | `model.period_liver_h` 25.2 → 28 |
| `B_T2_28_J_0p01` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 28；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_24p5_J_0p02` | \|00> start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02 |
| `B_T2_24p5_J_0p02` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_25p2_J_0p02` | \|00> start | `model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02 |
| `B_T2_25p2_J_0p02` | +y SCN, -y liver start | `model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_26_J_0p02` | \|00> start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02 |
| `B_T2_26_J_0p02` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_27_J_0p02` | \|00> start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02 |
| `B_T2_27_J_0p02` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_28_J_0p02` | \|00> start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02 |
| `B_T2_28_J_0p02` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.02；`model.j_z_per_h` 0.01 → 0.02；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_24p5_J_0p03` | \|00> start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03 |
| `B_T2_24p5_J_0p03` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 24.5；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_25p2_J_0p03` | \|00> start | `model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03 |
| `B_T2_25p2_J_0p03` | +y SCN, -y liver start | `model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_26_J_0p03` | \|00> start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03 |
| `B_T2_26_J_0p03` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 26；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_27_J_0p03` | \|00> start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03 |
| `B_T2_27_J_0p03` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 27；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |
| `A_T2_28_J_0p03` | \|00> start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03 |
| `B_T2_28_J_0p03` | +y SCN, -y liver start | `model.period_liver_h` 25.2 → 28；`model.j_x_per_h` 0.01 → 0.03；`model.j_z_per_h` 0.01 → 0.03；`initial.scn_theta` 0 → π/2；`initial.scn_phi` 0 → π/2；`initial.liver_theta` 0 → π/2；`initial.liver_phi` 0 → −π/2 |

## 2. 程式與模型和原本不同的地方

- 只用原本的模型 A；新增 Y 本徵態初態（`theta = π/2, phi = ±π/2`），原本程式就支援，只是之前沒用過。
- 新增的分析：`flip_flop_prediction`（二能階 Rabi 公式）與 concurrence。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

## 3. 和當初建議做法的差異

- 掃描範圍依建議（T₂ 24.5–28 h、J 0.001–0.03）。
- 建議只說記錄最大 concurrence 或振幅；實際**多做了 B 組網格**（Y 本徵態初態），因為只有這組能和 Rabi 公式做定量比對。
- 時長定為 1000 h（建議未指定），讓最慢的格點（預測 785 h）也能達到第一次最大交換。
- `max_step_h` 用 0.25（原本 0.05）以控制 50 個 run 的時間；B 組與公式相差 ≤ 8.4×10⁻⁶，表示步長足夠。
- `B_first_max_sim_h` 用「首次進入最大值 10⁻³ 以內」判定，弱耦合時會比公式早約 0–16 h，這是判定容差，不是物理差異。

## 4. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 1 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同；不同平台（ARM／x86）的數值差異約在 10⁻⁶ 以內屬正常。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E2 --root <new-folder>`。
- **這次的執行環境：** macOS-27.2.1-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-07T04:11:54+00:00（UTC）。
