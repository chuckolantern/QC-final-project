# E7：Model C: local vs collective dephasing

這份 README 只描述實驗做了什麼、為什麼做、參考資料，以及和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）的差異；不含結果判讀。數字結果在 `RESULTS.md` 與 `summary.csv`。

## 1. 這個實驗在做什麼

比較無耗散、局部 dephasing（L = √(γ/2) Zᵢ）與集體 dephasing（L = √(γ/2)(Z₁+Z₂)），各在 J = 0 與 J = 0.01/h 下演化 720 h，另有一組集體 dephasing 跑 2160 h；記錄 24.5 h 滑動視窗的 Pearson 係數、FFT 主週期、Bloch 長度、連通關聯 ⟨Z₁Z₂⟩ − ⟨Z₁⟩⟨Z₂⟩ 與互資訊。

**問題（`manifest.json`）：** Does a shared (collective) dephasing environment make the SCN and liver signals lock in phase, compared with independent (local) dephasing, with and without the direct XX+ZZ coupling?

## 2. 為什麼做

對應計畫書第 2.3 節（Lindblad master equation）與第 3.3 節的模型 C。第 2.3 節列出加入 dissipation 要檢查的項目：暫態能否消退、不同初態能否接近、擾動後能否重新建立穩定的相位關係。

## 3. 參考資料

- 研究計畫 `Plan/plan.typ`（量子形式晝夜節律模型：計算研究方法 v2.0），第 2.3、3.3 節
- Lindblad, G. (1976). On the generators of quantum dynamical semigroups. *Commun. Math. Phys.* 48, 119–130. https://doi.org/10.1007/BF01608499
- Giorgi, G. L., Plastina, F., Francica, G. & Zambrini, R. (2013). Spontaneous synchronization and quantum correlation dynamics of open spin systems. *Phys. Rev. A* 88, 042115. https://doi.org/10.1103/PhysRevA.88.042115
- Giorgi, G. L., Cabot, A. & Zambrini, R. (2019). Transient synchronization in open quantum systems. https://arxiv.org/abs/1907.06886
- Roulet, A. & Bruder, C. (2018). Synchronizing the smallest possible system. *Phys. Rev. Lett.* 121, 053601. https://doi.org/10.1103/PhysRevLett.121.053601

## 4. 參數和原本不同的地方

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

## 5. 程式與模型和原本不同的地方

- **用到新的物理功能**：Lindblad 耗散（`qc_clock.dissipation`）。每個 Strang 單步前後各接一個 exp(𝒟 dt/2) 的精確 Kraus 通道，整體仍為 O(dt²)；已與完整 Liouvillian 的 `expm` 比對（`test_lindblad_reference_and_second_order`）。
- 新增的分析：滑動 Pearson 係數（Giorgi et al. 2013）、FFT 主週期、連通關聯 ⟨Z₁Z₂⟩ − ⟨Z₁⟩⟨Z₂⟩。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

## 6. 和當初建議做法的差異

「當初建議」指執行前列出的實驗設計（各實驗的參數範圍與方法）；以下列出實際做法與它的不同之處及原因。

- 依建議比較局部與集體 dephasing；另外加上有無耦合（J = 0 / 0.01）的交叉設計，讓耦合與環境兩個因素可以分開改變。
- γ = 0.01/h 是**試跑後**才定的：試跑 γ = 0.05/h 時，局部 dephasing 的 SCN Bloch 長度在 240 h 內降到 0.003 以下，因此改用 0.01/h（記在 `manifest.json` 的 `pilot_note`）。
- 多跑一組 90 天（2160 h）的集體 dephasing，用來記錄 720 h 之後的行為。
- 第一版分析用 Hilbert 相位差斜率；訊號振幅經過零點時 Hilbert 相位沒有定義，因此**改用 FFT 主週期**。
- 程式支援 γ₋（基底轉移），但這次沒有使用，先只看計畫書的 dephasing 通道。

## 7. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 4 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同。2026-12 比對時，同一設定在 Linux x86 與 macOS ARM 上的 `summary.csv` 最大相對差為 3.6×10⁻⁶（E7）。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E7 --root <new-folder>`。
- **這次的執行環境：** macOS-27.2.1-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-07T04:12:23+00:00（UTC）。
