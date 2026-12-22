# E5：Entanglement and correlations of the E1 runs

這份 README 只描述實驗做了什麼、為什麼做、參考資料，以及和**原本專案**（加入實驗之前：`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）的差異；不含結果判讀。數字結果在 `RESULTS.md` 與 `summary.csv`。

## 1. 這個實驗在做什麼

讀取 E1 三個 run 的完整 density matrix，計算每個時間點的 concurrence、兩個 qubit 的 von Neumann entropy、全系統 entropy 與量子互資訊。

**問題（`manifest.json`）：** How much entanglement does each coupling form create, and when? (Wootters concurrence, entanglement entropy, quantum mutual information)

## 2. 為什麼做

計畫書第 2.1 節指出 entanglement 會讓局部狀態成為 mixed state，因此演化時使用完整系統。E1 只記錄局部 purity；本實驗用直接的糾纏與關聯度量描述同一批 run。

## 3. 參考資料

- 研究計畫 `Plan/plan.typ`（量子形式晝夜節律模型：計算研究方法 v2.0），第 2.1 節
- Wootters, W. K. (1998). Entanglement of formation of an arbitrary state of two qubits. *Phys. Rev. Lett.* 80, 2245. https://doi.org/10.1103/PhysRevLett.80.2245
- Ameri, V. et al. (2015). Mutual information as an order parameter for quantum synchronization. *Phys. Rev. A* 91, 012301. https://doi.org/10.1103/PhysRevA.91.012301

## 4. 參數和原本不同的地方

比較基準：`configs/baseline.toml`。只列出不同的設定；沒有列出的都和原本相同。

本實驗沒有自己的模擬 run（輸入來源見第 5 節）。

## 5. 程式與模型和原本不同的地方

- 沒有新的模擬，只讀 E1 存下的 `states.npz`（輸入檔雜湊記在 `manifest.json` 的 `inputs`）。
- 新增的分析：`qc_clock.analysis` 的 concurrence（Wootters 1998）、von Neumann entropy、量子互資訊。
- 結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）與 `config.dissipation` 區段。
- 設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。

本實驗讀取的輸入檔：
- `outputs/experiments_mac/E1_coupling_structure/runs/flip_flop/states.npz`（E1 run flip_flop，sha256 `5cfec6a0a241…`）
- `outputs/experiments_mac/E1_coupling_structure/runs/counter_rotating/states.npz`（E1 run counter_rotating，sha256 `4ce058c401f0…`）
- `outputs/experiments_mac/E1_coupling_structure/runs/uncoupled/states.npz`（E1 run uncoupled，sha256 `95536eae2d1b…`）

## 6. 和當初建議做法的差異

「當初建議」指執行前列出的實驗設計（各實驗的參數範圍與方法）；以下列出實際做法與它的不同之處及原因。

- 依建議計算 concurrence、糾纏熵、互資訊；沒有偏離。

## 7. 怎麼比較

- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 4 節列出的就是全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。
- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 `source_sha256` 確認程式碼相同。2026-12 比對時，同一設定在 Linux x86 與 macOS ARM 上的 `summary.csv` 最大相對差為 3.6×10⁻⁶（E7）。
- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，或整個實驗 `python -m qc_clock.experiments E5 --root <new-folder>`。
- **這次的執行環境：** macOS-27.2.1-arm64-arm-64bit；qc-clock-model 0.1.0, qiskit 2.6.3, qiskit-aer 0.18.4, numpy 2.4.6, scipy 1.17.1；建立時間 2026-12-07T04:11:54+00:00（UTC）。
