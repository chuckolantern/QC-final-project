# 實驗 E1–E7：執行與復現

所有實驗都是由 `src/qc_clock/experiments/` 裡的程式定義；參數寫在各檔案開頭的常數。

## 執行

```bash
./.venv/bin/python -m pip install -e '.[test,plot]'      # Windows: .\.venv\Scripts\python.exe
./.venv/bin/python -m pytest                              # 16 項測試
./.venv/bin/python -m qc_clock.experiments all --root outputs/experiments
# 只跑部分：... -m qc_clock.experiments E1 E5 --root outputs/exp_run2
```

`E5` 讀取 `E1` 的輸出，所以要先跑 `E1`，或把兩個放在同一次指令。
`--root` 底下已有同名實驗資料夾時，程式會拒絕覆寫。全部實驗約 1 分鐘（單執行緒 CPU）。`all` 依序執行 E1、E5、E2、E6、E7、E3、E4。

## 輸出結構（每個實驗各自一個資料夾）

```
outputs/experiments/E1_coupling_structure/
  README.md          和原本專案（configs/baseline.toml、加入實驗前的程式）的差異：
                     逐 run 的參數改動、程式與模型的改動、和當初建議做法的出入
  RESULTS.md         產生的數字摘要（不含詮釋）
  summary.csv        每個 run 一列的主要數字
  manifest.json      問題、指令、時間、Python／平台／套件版本、程式碼 SHA-256、
                     每個 run 的完整設定與 states.npz 的 SHA-256、分析參數、輸入檔
  configs/<run>.toml 每個 run 的精確設定
  runs/<run>/        states.npz、observables.csv、metadata.json、config.toml
  metrics/           衍生的時間序列（CSV）
  figures/           PNG 圖
```

`--root` 底下還會產生一份總覽 `README.md`，用一張表列出每個實驗和原本的差異。
對已經存在的輸出資料夾，可以只重新產生 README（不需要 Qiskit）：

```bash
python3 src/qc_clock/experiments/readme.py outputs/experiments_mac
```

## 復現單一 run

```bash
./.venv/bin/python -m qc_clock.cli \
  --config outputs/experiments/E7_local_vs_collective_dephasing/configs/collective_J.toml \
  --output outputs/repro_collective_J
```

在同一平台與相同套件版本下，結果應和原本的 `states.npz` 位元級相同。可用 `manifest.json`
裡的 `states_sha256` 比對 density matrix 本身（npz 壓縮檔的雜湊可能因 numpy 版本不同而不同，
比對時建議載入陣列比較）。`manifest.json` 的 `source_sha256` 記錄了當次程式碼的雜湊，
可確認模型程式沒有被改過。

## 各實驗

| ID | 問題 | 主要輸出 |
|---|---|---|
| E1 | 同強度下 XX+ZZ、XX−ZZ、J=0 的差別 | `figures/Z_traces.png`, `local_purity.png` |
| E5 | E1 各 run 的 concurrence、糾纏熵、互資訊 | `figures/entanglement.png` |
| E2 | 頻率差 × 耦合強度掃描；交換機率與二能階公式比對 | `figures/A_max_concurrence.png`, `B_transfer_vs_formula.png` |
| E6 | mean-field（乘積態）近似與完整量子模擬 | `figures/mean_field_vs_quantum.png` |
| E7 | 模型 C：局部與集體 dephasing，有無耦合，含 90 天長跑 | `figures/pearson_sync.png`, `collective_long_run.png`, `J0_connected_correlation.png` |
| E3 | 初始相位差 δ 對內部相位差 d_n 與糾纏的影響（計畫書 5.2 節） | `figures/phase_difference.png`, `Z_traces_delta6.png`, `concurrence_vs_delta.png` |
| E4 | Trotter 誤差：Lie–Trotter 與 Strang 的收斂，和 Childs 交換子上界比較 | `figures/convergence.png`, `metrics/fitted_slopes.csv` |

## 新增的模型能力

- 設定檔新增 `[dissipation]`：`gamma_minus_per_h`（L = √γ₋ |0⟩⟨1|）、`gamma_phi_per_h`
  （L = √(γφ/2) Zᵢ，局部）、`gamma_collective_per_h`（L = √(γc/2)(Z₁+Z₂)，共同環境）。
  全為 0 時電路與原本模型 A 完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。
- 積分：耗散器以 exp(𝒟 dt/2) 的精確 Kraus 通道放在 Strang 單步前後，整體 O(dt²)；
  已與完整 Liouvillian 的 `expm` 參考解比對（`test_lindblad_reference_and_second_order`）。
- `qc_clock.analysis`：concurrence、von Neumann entropy、互資訊、滑動 Pearson 係數、
  mean-field 積分、flip-flop 二能階預測、峰值時間與內部相位差 d_n。
- `[simulation]` 新增 `trotter_order`：2 = Strang（預設，和原本相同），1 = Lie–Trotter（E4 用）。
