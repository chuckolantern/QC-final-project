# 雙 qubit 節律模型：Qiskit 基礎環境

依據 `../Plan/plan.typ` 建置。使用 Qiskit 建立電路（RY、RXX、RZZ、驅動用的 R gate、Lindblad 通道），再由 Qiskit Aer 的 CPU density-matrix simulator 演化；不是以 SciPy 求解器取代 Qiskit。SciPy 只用於測試中的獨立參考解與峰值分析。

## 資料夾地圖

| 資料夾 | 放什麼 |
| --- | --- |
| `configs/` | 模型參數設定檔（TOML）：週期、耦合、初態、步長 |
| `schedules/` | 排程檔（JSON）：每天的光照、三餐、熬夜、時差、Lindblad 速率 |
| `src/qc_clock/config.py` | 讀取與檢查設定檔，所有程式共用 |
| `src/qc_clock/physics/` | 物理模型與電路：Hamiltonian、每一步的 gate、排程驅動、Lindblad 通道 |
| `src/qc_clock/sim/` | 執行模擬：Aer 模擬器，以及 baseline 和排程的執行指令 |
| `src/qc_clock/analysis/` | 分析：找峰值，算每個週期的週期、振幅、相位差 |
| `src/qc_clock/plots/` | 畫圖：觀測量、排程、電路圖、多組比較圖 |
| `tests/` | 自動測試（pytest） |
| `docs/` | 模型建置說明（Typst）；`docs/guide/index.html` 是中文導讀網頁（用瀏覽器直接開），每個電路的意義、實驗設計、排程編輯器都在裡面 |
| `outputs/` | 執行產物，不進 Git |
| `setup.ps1`、`fix_editable_path.py` | Windows 安裝腳本，放在最上層因為它們用相對路徑找 `.venv` |

## 常用指令

```bash
./.venv/bin/python -m pytest                                                     # 測試
./.venv/bin/python -m qc_clock.sim.run_baseline --config configs/baseline.toml --output outputs/baseline_001
./.venv/bin/python -m qc_clock.sim.run_schedule --config configs/baseline.toml --schedule schedules/three_weeks_latenight.json --output outputs/three_weeks_latenight
./.venv/bin/python -m qc_clock.plots.plot --input outputs/three_weeks_latenight      # 單組的圖
./.venv/bin/python -m qc_clock.analysis.analyze --input outputs/three_weeks_latenight --control outputs/three_weeks_control
./.venv/bin/python -m qc_clock.plots.compare --output outputs/compare_weeks --run outputs/three_weeks_control 對照 --run outputs/three_weeks_latenight 熬夜
./.venv/bin/python -m qc_clock.plots.draw_circuit --config configs/baseline.toml   # 電路圖
```

Windows 把 `./.venv/bin/python` 換成 `.\.venv\Scripts\python.exe`。

## 所有組員的安裝與執行

先取得完整專案（下載 ZIP 後解壓縮，或使用 Git clone），不要只下載 `Experiment` 裡的單一檔案。每個人都要在自己的電腦建立 `.venv`。

以下 `你的專案路徑` 請換成自己實際儲存的位置。所有安裝、測試與執行命令都要在 `Experiment` 資料夾內進行；可用 `dir`（Windows）或 `ls`（macOS）確認看得到 `pyproject.toml`、`configs` 和 `src`。路徑含空格時保留雙引號。

### Windows：PowerShell

```powershell
cd "你的專案路徑\QC final project\Experiment"
py -3.11 --version
$env:PYTHONUTF8 = "1"
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip setuptools wheel
.\.venv\Scripts\python.exe -m pip install -e ".[test]"
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -m pytest
```

確認安裝和測試成功後執行：

```powershell
.\.venv\Scripts\python.exe -m qc_clock.sim.run_baseline --config configs/baseline.toml --output outputs/baseline_001
```

也可用現有的安裝腳本取代安裝及測試步驟：`powershell -NoProfile -ExecutionPolicy Bypass -File .\setup.ps1 -Python python`。此處 `python` 須指向 3.11–3.13；也可傳入自己的 Python 執行檔完整路徑。上述直接呼叫虛擬環境 Python 的方式不需要執行 Activate，也不需要更改全機執行原則。

### Windows：命令提示字元 CMD



```bat
cd /d "你的專案路徑\QC final project\Experiment"
py -3.11 --version
set "PYTHONUTF8=1"
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip setuptools wheel
.\.venv\Scripts\python.exe -m pip install -e ".[test]"
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -m pytest
.\.venv\Scripts\python.exe -m qc_clock.sim.run_baseline --config configs/baseline.toml --output outputs/baseline_001
```


### macOS：Terminal（Apple Silicon／Intel）


```bash
cd "/你的專案路徑/QC final project/Experiment"
python3.11 --version
export PYTHONUTF8=1
python3.11 -m venv .venv
./.venv/bin/python -m pip install --upgrade pip setuptools wheel
./.venv/bin/python -m pip install -e '.[test]'
./.venv/bin/python -m pip check
./.venv/bin/python -m pytest
./.venv/bin/python -m qc_clock.sim.run_baseline --config configs/baseline.toml --output outputs/baseline_001
```


### 版本紀錄與團隊重現

`pyproject.toml` 是所有平台共用的相依版本範圍；每次模擬的 `metadata.json` 記錄實際 Python、平台與套件版本，分享結果時請一併提供設定檔及此檔案。目前 Windows／macOS 的實際安裝與執行均尚未完成驗證。

`setup.ps1` 成功安裝並通過測試後才產生 `requirements-lock.txt`，記錄實際解析的依賴版本。目前尚無已驗證的鎖定檔。此快照主要用於同平台、同 Python 版本重現；不同平台先依 `pyproject.toml` 安裝並各自測試，不強制共用 Windows 產生的快照。

需要手動保存相依快照時，在安裝及測試成功後執行（請勿將整個 `.venv` 加入 Git）：

```powershell
# Windows PowerShell
.\.venv\Scripts\python.exe -m pip freeze --exclude-editable | Set-Content requirements-windows.txt -Encoding utf8
```

```bash
# macOS Terminal
./.venv/bin/python -m pip freeze --exclude-editable > requirements-macos.txt
```

同平台重建時，先建立新的虛擬環境，用該環境的 Python 執行 `-m pip install -r requirements-windows.txt`（Mac 改用對應檔名），再執行 `-m pip install --no-deps -e .`，最後重新執行測試。

## 模型與 qubit 順序

時間單位為小時，ℏ = 1：

`H0 = (π/T_scn) Y_scn + (π/T_liver) Y_liver + Jx XX + Jz ZZ`。

| 計畫符號 | Qiskit qubit | Pauli label | 意義 |
| --- | --- | --- | --- |
| q₁ | 0 | IY、IZ | SCN，預設週期 24.5 h |
| q₂ | 1 | YI、ZI | 肝臟，預設週期 25.2 h |

Qiskit 的矩陣基底排列為 `|q_liver q_scn>`，與計畫書以 SCN 放左側的張量書寫方式不同，但局部作用及物理意義一致。預設初態為 `|00>`；每個 qubit 可設定 `RY(theta)` 後接 `RZ(phi)`，支援任意純態乘積初態。每個 qubit 是抽象節律狀態，不是器官的微觀量子態。

單步採二階 Strang 分解：自由旋轉半步 → XX、ZZ 耦合整步 → 自由旋轉半步。RY 的每個半步角度為 `ω_i dt/2`，RXX、RZZ 角度分別為 `2 Jx dt`、`2 Jz dt`。XX 與 ZZ 互相 commute，因此耦合兩項可依序精確實現；耦合與自由旋轉之間仍有離散誤差。固定總時間的全域誤差為 O(dt²)，不是任意步長都能視為精確解。

預設非零耦合 `Jx = Jz = 0.01 h⁻¹` 僅作模型建置示範，沒有經生理資料擬合。

## 檔案與擴充方式

| 路徑 | 責任 |
| --- | --- |
| `src/qc_clock/config.py` | 型別結構、數值範圍與未知設定鍵檢查 |
| `physics/model.py` | Hamiltonian、初態電路與單步 gate 實現 |
| `physics/schedule.py` | 讀排程 JSON、算每一步的驅動、組出整段電路 |
| `physics/dissipation.py` | Lindblad 通道：SCN 重新對時、肝臟往 +Y 放鬆 |
| `sim/simulator.py` | Aer 演化、partial trace 與合法性檢查 |
| `sim/run_baseline.py`、`sim/run_schedule.py` | 命令列入口、結果與版本紀錄 |
| `analysis/analyze.py` | 逐週期的週期、振幅、肝臟落後時間、相對對照組的相位移 |
| `plots/` | `plot.py` 單組圖、`plot_svg.py` 免安裝 SVG、`draw_circuit.py` 電路圖、`compare.py` 多組比較 |
| `tests/` | `test_baseline`、`test_schedule`、`test_dissipation`、`test_analyze` |

改參數時複製一份 TOML，再指定新的 `--config` 與 `--output`；不必改核心程式。輸出資料夾若已存在，程式會拒絕覆寫。`output_step_h` 只控制儲存頻率，`max_step_h` 控制積分最大步長。

## 輸出與簡單驗證

每次執行產生：

- `observables.csv`：時間、兩個 qubit 的 X/Y/Z、完整系統 purity、最小特徵值、trace 與 Hermitian 誤差。
- `states.npz`：完整 4×4 複數 density matrix、時間及 Bloch 向量，可用 `numpy.load` 讀取。
- `metadata.json`：完整設定、實際套件／Python 版本、qubit 對應、步數與診斷。

Aer 使用單一累積電路及多個 snapshot，避免每個時間點重跑完整前綴。這些是直接從模擬 density matrix 計算的 expectation values，沒有測量抽樣誤差。記憶體及電路大小隨步數和儲存點數增加，延長模擬前應調整輸出頻率。

測試涵蓋：無耦合時 `Z_i(t)=cos(2πt/T_i)`、X 分量及 qubit 順序；無耦合下只改肝臟初態不影響 SCN；有耦合時與獨立 `expm` 解吻合、步長減半誤差約降為四分之一；density matrix 合法性、總 purity 守恆與非整除終點。這些是數值正確性檢查，不是研究結果或生理驗證。

## 官方參考

- [Qiskit RXXGate 與角度慣例](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.RXXGate)
- [AerSimulator（density_matrix）](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.AerSimulator.html)
- [Aer 模擬器教學](https://qiskit.github.io/qiskit-aer/tutorials/1_aersimulator.html)

### Windows editable path repair

Python 3.11 may read Hatchling's UTF-8 `.pth` using a legacy locale codec even with UTF-8 mode enabled. `setup.ps1` now runs `fix_editable_path.py` with `-S` before installation (for recovery) and after installation. It preserves editable imports using an ASCII-only Python path literal. After a manual editable reinstall, run:

```bat
.\.venv\Scripts\python.exe -S fix_editable_path.py
```

### Visualize an existing run

No additional packages required (SVG):

```bat
.\.venv\Scripts\python.exe -m qc_clock.plots.plot_svg --input outputs/baseline_003
```

Open `outputs/baseline_003/figures/observables.svg` in a browser. The four panels show X/Y/Z expectations and reduced-state purity. Local purity below one can arise from entanglement in this globally pure unitary simulation; it does not imply environmental decoherence.

For PNG figures including 3D Bloch trajectories and numerical checks, install matplotlib and run:

```bat
.\.venv\Scripts\python.exe -m pip install "matplotlib>=3.8,<4"
.\.venv\Scripts\python.exe -m qc_clock.plots.plot --input outputs/baseline_003
```

### 畫出實際電路

```bash
./.venv/bin/python -m pip install -e '.[plot]'
./.venv/bin/python -m qc_clock.plots.draw_circuit --config configs/baseline.toml
```

輸出到 `outputs/circuits/`：一步 Strang 的符號角度版與數值版、初態準備加前 3 步、轉譯成 IBM 原生 gate（rz、sx、ecr）的一步，以及完整電路大小 `summary.txt`。圖由 `model.py` 的 `preparation()` 與 `append_step()` 直接產生，與模擬器使用同一份電路；barrier 只用於顯示分隔。

### 用排程跑自然情況（光照、三餐、時差、熬夜、宵夜）

排程是一個 JSON 檔，一天一個積木，可重複、可加事件；可以用 HTML 導讀裡的排程編輯器產生，也可以手寫。範例在 `schedules/`。

```bash
./.venv/bin/python -m qc_clock.sim.run_schedule --config configs/baseline.toml \
    --schedule schedules/jetlag_delay6.json --output outputs/jetlag_delay6
./.venv/bin/python -m qc_clock.plots.plot --input outputs/jetlag_delay6   # 另外產生 figures/schedule.png
```

格式（`format: "qc-clock-schedule"`, `version: 1`）：

| 欄位 | 意義 |
| --- | --- |
| `drive.g_light_per_h` | 日光強度 g_L，打在 SCN |
| `drive.a_late_light_per_h` | 夜間光脈衝 A_L，打在 SCN |
| `drive.a_meal_per_h` | 進食脈衝 A_F，打在肝臟 |
| `days[].light` | `"day"`（07:00–19:00 sin² 日光）或 `"dark"` |
| `days[].shift_h` | 這一天光照窗的位移（正值延後），用來表示時差 |
| `days[].repeat` | 這個積木重複幾天 |
| `days[].events[]` | `{"type": "late_light" 或 "meal", "start_h", "duration_h"}`，時間相對當天 00:00，不可跨午夜，需為 `max_step_h` 的倍數；三餐和宵夜都用 `meal` |
| `dissipation`（可省略） | `{"scn_restore_per_h": κ, "liver_relax_per_h": γ}`，省略或 0 就是純 unitary |

模型參數、初態、`max_step_h`、`output_step_h` 取自 TOML；總時長由排程決定（每天 24 h），TOML 的 `duration_h` 不使用。每個 qubit 的局部項 `(ω/2)Y + (b(t)/2)X` 以 Qiskit `RGate` 精確實現，b = 0 時等於原本的 `RY`，所以不加驅動的排程與 baseline 結果相同（有測試）。強度皆為示範值，未經擬合。輸出另含 `drives.csv`（每一步實際使用的驅動）與 `schedule.json` 副本。
