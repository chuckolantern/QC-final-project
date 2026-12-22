"""Write README.md files that state how each experiment differs from the original project.

"Original" = the project before the experiments were added: configs/baseline.toml (model A,
48 h unitary baseline) and the code at that time. The README is built from manifest.json
alone, so it can be regenerated for any experiment folder:

    python src/qc_clock/experiments/readme.py outputs/experiments_mac

Standard library only (no Qiskit import), so it also runs without the project's venv.
"""

import json
import math
from pathlib import Path
import sys

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11: fall back to the built-in copy of baseline.toml
    tomllib = None

SECTIONS = ("model", "initial", "simulation", "dissipation")
FALLBACK_BASELINE = {  # identical to configs/baseline.toml; used only if that file is not found
    "model": {"period_scn_h": 24.5, "period_liver_h": 25.2, "j_x_per_h": 0.01, "j_z_per_h": 0.01},
    "initial": {"scn_theta": 0.0, "scn_phi": 0.0, "liver_theta": 0.0, "liver_phi": 0.0},
    "simulation": {"duration_h": 48.0, "output_step_h": 0.1, "max_step_h": 0.05, "seed": 2026},
}
NO_DISSIPATION = {"gamma_minus_per_h": 0.0, "gamma_phi_per_h": 0.0, "gamma_collective_per_h": 0.0}
ADDED_DEFAULTS = {"simulation.trotter_order": 2}  # keys added after the original project, with their original behaviour

CODE_COMMON = [
    "結果輸出格式與原本相同（`states.npz`、`observables.csv`、`metadata.json`，欄位不變）；"
    "每個 run 另外多存一份 `config.toml`，`metadata.json` 多了 `source_sha256`（程式碼雜湊）"
    "與 `config.dissipation` 區段。",
    "設定檔新增 `[dissipation]` 區段，原本沒有這一段；三個速率預設為 0，此時電路與原本模型 A "
    "完全相同（測試 `test_zero_rates_reproduce_unitary_model`）。",
    "實驗由 `python -m qc_clock.experiments` 執行；原本只有單次執行的 `qc_clock.cli`（仍可用，"
    "可直接讀本資料夾 `configs/*.toml` 重跑任一 run）。",
]
CODE_SPECIFIC = {
    "E1": ["只用原本的模型 A（unitary H₀），沒有用到新的物理功能。"],
    "E5": ["沒有新的模擬，只讀 E1 存下的 `states.npz`（輸入檔雜湊記在 `manifest.json` 的 `inputs`）。",
           "新增的分析：`qc_clock.analysis` 的 concurrence（Wootters 1998）、von Neumann entropy、量子互資訊。"],
    "E2": ["只用原本的模型 A；新增 Y 本徵態初態（`theta = π/2, phi = ±π/2`），原本程式就支援，只是之前沒用過。",
           "新增的分析：`flip_flop_prediction`（二能階 Rabi 公式）與 concurrence。"],
    "E6": ["量子部分只用原本的模型 A。",
           "新增：`qc_clock.analysis.mean_field`，乘積態（古典）近似，用 SciPy DOP853 積分，不經過 Qiskit。"],
    "E3": ["只用原本的模型 A；只改肝臟初態角度 `liver_theta`（原本程式就支援）。",
           "新增的分析：`peak_times`、`internal_phase_difference`（計畫書 5.2 節的 d_n，以追蹤方式展開，"
           "低振幅的點保留但標記為不可靠，對應 5.3 節）。"],
    "E4": ["**新增模型選項** `simulation.trotter_order`：2 = Strang（預設，和原本完全相同），1 = Lie–Trotter；"
           "只有 E4 用到 1。有耗散時一階版本是 U(dt) 之後接 D(dt)。",
           "精確參考解用 SciPy `expm`（unitary 用 H，耗散用完整 Liouvillian），和 Childs et al. 2021 的交換子誤差上界比較。"],
    "E7": ["**用到新的物理功能**：Lindblad 耗散（`qc_clock.dissipation`）。每個 Strang 單步前後各接一個 "
           "exp(𝒟 dt/2) 的精確 Kraus 通道，整體仍為 O(dt²)；已與完整 Liouvillian 的 `expm` 比對"
           "（`test_lindblad_reference_and_second_order`）。",
           "新增的分析：滑動 Pearson 係數（Giorgi et al. 2013）、FFT 主週期、連通關聯 ⟨Z₁Z₂⟩ − ⟨Z₁⟩⟨Z₂⟩。"],
}
DEVIATIONS = {
    "E1": ["依建議：Jz = ±0.01、240 h、每 0.5 h 輸出；多加一組 J = 0 當對照。",
           "`max_step_h` 用 0.1（原本 0.05），以縮短執行時間；Strang 分解的全域誤差和 dt² 成正比，"
           "誤差與步長的關係在 E4 量測。"],
    "E5": ["依建議計算 concurrence、糾纏熵、互資訊；沒有偏離。"],
    "E2": ["掃描範圍依建議（T₂ 24.5–28 h、J 0.001–0.03）。",
           "建議只說記錄最大 concurrence 或振幅；實際**多做了 B 組網格**（Y 本徵態初態），"
           "用途是和二能階公式 16J²/(16J²+Δ²) 做定量比對（A 組的 |00⟩ 初態不在單激發子空間內）。",
           "時長定為 1000 h（建議未指定），讓最慢的格點（預測 785 h）也能達到第一次最大交換。",
           "`max_step_h` 用 0.25（原本 0.05），以控制 50 個 run 的執行時間。",
           "`B_first_max_sim_h` 的定義是「交換機率首次進入最大值 10⁻³ 以內的時間」，"
           "所以記錄到的時間早於峰值本身；提早的量取決於峰的寬度。"],
    "E6": ["依建議比較 mean-field 與完整量子模擬；耦合選 J = 0.002（弱）與 0.01（原本預設）兩組。"],
    "E3": ["依建議讓肝臟一開始落後 δ 小時，但**正負號改成和計畫書 5.2 節一致**：δ > 0 代表肝臟峰值較晚，"
           "因此 `liver_theta = −2πδ/T₂`（當初建議寫成 +2πδ/25.2，那會變成肝臟超前）。",
           "δ 用 {−6, 0, 3, 6, 12} h：建議的 {0, 3, 6, 12} 再加上計畫書時差實驗用的 −6 h。",
           "耦合用 J = 0、0.002、0.01 三組：J = 0 是對照，0.002 是 E6 的弱耦合，0.01 是原本預設。",
           "Y 本徵態示範（建議的 (b)）沒有重做，已包含在 E2 的 B 組網格。",
           "相位差用峰值時間差 d_n，並加上低振幅標記（任一峰高度 < 0.5 時標為不可靠）；峰值門檻 0.2、"
           "追蹤視窗 ±6 h、低振幅門檻 0.5 都是實作時才定的。"],
    "E4": ["依建議比較一階 Lie–Trotter 與二階 Strang，並和精確解比較。",
           "步長用 {0.8, 0.4, 0.2, 0.1, 0.05, 0.025} h（建議是 0.4–0.025，多加 0.8）；只取一個輸出區間（48 h），"
           "讓實際步長剛好等於設定值。",
           "多加 J = 0.05 與局部 dephasing 兩種情況，分別改變交換子大小與加入耗散。",
           "多和 Childs et al. 的一階、二階交換子上界比較（建議只引用了這篇，沒有要求比較）。"],
    "E7": ["依建議比較局部與集體 dephasing；另外加上有無耦合（J = 0 / 0.01）的交叉設計，"
           "讓耦合與環境兩個因素可以分開改變。",
           "γ = 0.01/h 是**試跑後**才定的：試跑 γ = 0.05/h 時，局部 dephasing 的 SCN Bloch 長度在 240 h 內"
           "降到 0.003 以下，因此改用 0.01/h（記在 `manifest.json` 的 `pilot_note`）。",
           "多跑一組 90 天（2160 h）的集體 dephasing，用來記錄 720 h 之後的行為。",
           "第一版分析用 Hilbert 相位差斜率；訊號振幅經過零點時 Hilbert 相位沒有定義，因此**改用 FFT 主週期**。",
           "程式支援 γ₋（基底轉移），但這次沒有使用，先只看計畫書的 dephasing 通道。"],
}

PURPOSE = {  # (what the experiment does, why: the plan section or question it serves)
    "E1": ("在相同耦合強度 |J| = 0.01/h 下，比較 Jx = Jz（XX+ZZ）、Jx = −Jz（XX−ZZ）與 J = 0 三種情況，"
           "從 |00⟩ 開始演化 240 h，記錄兩個 qubit 的 ⟨X⟩⟨Y⟩⟨Z⟩ 與局部 purity。",
           "計畫書第 1 節註明 XX＋ZZ coupling 是「待測試的有效模型，尚無一對一生理推導」；第 3.1 節採用 "
           "J_x X₁X₂ + J_z Z₁Z₂。本實驗只改變耦合算符的正負號，記錄耦合形式這個假設對動力學的影響。"),
    "E5": ("讀取 E1 三個 run 的完整 density matrix，計算每個時間點的 concurrence、兩個 qubit 的 "
           "von Neumann entropy、全系統 entropy 與量子互資訊。",
           "計畫書第 2.1 節指出 entanglement 會讓局部狀態成為 mixed state，因此演化時使用完整系統。"
           "E1 只記錄局部 purity；本實驗用直接的糾纏與關聯度量描述同一批 run。"),
    "E2": ("掃描肝臟週期 T₂ ∈ {24.5, 25.2, 26, 27, 28} h 與 J = Jx = Jz ∈ {0.001, 0.003, 0.01, 0.02, 0.03}/h，"
           "每組跑 1000 h。A 組從 |00⟩ 開始，記錄最大 concurrence 與最低局部 purity；B 組從 Y 本徵態"
           "（SCN +y、肝臟 −y）開始，記錄最大交換機率，並和二能階公式 16J²/(16J²+Δ²) 比較。",
           "計畫書第 3.1 節寫道：週期可先沿用 24.5／25.2 h 作示範，並與兩者皆為 24 h 比較；耦合強度先比較"
           "零值與小量非零值。本實驗把週期差與耦合強度展開成網格；週期相同的情況以 T₂ = 24.5 h（與 SCN 相同）"
           "代表，沒有另跑兩者皆為 24 h 的組合。"),
    "E6": ("對 J = 0.002 與 0.01/h，從 |00⟩ 演化 240 h，同時用乘積態（mean-field）近似積分兩個 Bloch 向量，"
           "記錄兩者 Bloch 向量的距離與 SCN 的糾纏熵。",
           "計畫書第 2.1 節說明演化時仍使用完整系統而不是兩個獨立的 Bloch 向量。本實驗記錄兩種描述"
           "在同一參數下的差距。"),
    "E7": ("比較無耗散、局部 dephasing（L = √(γ/2) Zᵢ）與集體 dephasing（L = √(γ/2)(Z₁+Z₂)），"
           "各在 J = 0 與 J = 0.01/h 下演化 720 h，另有一組集體 dephasing 跑 2160 h；記錄 24.5 h "
           "滑動視窗的 Pearson 係數、FFT 主週期、Bloch 長度、連通關聯 ⟨Z₁Z₂⟩ − ⟨Z₁⟩⟨Z₂⟩ 與互資訊。",
           "對應計畫書第 2.3 節（Lindblad master equation）與第 3.3 節的模型 C。第 2.3 節列出加入 "
           "dissipation 要檢查的項目：暫態能否消退、不同初態能否接近、擾動後能否重新建立穩定的相位關係。"),
    "E3": ("讓肝臟的初始相位比 SCN 晚 δ ∈ {−6, 0, 3, 6, 12} h（δ > 0 為肝臟峰值較晚），"
           "在 J = 0、0.002、0.01/h 下演化 240 h，記錄每個週期的內部相位差 d_n = t_liver,n − t_SCN,n "
           "與最大 concurrence。",
           "計畫書第 3.1 節要求「另比較不同初始相位」；第 5.2 節定義內部相位差 d_n（正值為肝臟較晚），"
           "第 5.3 節要求振幅過小或多峰時標記為無法可靠判定。"),
    "E4": ("用一階 Lie–Trotter 與二階 Strang 分解，以 dt ∈ {0.8, 0.4, 0.2, 0.1, 0.05, 0.025} h 模擬 48 h，"
           "和精確解比較最終 density matrix 的誤差；情況包含 J = 0.01、J = 0.05 與加上局部 dephasing。",
           "計畫書第 6 節的必要檢查包含「求解容差收斂」。原本的程式採用 Strang 分解（README 記為 O(dt²)），"
           "本實驗量測兩種分解的誤差與步長的關係，並與 Childs et al. 的交換子誤差上界比較。"),
}

PLAN = "研究計畫 `Plan/plan.typ`（量子形式晝夜節律模型：計算研究方法 v2.0）"
NC = "Nielsen, M. A. & Chuang, I. L., *Quantum Computation and Quantum Information*（第 4.7 節，量子系統模擬與 Trotter 公式）"
QISKIT = ("Qiskit 文件：[RXXGate](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.RXXGate)、"
          "[AerSimulator](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.AerSimulator.html)")
REFERENCES = {
    "E1": [PLAN + "，第 1、3.1 節", QISKIT],
    "E5": [PLAN + "，第 2.1 節",
           "Wootters, W. K. (1998). Entanglement of formation of an arbitrary state of two qubits. "
           "*Phys. Rev. Lett.* 80, 2245. https://doi.org/10.1103/PhysRevLett.80.2245",
           "Ameri, V. et al. (2015). Mutual information as an order parameter for quantum synchronization. "
           "*Phys. Rev. A* 91, 012301. https://doi.org/10.1103/PhysRevA.91.012301"],
    "E2": [PLAN + "，第 3.1 節", QISKIT],
    "E6": [PLAN + "，第 2.1 節"],
    "E7": [PLAN + "，第 2.3、3.3 節",
           "Lindblad, G. (1976). On the generators of quantum dynamical semigroups. "
           "*Commun. Math. Phys.* 48, 119–130. https://doi.org/10.1007/BF01608499",
           "Giorgi, G. L., Plastina, F., Francica, G. & Zambrini, R. (2013). Spontaneous synchronization and "
           "quantum correlation dynamics of open spin systems. *Phys. Rev. A* 88, 042115. "
           "https://doi.org/10.1103/PhysRevA.88.042115",
           "Giorgi, G. L., Cabot, A. & Zambrini, R. (2019). Transient synchronization in open quantum systems. "
           "https://arxiv.org/abs/1907.06886",
           "Roulet, A. & Bruder, C. (2018). Synchronizing the smallest possible system. "
           "*Phys. Rev. Lett.* 121, 053601. https://doi.org/10.1103/PhysRevLett.121.053601"],
    "E3": [PLAN + "，第 3.1、5.2、5.3 節"],
    "E4": [PLAN + "，第 6 節", NC,
           "Childs, A. M., Su, Y., Tran, M. C., Wiebe, N. & Zhu, S. (2021). Theory of Trotter error with "
           "commutator scaling. *Phys. Rev. X* 11, 011020. https://doi.org/10.1103/PhysRevX.11.011020"],
}


def find_baseline(start: Path) -> tuple[dict, str]:
    for folder in [start, *start.parents]:
        candidate = folder / "configs" / "baseline.toml"
        if candidate.is_file() and tomllib is not None:
            with candidate.open("rb") as stream:
                return tomllib.load(stream), "`configs/baseline.toml`"
    return FALLBACK_BASELINE, "內建預設值（與 configs/baseline.toml 相同）"


def fmt(value) -> str:
    if isinstance(value, float):
        if value != 0 and abs(value / (math.pi / 2) - round(value / (math.pi / 2))) < 1e-12:
            k = round(value / (math.pi / 2))
            return {1: "π/2", -1: "−π/2", 2: "π", -2: "−π"}.get(k, f"{k}π/2")
        return f"{value:g}"
    return str(value)


def config_diff(config: dict, baseline: dict) -> dict:
    out = {}
    for section in SECTIONS:
        base = baseline.get(section, NO_DISSIPATION if section == "dissipation" else {})
        for key, value in config.get(section, {}).items():
            original = base.get(key, 0.0 if section == "dissipation" else ADDED_DEFAULTS.get(f"{section}.{key}"))
            if original is None or float(value) != float(original):
                out[f"{section}.{key}"] = (original, value)
    return out


def describe(changes: dict) -> str:
    return "；".join(f"`{k}` {fmt(a)} → {fmt(b)}" for k, (a, b) in changes.items()) or "（與原本相同）"


def write_readme(exp_dir: Path) -> dict:
    exp_dir = Path(exp_dir)
    manifest = json.loads((exp_dir / "manifest.json").read_text(encoding="utf-8"))
    exp_id = manifest["experiment"]
    baseline, baseline_source = find_baseline(exp_dir)
    diffs = {run["name"]: config_diff(run["config"], baseline) for run in manifest["runs"]}
    common = {}
    if diffs:
        first = next(iter(diffs.values()))
        common = {k: v for k, v in first.items() if all(d.get(k) == v for d in diffs.values())}
    uses_dissipation = any(k.startswith("dissipation.") for d in diffs.values() for k in d)

    what, why = PURPOSE.get(exp_id, ("（未記錄）", "（未記錄）"))
    lines = [f"# {exp_id}：{manifest['title']}", "",
             "這份 README 只描述實驗做了什麼、為什麼做、參考資料，以及和**原本專案**（加入實驗之前："
             "`configs/baseline.toml` 的 48 h 模型 A 與當時程式碼）的差異；不含結果判讀。"
             "數字結果在 `RESULTS.md` 與 `summary.csv`。", "",
             "## 1. 這個實驗在做什麼", "", what, "",
             f"**問題（`manifest.json`）：** {manifest['question']}", "",
             "## 2. 為什麼做", "", why, "",
             "## 3. 參考資料", ""]
    lines += [f"- {ref}" for ref in REFERENCES.get(exp_id, ["（未記錄）"])]
    lines += ["",              "## 4. 參數和原本不同的地方", "",
             f"比較基準：{baseline_source}。只列出不同的設定；沒有列出的都和原本相同。", ""]
    if not manifest["runs"]:
        lines += ["本實驗沒有自己的模擬 run（輸入來源見第 5 節）。", ""]
    else:
        lines += [f"**所有 run 共同的改動**：{describe(common)}", "",
                  "| run | 說明 | 其他改動（原本 → 本實驗） |", "|---|---|---|"]
        notes = {run["name"]: run.get("note", "") for run in manifest["runs"]}
        for name, d in diffs.items():
            rest = {k: v for k, v in d.items() if k not in common}
            note = notes[name].replace("|", "\\|")  # keep |00> from splitting the table cell
            lines.append(f"| `{name}` | {note} | {describe(rest) if rest else '—'} |")
        lines.append("")
    lines += ["## 5. 程式與模型和原本不同的地方", ""]
    lines += [f"- {text}" for text in CODE_SPECIFIC.get(exp_id, [])]
    lines += [f"- {text}" for text in CODE_COMMON]
    if manifest.get("inputs"):
        lines += ["", "本實驗讀取的輸入檔："]
        lines += [f"- `{item['path']}`（{item['role']}，sha256 `{item['sha256'][:12]}…`）" for item in manifest["inputs"]]
    lines += ["", "## 6. 和當初建議做法的差異", "",
              "「當初建議」指執行前列出的實驗設計（各實驗的參數範圍與方法）；以下列出實際做法與它的不同之處及原因。", ""]
    lines += [f"- {text}" for text in DEVIATIONS.get(exp_id, ["（未記錄）"])]
    versions = ", ".join(f"{k} {v}" for k, v in manifest.get("versions", {}).items())
    lines += ["", "## 7. 怎麼比較", "",
              "- **和原本 baseline 比：** 原本的 48 h 結果在 `outputs/baseline_001/`（若有）。第 4 節列出的就是"
              "全部參數差異；把本資料夾 `configs/` 中的某個 run 改回原本的值，就能單獨檢查某一項改動的影響。",
              "- **和組員的結果比：** `summary.csv` 的欄位固定，可以直接逐格相減。先比較兩邊 `manifest.json` 的 "
              "`source_sha256` 確認程式碼相同。2026-12 比對時，同一設定在 Linux x86 與 macOS ARM 上的 "
              "`summary.csv` 最大相對差為 3.6×10⁻⁶（E7）。",
              f"- **重跑：** `python -m qc_clock.cli --config configs/<run>.toml --output <新資料夾>`，"
              f"或整個實驗 `{manifest['reproduce']}`。",
              f"- **這次的執行環境：** {manifest.get('platform', '?')}；{versions}；"
              f"建立時間 {manifest['created_utc']}（UTC）。", ""]
    (exp_dir / "README.md").write_text("\n".join(lines), encoding="utf-8")
    return {"id": exp_id, "title": manifest["title"], "folder": exp_dir.name, "runs": len(manifest["runs"]),
            "common": describe(common) if manifest["runs"] else "（無新模擬，只分析 E1）",
            "dissipation": uses_dissipation}


def write_index(root: Path, entries: list[dict]) -> None:
    lines = ["# 實驗結果總覽：和原本專案的差異", "",
             "「原本」= 加入實驗之前的專案：`configs/baseline.toml`（週期 24.5／25.2 h、Jx = Jz = 0.01/h、"
             "初態 |00⟩、48 h、每 0.1 h 輸出、最大步長 0.05 h、Strang 分解、無耗散）。每個實驗資料夾的 `README.md` 有逐 run 的差異。", "",
             "| 實驗 | 內容 | run 數 | 所有 run 共同的參數改動 | 用到 Lindblad |", "|---|---|---|---|---|"]
    for e in entries:
        lines.append(f"| [{e['id']}]({e['folder']}/README.md) | {e['title']} | {e['runs']} | {e['common']} | "
                     f"{'是' if e['dissipation'] else '否'} |")
    missing = [e for e in ("E1", "E2", "E3", "E4", "E5", "E6", "E7") if e not in {x["id"] for x in entries}]
    if missing:
        lines += ["", f"這個資料夾裡沒有 {', '.join(missing)} 的結果。", ""]
    (root / "README.md").write_text("\n".join(lines), encoding="utf-8")


def main(argv=None):
    paths = [Path(p) for p in (argv or sys.argv[1:])] or [Path("outputs/experiments")]
    for root in paths:
        folders = sorted(p.parent for p in root.glob("E*/manifest.json"))
        if (root / "manifest.json").exists():
            folders = [root]
        entries = [write_readme(folder) for folder in folders]
        if len(folders) > 1 or folders and folders[0] != root:
            write_index(root, entries)
        print(f"{root}: wrote README.md for {[e['id'] for e in entries]}")


if __name__ == "__main__":
    main()
