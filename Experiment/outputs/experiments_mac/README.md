# 實驗結果總覽：和原本專案的差異

「原本」= 加入實驗之前的專案：`configs/baseline.toml`（週期 24.5／25.2 h、Jx = Jz = 0.01/h、初態 |00⟩、48 h、每 0.1 h 輸出、最大步長 0.05 h、Strang 分解、無耗散）。每個實驗資料夾的 `README.md` 有逐 run 的差異。

| 實驗 | 內容 | run 數 | 所有 run 共同的參數改動 | 用到 Lindblad |
|---|---|---|---|---|
| [E1](E1_coupling_structure/README.md) | Coupling operator form at equal strength | 3 | `simulation.duration_h` 48 → 240；`simulation.output_step_h` 0.1 → 0.5；`simulation.max_step_h` 0.05 → 0.1 | 否 |
| [E2](E2_detuning_coupling_scan/README.md) | Period mismatch vs exchange coupling | 50 | `simulation.duration_h` 48 → 1000；`simulation.output_step_h` 0.1 → 1；`simulation.max_step_h` 0.05 → 0.25 | 否 |
| [E3](E3_initial_phase_offset/README.md) | Initial SCN-liver phase difference | 15 | `simulation.duration_h` 48 → 240；`simulation.max_step_h` 0.05 → 0.1 | 否 |
| [E4](E4_trotter_convergence/README.md) | Trotter error: Lie-Trotter vs Strang | 36 | `simulation.output_step_h` 0.1 → 48 | 是 |
| [E5](E5_entanglement_metrics/README.md) | Entanglement and correlations of the E1 runs | 0 | （無新模擬，只分析 E1） | 否 |
| [E6](E6_mean_field_vs_quantum/README.md) | Mean-field (product state) vs full quantum dynamics | 2 | `simulation.duration_h` 48 → 240；`simulation.output_step_h` 0.1 → 0.5；`simulation.max_step_h` 0.05 → 0.1 | 否 |
| [E7](E7_local_vs_collective_dephasing/README.md) | Model C: local vs collective dephasing | 7 | `simulation.output_step_h` 0.1 → 1；`simulation.max_step_h` 0.05 → 0.25 | 是 |