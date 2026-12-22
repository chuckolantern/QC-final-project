# E3: Initial SCN-liver phase difference

**Question.** If the liver starts delta hours behind (delta > 0) or ahead (delta < 0) of the SCN, how does the internal phase difference d_n = t_liver,n - t_scn,n (plan 5.2) evolve without coupling, with weak coupling and with the default coupling, and does the offset change how strongly the two qubits entangle?

Generated 2026-12-22T11:44:11+00:00 by `/Users/caojunxiang/Desktop/VSCodeProjects/Physics/QCI/QC-final-project/Experiment/src/qc_clock/experiments/__main__.py E3 E4 --root outputs/experiments_mac`. Every run's exact settings are in `configs/` and `manifest.json`.

## Numbers

δ > 0 means the liver's free rhythm peaks δ h after the SCN (liver_theta = −2πδ/T₂). Uncoupled prediction at the same time: d(t) = δ + (T₂ − T₁) t / T₁ = δ + 0.7 t/24.5 h. Peaks need prominence ≥ 0.2; a d_n whose SCN or liver peak is below 0.5 is kept but flagged unreliable; a liver peak is paired with an SCN peak only within ±6 h of the tracked prediction (otherwise d_n is undefined, as plan 5.3 requires for low amplitude or multiple peaks).

| J (1/h) | δ (h) | d_n defined | reliable (both peaks ≥ 0.5) | d first → last (h) | max abs(d − uncoupled), reliable only (h) | max concurrence |
|---|---|---|---|---|---|---|
| 0 | -6 | 9/9 | 9 | -5.30 → +0.30 | 0.00 | 0.000 |
| 0 | +0 | 9/9 | 9 | +0.70 → +6.30 | 0.00 | 0.000 |
| 0 | +3 | 9/9 | 9 | +3.70 → +9.30 | 0.00 | 0.000 |
| 0 | +6 | 9/9 | 9 | +6.70 → +12.30 | 0.00 | 0.000 |
| 0 | +12 | 8/9 | 8 | +12.70 → +17.60 | 0.00 | 0.000 |
| 0.002 | -6 | 9/9 | 9 | -5.30 → +2.10 | 1.83 | 0.697 |
| 0.002 | +0 | 9/9 | 9 | +0.70 → +8.20 | 1.93 | 0.552 |
| 0.002 | +3 | 9/9 | 9 | +3.70 → +11.20 | 1.93 | 0.539 |
| 0.002 | +6 | 9/9 | 9 | +6.70 → +14.30 | 2.03 | 0.677 |
| 0.002 | +12 | 8/9 | 8 | +12.70 → +19.10 | 1.52 | 0.579 |
| 0.01 | -6 | 5/10 | 3 | -5.20 → -3.40 | 4.30 | 0.984 |
| 0.01 | +0 | 7/10 | 6 | +0.80 → +2.80 | 4.83 | 0.969 |
| 0.01 | +3 | 7/10 | 5 | +3.70 → +5.90 | 4.73 | 0.979 |
| 0.01 | +6 | 7/10 | 5 | +6.70 → +9.10 | 4.73 | 0.984 |
| 0.01 | +12 | 7/10 | 5 | +12.70 → +16.20 | 4.73 | 0.970 |

Per-cycle values: `metrics/<run>_phase.csv`. Figures: `figures/phase_difference.png`, `figures/Z_traces_delta6.png`, `figures/concurrence_vs_delta.png`.
