# E2: Period mismatch vs exchange coupling

**Question.** How do entanglement (|00> start) and excitation transfer (Y-eigenstate start) depend on the frequency mismatch Delta and on J, and does transfer follow the two-level formula 16J^2/(16J^2+Delta^2)?

Generated 2026-12-07T04:11:54+00:00 by `/Users/caojunxiang/Desktop/VSCodeProjects/Physics/QCI/QC-final-project/Experiment/src/qc_clock/experiments/__main__.py all --root outputs/experiments_mac`. Every run's exact settings are in `configs/` and `manifest.json`.

## Numbers

- Grid: T2 in [24.5, 25.2, 26.0, 27.0, 28.0] h, J in [0.001, 0.003, 0.01, 0.02, 0.03] 1/h, 1000 h each (50 runs).
- Grid A max concurrence ranges 0.062–1.000; see `figures/A_max_concurrence.png`.
- Grid B: for the 25 grid points whose predicted first maximum falls inside the window, |simulated − predicted| max transfer ≤ 8.4e-06. Points outside the window (weak J, small Δ) have not completed a half exchange and are flagged `B_max_within_window = False`.

Full table: `summary.csv`. Figures: `figures/A_max_concurrence.png`, `figures/B_transfer_vs_formula.png`.
