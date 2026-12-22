# E1: Coupling operator form at equal strength

**Question.** With |Jx| = |Jz| = 0.01/h fixed, how do XX+ZZ (exchange) and XX-ZZ (counter-rotating in the Y basis) differ from no coupling over 10 days?

Generated 2026-12-07T04:11:53+00:00 by `/Users/caojunxiang/Desktop/VSCodeProjects/Physics/QCI/QC-final-project/Experiment/src/qc_clock/experiments/__main__.py all --root outputs/experiments_mac`. Every run's exact settings are in `configs/` and `manifest.json`.

## Numbers

| run | Jx | Jz | min local purity | max abs(Z - cos) | max abs(Y) |
|---|---|---|---|---|---|
| flip_flop | +0.01 | +0.01 | 0.530 at 232 h | 1.920 | 0.173 |
| counter_rotating | +0.01 | -0.01 | 0.999 at 146 h | 0.186 | 0.079 |
| uncoupled | +0.00 | +0.00 | 1.000 at 240 h | 0.000 | 0.000 |

Local purity is 1 for a product state and 0.5 for a maximally entangled pair. `max |Z - cos|` is the largest departure of either qubit from its uncoupled rhythm cos(2πt/T). Entanglement measures for these runs are computed in E5.

Figures: `figures/Z_traces.png`, `figures/local_purity.png`.
