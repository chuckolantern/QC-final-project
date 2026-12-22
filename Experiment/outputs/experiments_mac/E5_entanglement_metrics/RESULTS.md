# E5: Entanglement and correlations of the E1 runs

**Question.** How much entanglement does each coupling form create, and when? (Wootters concurrence, entanglement entropy, quantum mutual information)

Generated 2026-12-07T04:11:54+00:00 by `/Users/caojunxiang/Desktop/VSCodeProjects/Physics/QCI/QC-final-project/Experiment/src/qc_clock/experiments/__main__.py all --root outputs/experiments_mac`. Every run's exact settings are in `configs/` and `manifest.json`.

## Numbers

| run | max concurrence | max S(SCN) bits | max mutual info bits | max global entropy |
|---|---|---|---|---|
| flip_flop | 0.969 at 232.0 h | 0.956 | 1.912 | 6.9e-14 |
| counter_rotating | 0.040 at 145.5 h | 0.005 | 0.010 | 1.1e-15 |
| uncoupled | 0.000 at 31.0 h | 0.000 | 0.000 | 5.2e-13 |

For a globally pure state S(SCN) = S(liver) and mutual information = 2 S(SCN); the global-entropy column confirms purity (numerical zero). Concurrence follows Wootters, PRL 80, 2245 (1998); mutual information as a synchronization order parameter follows Ameri et al., PRA 91, 012301 (2015).

Figure: `figures/entanglement.png`. Per-time values: `metrics/<run>.csv`.
