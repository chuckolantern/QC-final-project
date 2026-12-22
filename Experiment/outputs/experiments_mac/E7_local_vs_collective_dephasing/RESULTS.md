# E7: Model C: local vs collective dephasing

**Question.** Does a shared (collective) dephasing environment make the SCN and liver signals lock in phase, compared with independent (local) dephasing, with and without the direct XX+ZZ coupling?

Generated 2026-12-07T04:12:23+00:00 by `/Users/caojunxiang/Desktop/VSCodeProjects/Physics/QCI/QC-final-project/Experiment/src/qc_clock/experiments/__main__.py all --root outputs/experiments_mac`. Every run's exact settings are in `configs/` and `manifest.json`.

## Numbers

γ = 0.01/h in the dissipative runs; J = Jx = Jz. Pearson C uses a 24.5 h sliding window on the two <Z> signals. Peak periods come from the FFT of each <Z> after `spectrum_from_h` (nominal resolution about T²/window, ≈1–2 h near 25 h).

| run | mean C, last 240 h | peak period SCN / liver (h) | |r_SCN| 240 h | 720 h | end | max abs connected ZZ | mutual info at end (bits) |
|---|---|---|---|---|---|---|---|
| unitary_J0 | -0.443 | 24.5 / 25.2 | 1.000 | 1.0e+00 | 1.0e+00 | 0.000 | 0.000 |
| local_J0 | -0.444 | 24.5 / 25.2 | 0.300 | 2.7e-02 | 2.7e-02 | 0.000 | -0.000 |
| collective_J0 | -0.444 | 24.5 / 25.2 | 0.300 | 2.7e-02 | 2.7e-02 | 0.190 | 0.001 |
| unitary_J | +0.706 | 23.0 / 26.9 | 0.291 | 5.1e-01 | 5.1e-01 | 0.968 | 1.602 |
| local_J | +0.390 | 23.2 / 26.9 | 0.045 | 7.3e-04 | 7.3e-04 | 0.429 | 0.000 |
| collective_J | -0.782 | 22.9 / 27.3 | 0.082 | 4.8e-02 | 4.8e-02 | 0.514 | 0.248 |
| collective_J_long | -0.821 | 23.0 / 27.1 | 0.082 | 4.8e-02 | 3.6e-02 | 0.514 | 0.123 |

- J = 0: local and collective dephasing give identical local signals (max difference 2.0e-13); the cross terms of the collective dissipator cancel under the partial trace. The difference shows only in two-qubit correlations (`figures/J0_connected_correlation.png`).
- J = 0.01 flip-flop normal modes predict <Z> periods 2π/(ω̄ ± Ω/2) = 23.00 h and 27.02 h (Ω = √(Δ² + 16J²) = 0.0406 rad/h).
- Collective dephasing, J = 0.01, 90 days: SCN Bloch length decays at 2.0e-04/h after 480 h, compared with γ = 0.01/h. Block means of C every 120 h: `metrics/pearson_block_means_120h.csv`.
- Pearson C over a sliding window is the synchronization measure of Giorgi et al., PRA 88, 042115 (2013). A two-level system has no limit cycle (Roulet & Bruder, PRL 121, 053601 (2018)).
- Pilot choice of γ: at γ = 0.05/h the local-dephasing Bloch length fell below 0.003 by 240 h, leaving no measurable signal, so γ = 0.01/h was used.

Figures: `figures/pearson_sync.png`, `figures/signals_with_coupling.png`, `figures/collective_long_run.png`, `figures/J0_connected_correlation.png`.
