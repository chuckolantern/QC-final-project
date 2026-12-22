# E6: Mean-field (product state) vs full quantum dynamics

**Question.** If the two clocks are forced to stay in a product state (two classical Bloch vectors in each other's mean field), how far do they drift from the full quantum result, and does the drift track entanglement?

Generated 2026-12-07T04:12:22+00:00 by `/Users/caojunxiang/Desktop/VSCodeProjects/Physics/QCI/QC-final-project/Experiment/src/qc_clock/experiments/__main__.py all --root outputs/experiments_mac`. Every run's exact settings are in `configs/` and `manifest.json`.

## Numbers

| J (1/h) | max Bloch-vector deviation | max S(SCN) bits | Pearson(deviation, entropy) |
|---|---|---|---|
| 0.002 | 0.335 at 240 h | 0.413 | 0.949 |
| 0.01 | 1.979 at 156 h | 0.956 | -0.162 |

Mean field: dr_i/dt = 2 B_i × r_i with B_SCN = (Jx x_liver, ω_SCN/2, Jz z_liver) and symmetric for the liver, integrated with DOP853 (rtol 1e-11). Its Bloch vectors keep unit length by construction; the quantum reduced Bloch vectors shrink when the qubits entangle. With J = 0 the two agree to 1e-9 (test `test_mean_field_exact_without_coupling`).

The deviation is not a function of entanglement alone: compare the times of maximum deviation and maximum entropy in `metrics/<run>.csv` (and the Pearson column above) before reading it that way.

Figure: `figures/mean_field_vs_quantum.png`.
