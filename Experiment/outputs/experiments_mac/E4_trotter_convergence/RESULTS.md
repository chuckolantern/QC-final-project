# E4: Trotter error: Lie-Trotter vs Strang

**Question.** How does the integration error at 48 h scale with the step size for first-order Lie-Trotter and second-order Strang splitting, how does it depend on the coupling (the commutator [A, B]), and how close is it to the Childs et al. commutator bound?

Generated 2026-12-22T11:44:26+00:00 by `/Users/caojunxiang/Desktop/VSCodeProjects/Physics/QCI/QC-final-project/Experiment/src/qc_clock/experiments/__main__.py E3 E4 --root outputs/experiments_mac`. Every run's exact settings are in `configs/` and `manifest.json`.

## Numbers

Final time 48 h (the original baseline length), one output interval so dt is exactly [0.8, 0.4, 0.2, 0.1, 0.05, 0.025] h. Reference: exact expm of H (unitary) or of the Lindblad Liouvillian (dephasing case). Errors below 1e-11 are excluded from the slope fit as round-off.

| case | order | log-log slope | points used |
|---|---|---|---|
| unitary_J0p01 | 1 | 1.000 | 6 |
| unitary_J0p01 | 2 | 2.000 | 6 |
| unitary_J0p05 | 1 | 1.000 | 6 |
| unitary_J0p05 | 2 | 2.000 | 6 |
| local_dephasing_J0p01 | 1 | 1.001 | 6 |
| local_dephasing_J0p01 | 2 | 2.001 | 6 |

- Measured state error / Childs commutator bound (unitary cases): 1.02e-01 to 4.22e-01 (a value ≤ 1 means the bound holds).
- Every run: `summary.csv` (error, trace distance, bound, circuit depth). Figure: `figures/convergence.png`.
