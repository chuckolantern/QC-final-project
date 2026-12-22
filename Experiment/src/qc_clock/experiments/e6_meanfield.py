"""E6: product-state (mean-field, classical) approximation vs the full quantum state."""

import numpy as np
from ..analysis import entanglement_series, mean_field
from ..config import Config, Model, Simulation
from .common import COLORS, Experiment, plt

DURATION_H, OUTPUT_H, MAX_STEP_H = 240.0, 0.5, 0.1
COUPLINGS = [0.002, 0.01]


def main(root):
    exp = Experiment(root, "E6", "mean_field_vs_quantum", "Mean-field (product state) vs full quantum dynamics",
                     "If the two clocks are forced to stay in a product state (two classical Bloch "
                     "vectors in each other's mean field), how far do they drift from the full "
                     "quantum result, and does the drift track entanglement?")
    rows, data = [], {}
    for j in COUPLINGS:
        name = f"J_{j:g}".replace(".", "p")
        config = Config(model=Model(j_x_per_h=j, j_z_per_h=j),
                        simulation=Simulation(duration_h=DURATION_H, output_step_h=OUTPUT_H, max_step_h=MAX_STEP_H))
        r = exp.run(name, config, f"Jx = Jz = {j}")
        mf = mean_field(config, r.times_h)
        deviation = np.linalg.norm(mf - r.bloch, axis=2)  # (time, qubit)
        entropy = entanglement_series(r.density_matrices)["entropy_scn"]
        quantum_length = np.linalg.norm(r.bloch, axis=2)
        exp.write_csv(f"metrics/{name}.csv",
                      ["time_h", "mf_scn_x", "mf_scn_y", "mf_scn_z", "mf_liver_x", "mf_liver_y", "mf_liver_z",
                       "deviation_scn", "deviation_liver", "quantum_bloch_length_scn", "entropy_scn_bits"],
                      np.column_stack([r.times_h, mf.reshape(len(r.times_h), 6), deviation,
                                       quantum_length[:, 0], entropy]).tolist())
        mask = entropy > 1e-6
        corr = float(np.corrcoef(deviation[mask, 0], entropy[mask])[0, 1])
        rows.append([j, deviation.max(), r.times_h[deviation[:, 0].argmax()], entropy.max(), corr,
                     np.abs(np.linalg.norm(mf, axis=2) - 1).max()])
        data[j] = (r.times_h, r.bloch, mf, deviation, entropy)
    exp.write_csv("summary.csv", ["J_per_h", "max_bloch_deviation", "time_of_max_h", "max_entropy_bits",
                                  "pearson_deviation_vs_entropy", "max_abs_mf_length_minus_1"], rows)

    fig, axes = plt.subplots(len(COUPLINGS), 2, figsize=(10, 5.4), sharex=True, constrained_layout=True)
    for row, j in zip(axes, COUPLINGS):
        t, bloch, mf, deviation, entropy = data[j]
        row[0].plot(t, bloch[:, 0, 2], color=COLORS[0], label="Quantum SCN <Z>")
        row[0].plot(t, mf[:, 0, 2], color=COLORS[1], linestyle="--", label="Mean-field SCN <Z>")
        row[0].set(ylabel="<Z>", ylim=(-1.05, 1.05), title=f"J = {j:g}/h")
        row[1].plot(t, deviation[:, 0], color=COLORS[0], label="|r_MF − r_Q| (SCN)")
        row[1].plot(t, entropy, color=COLORS[2], label="S(SCN), bits")
        row[1].set(ylim=(-0.05, 2.05), title=f"Deviation and entanglement, J = {j:g}/h")
    axes[0, 0].legend(loc="lower left", fontsize=7)
    axes[0, 1].legend(loc="upper left", fontsize=7)
    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    exp.save_figure(fig, "mean_field_vs_quantum.png")

    table = "\n".join(f"| {r[0]:g} | {r[1]:.3f} at {r[2]:.0f} h | {r[3]:.3f} | {r[4]:.3f} |" for r in rows)
    exp.finish(
        "## Numbers\n\n| J (1/h) | max Bloch-vector deviation | max S(SCN) bits | Pearson(deviation, entropy) |\n"
        "|---|---|---|---|\n" + table + "\n\n"
        "Mean field: dr_i/dt = 2 B_i × r_i with B_SCN = (Jx x_liver, ω_SCN/2, Jz z_liver) and symmetric for "
        "the liver, integrated with DOP853 (rtol 1e-11). Its Bloch vectors keep unit length by construction; "
        "the quantum reduced Bloch vectors shrink when the qubits entangle. With J = 0 the two agree to 1e-9 "
        "(test `test_mean_field_exact_without_coupling`).\n\n"
        "The deviation is not a function of entanglement alone: compare the times of maximum deviation and "
        "maximum entropy in `metrics/<run>.csv` (and the Pearson column above) before reading it that way.\n\nFigure: `figures/mean_field_vs_quantum.png`.\n",
        {"duration_h": DURATION_H, "output_step_h": OUTPUT_H, "max_step_h": MAX_STEP_H,
         "couplings_per_h": COUPLINGS, "mean_field_solver": "scipy solve_ivp DOP853 rtol=1e-11 atol=1e-12"})
    return exp.dir
