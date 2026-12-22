"""E1: does the operator form of the coupling (XX+ZZ vs XX-ZZ) matter at equal strength?"""

import numpy as np
from ..config import Config, Model, Simulation
from .common import COLORS, Experiment, plt

DURATION_H, OUTPUT_H, MAX_STEP_H, J = 240.0, 0.5, 0.1, 0.01
CASES = [  # name, Jx, Jz, label
    ("flip_flop", J, J, "XX+ZZ (Jx=Jz=0.01)"),
    ("counter_rotating", J, -J, "XX-ZZ (Jx=-Jz=0.01)"),
    ("uncoupled", 0.0, 0.0, "J=0"),
]


def config_for(jx, jz) -> Config:
    return Config(model=Model(j_x_per_h=jx, j_z_per_h=jz),
                  simulation=Simulation(duration_h=DURATION_H, output_step_h=OUTPUT_H, max_step_h=MAX_STEP_H))


def main(root):
    exp = Experiment(root, "E1", "coupling_structure", "Coupling operator form at equal strength",
                     "With |Jx| = |Jz| = 0.01/h fixed, how do XX+ZZ (exchange) and XX-ZZ "
                     "(counter-rotating in the Y basis) differ from no coupling over 10 days?")
    results, rows = {}, []
    for name, jx, jz, label in CASES:
        r = exp.run(name, config_for(jx, jz), label)
        results[name] = r
        local_purity = (1 + np.sum(r.bloch ** 2, axis=2)) / 2
        free = np.cos(2 * np.pi * r.times_h[:, None] / np.array([24.5, 25.2]))
        rows.append([name, jx, jz, local_purity.min(), r.times_h[local_purity[:, 0].argmin()],
                     np.abs(r.bloch[:, :, 2] - free).max(), np.abs(r.bloch[:, :, 1]).max(),
                     r.purity.min()])
    exp.write_csv("summary.csv", ["run", "j_x_per_h", "j_z_per_h", "min_local_purity", "time_of_min_h",
                                  "max_abs_Z_minus_free_cos", "max_abs_Y", "min_global_purity"], rows)

    t = results["uncoupled"].times_h
    fig, axes = plt.subplots(3, 1, figsize=(8, 6.4), sharex=True, constrained_layout=True)
    for ax, (name, *_, label) in zip(axes, CASES):
        for q, part in enumerate(("SCN", "Liver")):
            ax.plot(t, results[name].bloch[:, q, 2], color=COLORS[q], label=part)
        ax.set(ylabel="<Z>", ylim=(-1.05, 1.05), title=label)
    axes[0].legend(loc="lower left", ncol=2)
    axes[-1].set_xlabel("Time (h)")
    exp.save_figure(fig, "Z_traces.png")

    fig, ax = plt.subplots(figsize=(8, 3.2), constrained_layout=True)
    for k, (name, *_, label) in enumerate(CASES):
        purity = (1 + np.sum(results[name].bloch[:, 0] ** 2, axis=1)) / 2
        ax.plot(t, purity, color=COLORS[k], label=label)
    ax.set(xlabel="Time (h)", ylabel="Local purity (SCN = liver)", ylim=(0.48, 1.02),
           title="Local purity; the full two-qubit state stays pure in all runs")
    ax.legend(loc="lower left")
    exp.save_figure(fig, "local_purity.png")

    table = "\n".join(f"| {r[0]} | {r[1]:+.2f} | {r[2]:+.2f} | {r[3]:.3f} at {r[4]:.0f} h | {r[5]:.3f} | {r[6]:.3f} |"
                      for r in rows)
    exp.finish(
        "## Numbers\n\n| run | Jx | Jz | min local purity | max abs(Z - cos) | max abs(Y) |\n"
        "|---|---|---|---|---|---|\n" + table + "\n\n"
        "Local purity is 1 for a product state and 0.5 for a maximally entangled pair. "
        "`max |Z - cos|` is the largest departure of either qubit from its uncoupled rhythm cos(2πt/T). "
        "Entanglement measures for these runs are computed in E5.\n\n"
        "Figures: `figures/Z_traces.png`, `figures/local_purity.png`.\n",
        {"duration_h": DURATION_H, "output_step_h": OUTPUT_H, "max_step_h": MAX_STEP_H, "J": J})
    return exp.dir
