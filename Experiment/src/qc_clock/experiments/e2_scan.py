"""E2: scan of period mismatch (liver period) and exchange coupling J (Jx = Jz = J).

Grid A uses the project's |00> initial state and records entanglement.
Grid B uses Y-eigenstates (+y SCN, -y liver), where the flip-flop dynamics is an
exact two-level problem, and compares the simulated transfer with
P_max = 16 J^2 / (16 J^2 + Delta^2).
"""

import numpy as np
from ..analysis import concurrence, flip_flop_prediction
from ..config import Config, InitialState, Model, Simulation
from .common import BLUES, COLORS, Experiment, plt

PERIODS_LIVER = [24.5, 25.2, 26.0, 27.0, 28.0]
COUPLINGS = [0.001, 0.003, 0.01, 0.02, 0.03]
DURATION_H, OUTPUT_H, MAX_STEP_H = 1000.0, 1.0, 0.25
Y_STATES = InitialState(np.pi / 2, np.pi / 2, np.pi / 2, -np.pi / 2)


def config_for(t2, j, initial=InitialState()) -> Config:
    return Config(model=Model(period_liver_h=t2, j_x_per_h=j, j_z_per_h=j), initial=initial,
                  simulation=Simulation(duration_h=DURATION_H, output_step_h=OUTPUT_H, max_step_h=MAX_STEP_H))


def main(root):
    exp = Experiment(root, "E2", "detuning_coupling_scan", "Period mismatch vs exchange coupling",
                     "How do entanglement (|00> start) and excitation transfer (Y-eigenstate start) "
                     "depend on the frequency mismatch Delta and on J, and does transfer follow "
                     "the two-level formula 16J^2/(16J^2+Delta^2)?")
    conc = np.zeros((len(COUPLINGS), len(PERIODS_LIVER)))
    purity = np.zeros_like(conc)
    transfer = np.zeros_like(conc)
    predicted = np.zeros_like(conc)
    rows = []
    for a, j in enumerate(COUPLINGS):
        for b, t2 in enumerate(PERIODS_LIVER):
            tag = f"T2_{t2:g}_J_{j:g}".replace(".", "p")
            ra = exp.run(f"A_{tag}", config_for(t2, j), "|00> start")
            conc[a, b] = max(concurrence(rho) for rho in ra.density_matrices)
            purity[a, b] = ((1 + np.sum(ra.bloch[:, 0] ** 2, axis=1)) / 2).min()
            cb = config_for(t2, j, Y_STATES)
            rb = exp.run(f"B_{tag}", cb, "+y SCN, -y liver start")
            p = (1 - rb.bloch[:, 0, 1]) / 2
            pred = flip_flop_prediction(cb)
            transfer[a, b], predicted[a, b] = p.max(), pred["max_transfer"]
            rows.append([t2, j, pred["delta_rad_per_h"], conc[a, b], purity[a, b], p.max(),
                         pred["max_transfer"], pred["first_max_transfer_h"],
                         rb.times_h[np.argmax(p >= p.max() - 1e-3)],  # first time within 1e-3 of the max
                         pred["first_max_transfer_h"] <= DURATION_H])
    exp.write_csv("summary.csv", ["period_liver_h", "J_per_h", "delta_rad_per_h", "A_max_concurrence",
                                  "A_min_local_purity", "B_max_transfer_sim", "B_max_transfer_pred",
                                  "B_first_max_pred_h", "B_first_max_sim_h", "B_max_within_window"], rows)

    deltas = [r[2] for r in rows[:len(PERIODS_LIVER)]]
    fig, ax = plt.subplots(figsize=(6.4, 4), constrained_layout=True)
    image = ax.imshow(conc, origin="lower", cmap=BLUES, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(PERIODS_LIVER)), [f"{t:g}\n(Δ={d:.4f})" for t, d in zip(PERIODS_LIVER, deltas)])
    ax.set_yticks(range(len(COUPLINGS)), [f"{j:g}" for j in COUPLINGS])
    ax.set(xlabel="Liver period T2 (h); SCN period 24.5 h", ylabel="J = Jx = Jz (1/h)",
           title="Grid A: max concurrence over 1000 h, |00> start")
    ax.grid(False)
    for a in range(len(COUPLINGS)):
        for b in range(len(PERIODS_LIVER)):
            ax.text(b, a, f"{conc[a, b]:.2f}", ha="center", va="center",
                    color="white" if conc[a, b] > 0.55 else "#1f2933", fontsize=8)
    fig.colorbar(image, ax=ax, label="Concurrence")
    exp.save_figure(fig, "A_max_concurrence.png")

    fig, ax = plt.subplots(figsize=(6.4, 4), constrained_layout=True)
    dense = np.linspace(0, max(deltas) * 1.05, 300)
    for k, j in enumerate([0.003, 0.01, 0.03]):
        a = COUPLINGS.index(j)
        color = COLORS[k]
        ax.plot(dense, 16 * j ** 2 / (16 * j ** 2 + dense ** 2), color=color, label=f"J={j:g} formula")
        ax.plot(deltas, transfer[a], "o", color=color, markersize=6, markeredgecolor="white",
                label=f"J={j:g} simulated")
    ax.set(xlabel="Δ = ω_SCN − ω_liver (rad/h)", ylabel="Max transfer probability",
           ylim=(-0.03, 1.05), title="Grid B: simulated transfer vs two-level formula")
    ax.legend(ncol=2, fontsize=7)
    exp.save_figure(fig, "B_transfer_vs_formula.png")

    within = [r for r in rows if r[9]]
    err = max(abs(r[5] - r[6]) for r in within)
    exp.finish(
        "## Numbers\n\n"
        f"- Grid: T2 in {PERIODS_LIVER} h, J in {COUPLINGS} 1/h, {DURATION_H:g} h each (50 runs).\n"
        f"- Grid A max concurrence ranges {conc.min():.3f}–{conc.max():.3f}; see `figures/A_max_concurrence.png`.\n"
        f"- Grid B: for the {len(within)} grid points whose predicted first maximum falls inside the "
        f"window, |simulated − predicted| max transfer ≤ {err:.1e}. Points outside the window "
        "(weak J, small Δ) have not completed a half exchange and are flagged `B_max_within_window = False`.\n\n"
        "Full table: `summary.csv`. Figures: `figures/A_max_concurrence.png`, `figures/B_transfer_vs_formula.png`.\n",
        {"periods_liver_h": PERIODS_LIVER, "couplings_per_h": COUPLINGS, "duration_h": DURATION_H,
         "output_step_h": OUTPUT_H, "max_step_h": MAX_STEP_H,
         "grid_B_initial": "scn (theta, phi) = (pi/2, pi/2) = +y; liver (pi/2, -pi/2) = -y"})
    return exp.dir
