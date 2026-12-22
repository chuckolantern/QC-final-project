"""E3: initial internal phase difference between SCN and liver (plan 5.2), with and without coupling."""

import numpy as np
from ..analysis import concurrence, internal_phase_difference, peak_times
from ..config import Config, InitialState, Model, Simulation
from .common import COLORS, Experiment, plt

T_SCN, T_LIVER = 24.5, 25.2
DELTAS_H = [-6.0, 0.0, 3.0, 6.0, 12.0]  # liver peak later than SCN by delta (plan sign convention)
COUPLINGS = [0.0, 0.002, 0.01]
DURATION_H, OUTPUT_H, MAX_STEP_H = 240.0, 0.1, 0.1
PROMINENCE, TRACK_WINDOW_H, LOW_AMPLITUDE = 0.2, 6.0, 0.5


def liver_theta(delta_h: float) -> float:
    """RY angle putting the liver's free rhythm at cos(w2 (t - delta)): theta = -w2 delta."""
    return -2 * np.pi * delta_h / T_LIVER


def config_for(delta, j) -> Config:
    return Config(model=Model(period_scn_h=T_SCN, period_liver_h=T_LIVER, j_x_per_h=j, j_z_per_h=j),
                  initial=InitialState(liver_theta=liver_theta(delta)),
                  simulation=Simulation(duration_h=DURATION_H, output_step_h=OUTPUT_H, max_step_h=MAX_STEP_H))


def tag(x):
    return f"{x:+g}".replace("+", "p").replace("-", "m").replace(".", "_")


def main(root):
    exp = Experiment(root, "E3", "initial_phase_offset", "Initial SCN-liver phase difference",
                     "If the liver starts delta hours behind (delta > 0) or ahead (delta < 0) of the SCN, how does "
                     "the internal phase difference d_n = t_liver,n - t_scn,n (plan 5.2) evolve without coupling, "
                     "with weak coupling and with the default coupling, and does the offset change how strongly "
                     "the two qubits entangle?")
    rows, series = [], {}
    drift_free = T_LIVER - T_SCN  # d_n grows by T2 - T1 per SCN cycle when uncoupled
    for j in COUPLINGS:
        for delta in DELTAS_H:
            name = f"J_{tag(j)}_delta_{tag(delta)}h"
            r = exp.run(name, config_for(delta, j), f"J={j:g}, liver lag {delta:+g} h")
            t, s1, s2 = r.times_h, r.bloch[:, 0, 2], r.bloch[:, 1, 2]
            p1, h1 = peak_times(t, s1, T_SCN, PROMINENCE)
            p2, h2 = peak_times(t, s2, T_LIVER, PROMINENCE)
            pairs = internal_phase_difference(p1, p2, delta, TRACK_WINDOW_H)
            scn_height = dict(zip(p1.tolist(), h1.tolist()))
            free = lambda tp: delta + drift_free * tp / T_SCN  # uncoupled d at the same time
            records = []
            for tp, d, k in pairs:
                hs, hl = scn_height[tp], (float(h2[k]) if k is not None else None)
                low = d is not None and min(hs, hl) < LOW_AMPLITUDE
                records.append((tp, d, free(tp), hs, hl, low))
            defined = [(n, tp, d) for n, (tp, d, *_) in enumerate(records) if d is not None]
            reliable = [rec for rec in records if rec[1] is not None and not rec[5]]
            dev = [abs(rec[1] - rec[2]) for rec in reliable]
            exp.write_csv(f"metrics/{name}_phase.csv",
                          ["scn_peak_h", "d_n_h", "uncoupled_prediction_h", "scn_peak_height",
                           "liver_peak_height", "low_amplitude"],
                          [[tp, "" if d is None else d, f, hs, "" if hl is None else hl, low]
                           for tp, d, f, hs, hl, low in records])
            conc = max(concurrence(rho) for rho in r.density_matrices[::10])
            rows.append([j, delta, len(p1), len(p2), len(defined), len(pairs) - len(defined), len(reliable),
                         defined[0][2] if defined else "", defined[-1][2] if defined else "",
                         max(dev) if dev else "", conc])
            series[(j, delta)] = dict(t=t, s1=s1, s2=s2, records=records)
    exp.write_csv("summary.csv", ["J_per_h", "delta_h", "scn_peaks", "liver_peaks", "d_n_defined",
                                  "d_n_undefined", "d_n_reliable", "d_first_h", "d_last_h",
                                  "max_abs_d_minus_uncoupled_reliable_h", "max_concurrence"], rows)

    fig, axes = plt.subplots(1, len(COUPLINGS), figsize=(12, 3.8), sharey=True, constrained_layout=True)
    for ax, j in zip(axes, COUPLINGS):
        for k, delta in enumerate(DELTAS_H):
            color = (COLORS + ["#7c3aed"])[k]
            rec = [r_ for r_ in series[(j, delta)]["records"] if r_[1] is not None]
            ax.plot([r_[0] for r_ in rec], [r_[1] for r_ in rec], "-", color=color, linewidth=1.2,
                    label=f"δ = {delta:+g} h")
            ok = [r_ for r_ in rec if not r_[5]]
            low = [r_ for r_ in rec if r_[5]]
            ax.plot([r_[0] for r_ in ok], [r_[1] for r_ in ok], "o", color=color, markersize=5, markeredgecolor="white")
            ax.plot([r_[0] for r_ in low], [r_[1] for r_ in low], "o", markerfacecolor="white", markeredgecolor=color,
                    markersize=5)
            ax.plot([0, DURATION_H], [delta, delta + DURATION_H / T_SCN * drift_free], color=color,
                    linestyle=":", linewidth=1)
        ax.set(title=f"J = {j:g}/h", xlabel="SCN peak time (h)")
    axes[0].set_ylabel("d_n = t_liver − t_SCN (h)")
    axes[0].legend(fontsize=7, loc="upper left")
    fig.suptitle("Internal phase difference per cycle (dotted: uncoupled δ + (T₂ − T₁)t/T₁; "
                 "hollow: a peak below 0.5, unreliable; gaps: no matching liver peak)", fontsize=9)
    exp.save_figure(fig, "phase_difference.png")

    fig, axes = plt.subplots(len(COUPLINGS), 1, figsize=(8, 6.4), sharex=True, constrained_layout=True)
    for ax, j in zip(axes, COUPLINGS):
        s = series[(j, 6.0)]
        ax.plot(s["t"], s["s1"], color=COLORS[0], label="SCN <Z>")
        ax.plot(s["t"], s["s2"], color=COLORS[1], label="Liver <Z>")
        ax.set(ylabel="<Z>", ylim=(-1.05, 1.05), title=f"δ = +6 h, J = {j:g}/h")
    axes[0].legend(loc="lower left", ncol=2, fontsize=7)
    axes[-1].set_xlabel("Time (h)")
    exp.save_figure(fig, "Z_traces_delta6.png")

    fig, ax = plt.subplots(figsize=(6, 3.4), constrained_layout=True)
    for k, j in enumerate(COUPLINGS[1:]):
        ax.plot(DELTAS_H, [r[10] for r in rows if r[0] == j], "o-", color=COLORS[k], markeredgecolor="white",
                label=f"J = {j:g}/h")
    ax.set(xlabel="Initial liver lag δ (h)", ylabel="Max concurrence (240 h)", ylim=(-0.03, 1.03))
    ax.legend(fontsize=7)
    exp.save_figure(fig, "concurrence_vs_delta.png")

    table = "\n".join(
        f"| {r[0]:g} | {r[1]:+g} | {r[4]}/{r[4] + r[5]} | {r[6]} | "
        + (f"{r[7]:+.2f} → {r[8]:+.2f}" if r[4] else "—") + " | "
        + (f"{r[9]:.2f}" if r[6] else "—") + f" | {r[10]:.3f} |" for r in rows)
    exp.finish(
        "## Numbers\n\n"
        f"δ > 0 means the liver's free rhythm peaks δ h after the SCN (liver_theta = −2πδ/T₂). "
        f"Uncoupled prediction at the same time: d(t) = δ + (T₂ − T₁) t / T₁ = δ + {drift_free:.1f} t/{T_SCN:g} h. Peaks need prominence ≥ "
        f"{PROMINENCE}; a d_n whose SCN or liver peak is below {LOW_AMPLITUDE} is kept but flagged unreliable; a liver peak is paired with an SCN peak only within ±{TRACK_WINDOW_H:g} h of the tracked "
        "prediction (otherwise d_n is undefined, as plan 5.3 requires for low amplitude or multiple peaks).\n\n"
        "| J (1/h) | δ (h) | d_n defined | reliable (both peaks ≥ 0.5) | d first → last (h) | "
        "max abs(d − uncoupled), reliable only (h) | max concurrence |\n|---|---|---|---|---|---|---|\n" + table + "\n\n"
        "Per-cycle values: `metrics/<run>_phase.csv`. Figures: `figures/phase_difference.png`, "
        "`figures/Z_traces_delta6.png`, `figures/concurrence_vs_delta.png`.\n",
        {"deltas_h": DELTAS_H, "couplings_per_h": COUPLINGS, "duration_h": DURATION_H, "output_step_h": OUTPUT_H,
         "max_step_h": MAX_STEP_H, "peak_prominence": PROMINENCE, "low_amplitude_flag": LOW_AMPLITUDE, "tracking_window_h": TRACK_WINDOW_H,
         "liver_theta_rule": "-2*pi*delta/T_liver",
         "uncoupled_prediction": "delta + (T_liver - T_scn) * t_scn_peak / T_scn", "concurrence_sampling": "every 10th snapshot (1 h)"})
    return exp.dir
