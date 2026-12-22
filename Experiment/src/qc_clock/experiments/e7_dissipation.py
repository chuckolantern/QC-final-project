"""E7: model C, local vs collective (common-environment) dephasing, with and without coupling."""

import numpy as np
from ..analysis import entanglement_series, sliding_pearson
from ..config import Config, Dissipation, Model, Simulation
from .common import COLORS, Experiment, plt

DURATION_H, LONG_DURATION_H, OUTPUT_H, MAX_STEP_H = 720.0, 2160.0, 1.0, 0.25
GAMMA, J, WINDOW_H = 0.01, 0.01, 24.5
ZZ_DIAG = np.array([1.0, -1.0, -1.0, 1.0])
W1, W2 = 2 * np.pi / 24.5, 2 * np.pi / 25.2
CASES = [  # name, J, dissipation, duration, label
    ("unitary_J0", 0.0, Dissipation(), DURATION_H, "J=0, no dissipation"),
    ("local_J0", 0.0, Dissipation(gamma_phi_per_h=GAMMA), DURATION_H, "J=0, local dephasing"),
    ("collective_J0", 0.0, Dissipation(gamma_collective_per_h=GAMMA), DURATION_H, "J=0, collective dephasing"),
    ("unitary_J", J, Dissipation(), DURATION_H, "J=0.01, no dissipation"),
    ("local_J", J, Dissipation(gamma_phi_per_h=GAMMA), DURATION_H, "J=0.01, local dephasing"),
    ("collective_J", J, Dissipation(gamma_collective_per_h=GAMMA), DURATION_H, "J=0.01, collective dephasing"),
    ("collective_J_long", J, Dissipation(gamma_collective_per_h=GAMMA), LONG_DURATION_H,
     "J=0.01, collective dephasing, 90 days"),
]


def spectral_peak_period(t, s, start):
    """Period (h) of the largest FFT peak of s for t >= start (8x zero padding refines the peak location;
    the nominal resolution is still set by the window length)."""
    x = s[t >= start] - s[t >= start].mean()
    n = 8 * len(x)
    freqs = np.fft.rfftfreq(n, t[1] - t[0])
    power = np.abs(np.fft.rfft(x, n))
    return float(1 / freqs[1:][power[1:].argmax()])


def block_means(starts, values, width):
    edges = np.arange(0, starts[-1] + width, width)
    return [float(np.nanmean(values[(starts >= a) & (starts < a + width)])) for a in edges[:-1]]


def main(root):
    exp = Experiment(root, "E7", "local_vs_collective_dephasing", "Model C: local vs collective dephasing",
                     "Does a shared (collective) dephasing environment make the SCN and liver signals "
                     "lock in phase, compared with independent (local) dephasing, with and without the "
                     "direct XX+ZZ coupling?")
    series, rows = {}, []
    for name, j, diss, duration, label in CASES:
        config = Config(model=Model(j_x_per_h=j, j_z_per_h=j), dissipation=diss,
                        simulation=Simulation(duration_h=duration, output_step_h=OUTPUT_H, max_step_h=MAX_STEP_H))
        r = exp.run(name, config, label)
        t, s1, s2 = r.times_h, r.bloch[:, 0, 2], r.bloch[:, 1, 2]
        starts, pearson = sliding_pearson(t, s1, s2, WINDOW_H)
        ent = entanglement_series(r.density_matrices)
        connected = r.density_matrices.diagonal(axis1=1, axis2=2).real @ ZZ_DIAG - s1 * s2
        length = np.linalg.norm(r.bloch, axis=2)
        exp.write_csv(f"metrics/{name}.csv",
                      ["time_h", "s_scn", "s_liver", "bloch_length_scn", "bloch_length_liver", "global_purity",
                       "connected_ZZ", "mutual_information_bits", "concurrence"],
                      np.column_stack([t, s1, s2, length, r.purity, connected, ent["mutual_information"],
                                       ent["concurrence"]]).tolist())
        exp.write_csv(f"metrics/{name}_pearson.csv", ["window_start_h", "pearson_C"],
                      np.column_stack([starts, pearson]).tolist())
        spectral_from = duration - 720 if duration > DURATION_H else 240.0
        blocks = block_means(starts, pearson, 120.0)
        rows.append([name, j, diss.gamma_phi_per_h, diss.gamma_collective_per_h, duration,
                     float(np.nanmean(pearson[starts >= duration - 240 - WINDOW_H])),
                     spectral_peak_period(t, s1, spectral_from), spectral_peak_period(t, s2, spectral_from),
                     spectral_from, length[240, 0], length[720, 0], length[-1, 0], r.purity[-1],
                     float(np.abs(connected).max()), float(ent["mutual_information"][-1])])
        series[name] = dict(t=t, s1=s1, s2=s2, starts=starts, pearson=pearson, length=length,
                            connected=connected, blocks=blocks, label=label)
    exp.write_csv("summary.csv", ["run", "J_per_h", "gamma_phi_local", "gamma_collective", "duration_h",
                                  "pearson_mean_last_240h", "peak_period_scn_h", "peak_period_liver_h",
                                  "spectrum_from_h", "bloch_length_scn_240h", "bloch_length_scn_720h",
                                  "bloch_length_scn_end", "global_purity_end", "max_abs_connected_ZZ",
                                  "mutual_information_end_bits"], rows)
    exp.write_csv("metrics/pearson_block_means_120h.csv", ["run", *[f"{a}-{a + 120}h" for a in range(0, 2160, 120)]],
                  [[name, *series[name]["blocks"]] for name, *_ in CASES])

    fig, axes = plt.subplots(2, 1, figsize=(8, 5.2), sharex=True, constrained_layout=True)
    for ax, group in zip(axes, (CASES[:3], CASES[3:6])):
        for k, (name, *_) in enumerate(group):
            ax.plot(series[name]["starts"], series[name]["pearson"], color=COLORS[k], label=series[name]["label"])
        ax.set(ylabel=f"Pearson C ({WINDOW_H:g} h window)", ylim=(-1.05, 1.05))
        ax.legend(loc="lower left", fontsize=7)
    axes[-1].set_xlabel("Window start (h)")
    exp.save_figure(fig, "pearson_sync.png")

    fig, axes = plt.subplots(2, 2, figsize=(10, 5.2), sharex=True, constrained_layout=True)
    for col, name in enumerate(("local_J", "collective_J")):
        d = series[name]
        axes[0, col].plot(d["t"], d["s1"], color=COLORS[0], label="SCN <Z>")
        axes[0, col].plot(d["t"], d["s2"], color=COLORS[1], label="Liver <Z>")
        axes[0, col].set(ylim=(-1.05, 1.05), title=d["label"])
        axes[1, col].semilogy(d["t"], np.maximum(d["length"][:, 0], 1e-6), color=COLORS[0])
        axes[1, col].set(ylabel="SCN Bloch length (log)", xlabel="Time (h)", ylim=(1e-4, 1.5))
    axes[0, 0].legend(loc="lower left", fontsize=7)
    exp.save_figure(fig, "signals_with_coupling.png")

    d = series["collective_J_long"]
    late = d["t"] >= LONG_DURATION_H - 240
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.2), constrained_layout=True)
    axes[0].plot(d["t"][late], d["s1"][late], color=COLORS[0], label="SCN <Z>")
    axes[0].plot(d["t"][late], d["s2"][late], color=COLORS[1], label="Liver <Z>")
    axes[0].set(xlabel="Time (h)", ylabel="<Z>", title="Collective dephasing, J=0.01: last 10 days")
    axes[0].legend(fontsize=7)
    axes[1].plot(d["starts"], d["pearson"], color=COLORS[2])
    axes[1].set(xlabel="Window start (h)", ylabel="Pearson C", ylim=(-1.05, 1.05), title="90-day Pearson C")
    exp.save_figure(fig, "collective_long_run.png")

    fig, ax = plt.subplots(figsize=(8, 3), constrained_layout=True)
    for k, name in enumerate(("local_J0", "collective_J0")):
        ax.plot(series[name]["t"], series[name]["connected"], color=COLORS[k], label=series[name]["label"])
    ax.set(xlabel="Time (h)", ylabel="<Z1Z2> − <Z1><Z2>", title="J = 0: identical local signals, different correlations")
    ax.legend(fontsize=7)
    exp.save_figure(fig, "J0_connected_correlation.png")

    omega = np.sqrt((W1 - W2) ** 2 + 16 * J ** 2)
    mode_periods = (2 * np.pi / ((W1 + W2) / 2 + omega / 2), 2 * np.pi / ((W1 + W2) / 2 - omega / 2))
    long_len = series["collective_J_long"]["length"][:, 0]
    tl = series["collective_J_long"]["t"]
    fit = (tl >= 480)
    decay_rate = float(-np.polyfit(tl[fit], np.log(long_len[fit]), 1)[0])
    same_local = np.abs(series["local_J0"]["s1"] - series["collective_J0"]["s1"]).max()
    table = "\n".join(f"| {r[0]} | {r[5]:+.3f} | {r[6]:.1f} / {r[7]:.1f} | {r[9]:.3f} | {r[10]:.1e} | {r[11]:.1e} | "
                      f"{r[13]:.3f} | {r[14]:.3f} |" for r in rows)
    exp.finish(
        "## Numbers\n\n"
        f"γ = {GAMMA}/h in the dissipative runs; J = Jx = Jz. Pearson C uses a {WINDOW_H:g} h sliding window "
        "on the two <Z> signals. Peak periods come from the FFT of each <Z> after `spectrum_from_h` "
        "(nominal resolution about T²/window, ≈1–2 h near 25 h).\n\n"
        "| run | mean C, last 240 h | peak period SCN / liver (h) | |r_SCN| 240 h | 720 h | end | "
        "max abs connected ZZ | mutual info at end (bits) |\n|---|---|---|---|---|---|---|---|\n" + table + "\n\n"
        f"- J = 0: local and collective dephasing give identical local signals (max difference {same_local:.1e}); "
        "the cross terms of the collective dissipator cancel under the partial trace. The difference shows only "
        "in two-qubit correlations (`figures/J0_connected_correlation.png`).\n"
        f"- J = 0.01 flip-flop normal modes predict <Z> periods 2π/(ω̄ ± Ω/2) = {mode_periods[0]:.2f} h and "
        f"{mode_periods[1]:.2f} h (Ω = √(Δ² + 16J²) = {omega:.4f} rad/h).\n"
        f"- Collective dephasing, J = 0.01, 90 days: SCN Bloch length decays at {decay_rate:.1e}/h after 480 h, "
        f"compared with γ = {GAMMA}/h. Block means of C every 120 h: `metrics/pearson_block_means_120h.csv`.\n"
        "- Pearson C over a sliding window is the synchronization measure of Giorgi et al., PRA 88, 042115 (2013). "
        "A two-level system has no limit cycle (Roulet & Bruder, PRL 121, 053601 (2018)).\n"
        "- Pilot choice of γ: at γ = 0.05/h the local-dephasing Bloch length fell below 0.003 by 240 h, leaving no "
        "measurable signal, so γ = 0.01/h was used.\n\n"
        "Figures: `figures/pearson_sync.png`, `figures/signals_with_coupling.png`, `figures/collective_long_run.png`, "
        "`figures/J0_connected_correlation.png`.\n",
        {"duration_h": DURATION_H, "long_duration_h": LONG_DURATION_H, "output_step_h": OUTPUT_H,
         "max_step_h": MAX_STEP_H, "gamma_per_h": GAMMA, "J_per_h": J, "pearson_window_h": WINDOW_H,
         "spectrum": "FFT of mean-removed <Z>, 8x zero padding, from 240 h (720 h runs) or last 720 h (long run)",
         "decay_fit": "log-linear fit of SCN Bloch length for t >= 480 h, long run",
         "predicted_mode_periods_h": list(mode_periods), "measured_long_decay_rate_per_h": decay_rate,
         "pilot_note": "gamma=0.05/h tested first; local Bloch length < 0.003 by 240 h"})
    return exp.dir
