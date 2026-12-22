"""E5: entanglement and correlations of the E1 runs, from saved density matrices only."""

from pathlib import Path
import numpy as np
from ..analysis import entanglement_series
from .common import COLORS, Experiment, plt
from .e1_coupling import CASES

METRICS = ("concurrence", "entropy_scn", "entropy_liver", "entropy_global", "mutual_information")


def main(root, e1_dir: Path | None = None):
    e1_dir = Path(e1_dir or Path(root) / "E1_coupling_structure")
    if not (e1_dir / "manifest.json").exists():
        raise SystemExit(f"E5 needs E1 output first: {e1_dir} not found")
    exp = Experiment(root, "E5", "entanglement_metrics", "Entanglement and correlations of the E1 runs",
                     "How much entanglement does each coupling form create, and when? "
                     "(Wootters concurrence, entanglement entropy, quantum mutual information)")
    series, rows = {}, []
    for name, *_ in CASES:
        path = e1_dir / "runs" / name / "states.npz"
        exp.add_input(path, f"E1 run {name}")
        with np.load(path) as data:
            t, matrices = data["times_h"], data["density_matrices"]
        s = entanglement_series(matrices)
        series[name] = s
        exp.write_csv(f"metrics/{name}.csv", ["time_h", *METRICS],
                      np.column_stack([t, *(s[m] for m in METRICS)]).tolist())
        i = int(s["concurrence"].argmax())
        rows.append([name, s["concurrence"].max(), t[i], s["entropy_scn"].max(),
                     s["mutual_information"].max(), s["entropy_global"].max(),
                     np.abs(s["entropy_scn"] - s["entropy_liver"]).max()])
    exp.write_csv("summary.csv", ["run", "max_concurrence", "time_of_max_h", "max_entropy_scn_bits",
                                  "max_mutual_information_bits", "max_global_entropy_bits",
                                  "max_abs_entropy_scn_minus_liver"], rows)

    fig, axes = plt.subplots(2, 1, figsize=(8, 5), sharex=True, constrained_layout=True)
    for k, (name, *_, label) in enumerate(CASES):
        axes[0].plot(t, series[name]["concurrence"], color=COLORS[k], label=label)
        axes[1].plot(t, series[name]["mutual_information"], color=COLORS[k], label=label)
    axes[0].set(ylabel="Concurrence", ylim=(-0.02, 1.02))
    axes[1].set(ylabel="Mutual information (bits)", xlabel="Time (h)", ylim=(-0.04, 2.04))
    axes[0].legend(loc="upper left")
    exp.save_figure(fig, "entanglement.png")

    table = "\n".join(f"| {r[0]} | {r[1]:.3f} at {r[2]:.1f} h | {r[3]:.3f} | {r[4]:.3f} | {r[5]:.1e} |" for r in rows)
    exp.finish(
        "## Numbers\n\n| run | max concurrence | max S(SCN) bits | max mutual info bits | max global entropy |\n"
        "|---|---|---|---|---|\n" + table + "\n\n"
        "For a globally pure state S(SCN) = S(liver) and mutual information = 2 S(SCN); "
        "the global-entropy column confirms purity (numerical zero). Concurrence follows Wootters, "
        "PRL 80, 2245 (1998); mutual information as a synchronization order parameter follows "
        "Ameri et al., PRA 91, 012301 (2015).\n\nFigure: `figures/entanglement.png`. "
        "Per-time values: `metrics/<run>.csv`.\n",
        {"source_experiment": str(e1_dir), "entropy_units": "bits"})
    return exp.dir
