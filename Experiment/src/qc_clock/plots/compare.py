"""Compare several runs: <Z> timelines and per-cycle metrics side by side.

  python -m qc_clock.plots.compare --output outputs/compare_weeks \
      --run outputs/three_weeks_control "Control" \
      --run outputs/three_weeks_latenight "Late nights in week 2"

Each run must already have analysis/cycles.csv (python -m qc_clock.analysis.analyze).
Writes timeline.png, cycles.png and weekly.csv (per week: mean of each metric, and
the value of the last cycle whose peak falls in that week, prefixed end_).
"""

import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = ["#6b7280", "#2563eb", "#e8762b", "#111827"]
SCN, LIVER, LIGHT, MEAL = "#2563eb", "#e8762b", "#f2b705", "#16a34a"


def read_cycles(run: Path) -> dict:
    with (run / "analysis" / "cycles.csv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def weekly(c: dict) -> list[dict]:
    week = np.floor(c["scn_peak_h"] / 168).astype(int) + 1
    out = []
    for w in sorted(set(week)):
        sel = week == w
        row = {"week": w}
        keys = ["scn_period_h", "scn_amplitude", "liver_period_h", "liver_amplitude", "lag_liver_minus_scn_h"]
        keys += [k for k in ("scn_shift_vs_control_h", "liver_shift_vs_control_h") if k in c]
        for key in keys:
            row[key] = float(np.nanmean(c[key][sel])) if np.any(np.isfinite(c[key][sel])) else np.nan
        last = np.where(sel)[0][-1]  # last cycle whose peak falls in this week
        for key in ("scn_amplitude", "liver_amplitude", "lag_liver_minus_scn_h", "scn_shift_vs_control_h",
                    "liver_shift_vs_control_h"):
            if key in c:
                row["end_" + key] = float(c[key][last])
        out.append(row)
    return out


def timeline(runs, path: Path):
    fig, axes = plt.subplots(len(runs), 1, figsize=(13, 2.8 * len(runs)), sharex=True, squeeze=False)
    for ax, (run, label) in zip(axes[:, 0], runs):
        d = np.load(run / "states.npz")
        t, b = d["times_h"], d["bloch"]
        if "drives" in d.files:
            mids, dr = d["step_mid_h"], d["drives"]
            scale = max(dr.max(), 1e-12)
            ax.fill_between(mids, -1.1, -1.1 + 0.3 * dr[:, 0] / scale, color=LIGHT, alpha=0.45, lw=0,
                            label="light on SCN")
            ax.fill_between(mids, 1.1, 1.1 - 0.3 * dr[:, 1] / scale, color=MEAL, alpha=0.45, lw=0,
                            label="meal on liver")
        ax.plot(t, b[:, 0, 2], color=SCN, lw=1.5, label="SCN ⟨Z⟩")
        ax.plot(t, b[:, 1, 2], color=LIVER, lw=1.5, label="Liver ⟨Z⟩")
        for k in range(1, int(t[-1] // 24) + 1):
            ax.axvline(24 * k, color="#bbb", lw=0.4, ls=":")
        for k in range(1, int(t[-1] // 168) + 1):
            ax.axvline(168 * k, color="#444", lw=1.0)
        ax.set_ylim(-1.15, 1.15)
        ax.set_ylabel("⟨Z⟩")
        ax.set_title(label, loc="left", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0, 0].legend(loc="upper right", ncol=4, fontsize=8, frameon=False, bbox_to_anchor=(1, 1.25))
    axes[-1, 0].set_xlabel("Time (h)   dotted = every 24 h, solid = every week")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def cycle_panels(runs, path: Path):
    fig, ax = plt.subplots(2, 2, figsize=(12, 7.5))
    last_day = 0.0
    for i, (run, label) in enumerate(runs):
        c = read_cycles(run)
        x = c["scn_peak_h"] / 24
        last_day = max(last_day, float(np.nanmax(x)))
        style = dict(color=COLORS[i % len(COLORS)], marker="os^v"[i % 4], ms=4, label=label)
        ax[0, 0].plot(x, c["scn_period_h"], **style)
        ax[0, 1].plot(x, c["scn_amplitude"], **style)
        ax[1, 0].plot(x, c["liver_amplitude"], **style)
        lag = c["lag_liver_minus_scn_h"].copy()
        lag[lag > 20] = np.nan  # pairing failed: no fixed phase relation
        ax[1, 1].plot(x, lag, **style)
    titles = ["SCN period per cycle (h)", "SCN amplitude per cycle",
              "Liver amplitude per cycle", "Liver lag behind SCN (h)"]
    for a, title in zip(ax.flat, titles):
        a.set_title(title, loc="left", fontsize=11)
        a.grid(alpha=0.3)
        a.spines[["top", "right"]].set_visible(False)
        a.set_xlabel("day of the SCN peak")
        for k in range(1, int(last_day // 7) + 1):
            a.axvline(7 * k, color="#444", lw=0.8)
    ax[0, 0].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", nargs=2, action="append", metavar=("DIR", "LABEL"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    runs = [(Path(d), label) for d, label in args.run]
    args.output.mkdir(parents=True, exist_ok=True)
    timeline(runs, args.output / "timeline.png")
    cycle_panels(runs, args.output / "cycles.png")
    with (args.output / "weekly.csv").open("w", newline="", encoding="utf-8") as stream:
        rows = [{"run": label, **row} for run, label in runs for row in weekly(read_cycles(run))]
        fields = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(stream, fieldnames=fields, restval="")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.3f}" if isinstance(v, float) else v for k, v in row.items()})
    print(f"Saved timeline.png, cycles.png, weekly.csv to {args.output}")


if __name__ == "__main__":
    main()
