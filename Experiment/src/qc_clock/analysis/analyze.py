"""Per-cycle rhythm analysis (report Section 2.7).

  python -m qc_clock.analysis.analyze --input outputs/lindblad_jetlag_delay6 \
      --control outputs/lindblad_normal_7days

Signal: s_i(t) = <Z_i>. For each qubit:
  peaks      local maxima with prominence >= MIN_PROMINENCE and at least
             MIN_GAP_H apart, refined by a parabola through 3 samples;
  period_n   t_{n+1} - t_n;
  amplitude  half of (max - min) of s_i between peaks n and n+1.
Between the two qubits: d_n = t_liver - t_SCN, using the first liver peak
at or after each SCN peak (positive = liver later).
Against a paired control: dt_n = t_control,n - t_run,n (positive = earlier).
A peak whose prominence is below the threshold is not counted: its phase is
undetermined. Writes analysis/cycles.csv and analysis/cycles.png.
"""

import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks

MIN_PROMINENCE = 0.1
MIN_GAP_H = 12.0
NAMES = ("SCN", "liver")


def peak_times(t: np.ndarray, s: np.ndarray) -> np.ndarray:
    dt = t[1] - t[0]
    index, _ = find_peaks(s, prominence=MIN_PROMINENCE, distance=max(1, round(MIN_GAP_H / dt)))
    times = []
    for i in index:
        if 0 < i < len(s) - 1:
            a, b, c = s[i - 1], s[i], s[i + 1]
            denom = a - 2 * b + c
            shift = 0.5 * (a - c) / denom if denom != 0 else 0.0
            times.append(t[i] + shift * dt)
    return np.array(times)


def cycles(t: np.ndarray, s: np.ndarray):
    peaks = peak_times(t, s)
    rows = []
    for n in range(len(peaks)):
        period = amplitude = np.nan
        if n + 1 < len(peaks):
            period = peaks[n + 1] - peaks[n]
            window = (t >= peaks[n]) & (t <= peaks[n + 1])
            amplitude = 0.5 * (s[window].max() - s[window].min())
        rows.append((peaks[n], period, amplitude))
    return rows


def lags(scn_peaks: np.ndarray, liver_peaks: np.ndarray) -> np.ndarray:
    out = []
    for p in scn_peaks:
        later = liver_peaks[liver_peaks >= p]
        out.append(later[0] - p if len(later) else np.nan)
    return np.array(out)


def analyze(run: Path):
    data = np.load(run / "states.npz")
    t, bloch = data["times_h"], data["bloch"]
    return t, {name: cycles(t, bloch[:, q, 2]) for q, name in enumerate(NAMES)}


def table(run: Path, control: Path | None):
    _, result = analyze(run)
    ref = analyze(control)[1] if control else None
    scn = np.array([r[0] for r in result["SCN"]])
    liver = np.array([r[0] for r in result["liver"]])
    d = lags(scn, liver)
    header = ["cycle", "scn_peak_h", "scn_period_h", "scn_amplitude",
              "liver_peak_h", "liver_period_h", "liver_amplitude", "lag_liver_minus_scn_h"]
    if ref:
        header += ["scn_shift_vs_control_h", "liver_shift_vs_control_h"]
    rows = []
    for n in range(max(len(result["SCN"]), len(result["liver"]))):
        def pick(name, k):
            return result[name][n][k] if n < len(result[name]) else np.nan
        row = [n + 1, pick("SCN", 0), pick("SCN", 1), pick("SCN", 2),
               pick("liver", 0), pick("liver", 1), pick("liver", 2), d[n] if n < len(d) else np.nan]
        if ref:
            for name, k in (("SCN", 1), ("liver", 4)):
                row.append(ref[name][n][0] - row[k] if n < len(ref[name]) else np.nan)
        rows.append(row)
    return header, rows


def plot(header, rows, path: Path, title: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {h: np.array([r[i] for r in rows], dtype=float) for i, h in enumerate(header)}
    panels = [("period (h)", "scn_period_h", "liver_period_h"),
              ("amplitude", "scn_amplitude", "liver_amplitude"),
              ("liver lag behind SCN (h)", "lag_liver_minus_scn_h", None)]
    if "scn_shift_vs_control_h" in col:
        panels.append(("shift vs control (h, + = earlier)", "scn_shift_vs_control_h", "liver_shift_vs_control_h"))
    fig, axes = plt.subplots(len(panels), 1, figsize=(7, 2.3 * len(panels)), sharex=True)
    for ax, (label, a, b) in zip(axes, panels):
        ax.plot(col["cycle"], col[a], "o-", color="#2563eb", label="SCN" if b else None)
        if b:
            ax.plot(col["cycle"], col[b], "s-", color="#e8762b", label="liver")
        ax.set_ylabel(label)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.3)
    axes[0].axhline(24, color="#999", lw=0.8, ls=":")
    axes[0].legend(frameon=False)
    axes[-1].set_xlabel("cycle n")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Per-cycle period, amplitude and phase analysis")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--control", type=Path, help="Paired control run for phase shifts")
    args = parser.parse_args()
    header, rows = table(args.input, args.control)
    out = args.input / "analysis"
    out.mkdir(exist_ok=True)
    with (out / "cycles.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows([[f"{v:.3f}" if isinstance(v, float) else v for v in r] for r in rows])
    title = args.input.name + (f" vs {args.control.name}" if args.control else "")
    plot(header, rows, out / "cycles.png", title)
    print(f"Saved {len(rows)} cycles to {out / 'cycles.csv'} and cycles.png")


if __name__ == "__main__":
    main()
