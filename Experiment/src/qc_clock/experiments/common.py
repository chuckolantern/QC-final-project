"""Shared experiment bookkeeping: one folder per experiment, one subfolder per run.

Layout of <root>/<ID>_<slug>/:
  manifest.json      what was run, why, with which code and inputs (for reproduction)
  configs/<run>.toml exact configuration of every run (usable with qc_clock.cli)
  runs/<run>/        states.npz, observables.csv, metadata.json, config.toml
  metrics/           derived time series (CSV)
  figures/           PNG figures
  summary.csv        one row per run (or grid point) with headline numbers
  RESULTS.md         generated description of the numbers; interpretation is left to the report
  README.md          how this experiment differs from the original baseline project (for comparison)
"""

import csv
from dataclasses import asdict
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from ..config import Config, dump_config  # noqa: E402
from ..runio import environment, save_run, sha256_file  # noqa: E402
from ..simulator import simulate  # noqa: E402
from .readme import write_readme  # noqa: E402

# Validated categorical order (blue, orange, aqua, yellow) and a one-hue blue ramp.
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600"]
INK, MUTED = "#1f2933", "#6b7280"
BLUES = LinearSegmentedColormap.from_list(
    "blues", ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])
plt.rcParams.update({
    "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.grid": True, "grid.color": "#e5e7eb", "grid.linewidth": 0.6, "lines.linewidth": 1.6,
    "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight",
})


class Experiment:
    def __init__(self, root: Path, exp_id: str, slug: str, title: str, question: str):
        self.dir = Path(root) / f"{exp_id}_{slug}"
        if self.dir.exists():
            raise SystemExit(f"{self.dir} already exists; choose a new --root or remove it first.")
        for sub in ("configs", "runs", "metrics", "figures"):
            (self.dir / sub).mkdir(parents=True)
        self.manifest = {
            "experiment": exp_id, "title": title, "question": question,
            "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "command": " ".join(sys.argv),
            "reproduce": f"python -m qc_clock.experiments {exp_id} --root <new-folder>",
            **environment(), "inputs": [], "analysis_parameters": {}, "runs": [],
        }

    def run(self, name: str, config: Config, note: str = ""):
        (self.dir / "configs" / f"{name}.toml").write_text(dump_config(config), encoding="utf-8")
        result = simulate(config)
        run_dir = self.dir / "runs" / name
        save_run(result, config, run_dir, f"configs/{name}.toml")
        self.manifest["runs"].append({
            "name": name, "note": note, "config_file": f"configs/{name}.toml",
            "config": asdict(config), "states_sha256": sha256_file(run_dir / "states.npz"),
            "integration_steps": result.integration_steps,
        })
        print(f"  {self.dir.name}/{name}: {result.integration_steps} steps", flush=True)
        return result

    def add_input(self, path: Path, role: str):
        self.manifest["inputs"].append({"path": str(path), "role": role, "sha256": sha256_file(path)})

    def write_csv(self, relative: str, header: list[str], rows) -> None:
        with (self.dir / relative).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(header)
            writer.writerows(rows)

    def save_figure(self, fig, name: str) -> None:
        fig.savefig(self.dir / "figures" / name)
        plt.close(fig)

    def finish(self, results_md: str, parameters: dict) -> None:
        self.manifest["analysis_parameters"] = parameters
        (self.dir / "manifest.json").write_text(json.dumps(self.manifest, indent=2, ensure_ascii=False),
                                                encoding="utf-8")
        header = (f"# {self.manifest['experiment']}: {self.manifest['title']}\n\n"
                  f"**Question.** {self.manifest['question']}\n\n"
                  f"Generated {self.manifest['created_utc']} by `{self.manifest['command']}`. "
                  "Every run's exact settings are in `configs/` and `manifest.json`.\n\n")
        (self.dir / "RESULTS.md").write_text(header + results_md, encoding="utf-8")
        write_readme(self.dir)
