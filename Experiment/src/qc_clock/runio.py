"""Saving one simulation run and recording the software environment."""

import csv
from dataclasses import asdict
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import sys
import numpy as np
from .config import Config, dump_config

PACKAGES = ("qc-clock-model", "qiskit", "qiskit-aer", "numpy", "scipy")


def environment() -> dict:
    source = Path(__file__).resolve().parent
    return {
        "python": sys.version,
        "platform": platform.platform(),
        "versions": {name: version(name) for name in PACKAGES},
        # Hashes identify the exact model code even without Git.
        "source_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in sorted(source.rglob("*.py"))},
    }


def sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_run(result, config: Config, output: Path, source_config: str | None = None) -> None:
    """Write states.npz, observables.csv, metadata.json and config.toml into a new directory."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(output / "states.npz", times_h=result.times_h,
                        density_matrices=result.density_matrices, bloch=result.bloch)
    with (output / "observables.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["time_h", "scn_x", "scn_y", "scn_z", "liver_x", "liver_y", "liver_z",
                         "global_purity", "min_eigenvalue", "trace_error", "hermiticity_error"])
        for i, time in enumerate(result.times_h):
            writer.writerow([time, *result.bloch[i].ravel(), result.purity[i], result.min_eigenvalue[i],
                             result.trace_error[i], result.hermiticity_error[i]])
    (output / "config.toml").write_text(dump_config(config), encoding="utf-8")
    dissipative = config.dissipation.active
    metadata = {
        "config": asdict(config), "source_config": source_config,
        **environment(),
        "backend": "AerSimulator density_matrix CPU; exact expectations, no shot sampling",
        "integrator": (("first-order Lie-Trotter of H0" + (", then exact Lindblad dissipator dt" if dissipative else ""))
                       if config.simulation.trotter_order == 1 else
                       ("symmetric splitting: exact Lindblad dissipator dt/2, Strang H0 step, dissipator dt/2"
                        if dissipative else "second-order Strang splitting of H0")),
        "basis_order": "|q_liver q_scn>; SCN=Qiskit 0; liver=Qiskit 1",
        "integration_steps": result.integration_steps, "circuit_depth": result.circuit_depth,
        "max_trace_error": float(result.trace_error.max()),
        "max_hermiticity_error": float(result.hermiticity_error.max()),
        "min_eigenvalue": float(result.min_eigenvalue.min()),
    }
    (output / "metadata.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")
