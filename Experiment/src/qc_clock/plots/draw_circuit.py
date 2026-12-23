"""Draw the circuits the simulator actually builds.

Uses the same preparation() and append_step() as simulator.py, so the
pictures cannot drift away from the code. Outputs (PNG + TXT):

  1_one_step_symbolic   one Strang step with symbolic angles (dt as a parameter)
  2_one_step_numeric    one step with the config's numbers (dt = max_step_h)
  3_first_steps         preparation + first 3 steps + snapshot markers
  4_transpiled_step     one step rewritten in IBM hardware gates (rz, sx, ecr)
  summary.txt           size of the full simulation circuit
"""

import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import Parameter
from ..config import load_config
from ..physics.model import append_step, preparation
from ..sim.simulator import build_circuit


def labelled() -> QuantumCircuit:
    return QuantumCircuit(2)  # qubit 0 = SCN, qubit 1 = liver


def save(circuit: QuantumCircuit, out: Path, name: str, title: str, fold: int = -1):
    text = circuit.draw("text", fold=fold if fold > 0 else 200)
    (out / f"{name}.txt").write_text(str(text), encoding="utf-8")
    fig = circuit.draw("mpl", fold=fold, style={"name": "iqp"})
    fig.suptitle(title, fontsize=13, y=1.02)
    fig.savefig(out / f"{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("outputs/circuits"))
    args = parser.parse_args()
    config = load_config(args.config)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    dt_value = config.simulation.max_step_h

    # 1. symbolic step: angles shown as formulas of dt
    dt = Parameter("δt")
    step = labelled()
    append_step(step, config.model, dt)
    save(step, out, "1_one_step_symbolic",
         "One Strang step: RY(half) → RXX → RZZ → RY(half)   [q0 = SCN, q1 = liver]")

    # 2. numeric step with the configured dt
    numeric = labelled()
    append_step(numeric, config.model, dt_value)
    save(numeric, out, "2_one_step_numeric", f"One step with numbers (δt = {dt_value} h)")

    # 3. preparation + first steps, barriers to separate the steps visually
    first = labelled()
    first.compose(preparation(config.initial), inplace=True)
    first.save_density_matrix(label="rho_0")
    for _ in range(3):
        first.barrier()
        append_step(first, config.model, dt_value)
    first.save_density_matrix(label="rho_snapshot")
    save(first, out, "3_first_steps",
         "Initial-state preparation + first 3 Trotter steps (barriers only for display)", fold=30)

    # 4. what an IBM device would run: basis gates rz, sx, x, ecr
    hardware = transpile(numeric, basis_gates=["rz", "sx", "x", "ecr"],
                         optimization_level=1, seed_transpiler=config.simulation.seed)
    save(hardware, out, "4_transpiled_step",
         "Same step in IBM native gates (rz, sx, ecr): this is what a QPU executes", fold=25)

    # 5. size of the real simulation circuit
    full, times, steps = build_circuit(config)
    ops = dict(full.count_ops())
    ecr_per_step = hardware.count_ops().get("ecr", 0)
    summary = "\n".join([
        f"config: {args.config}",
        f"simulated time: {config.simulation.duration_h} h, max step {dt_value} h",
        f"Trotter steps: {steps}, density-matrix snapshots: {len(times)}",
        f"full circuit depth: {full.depth()}",
        f"full circuit gate counts: {ops}",
        f"one step in IBM native gates: depth {hardware.depth()}, ops {dict(hardware.count_ops())}",
        f"full circuit in IBM native gates: about {ecr_per_step * steps} two-qubit ECR gates "
        f"({ecr_per_step} per step x {steps} steps; save_density_matrix exists only in the simulator)",
    ])
    (out / "summary.txt").write_text(summary + "\n", encoding="utf-8")
    print(step.draw("text"))
    print()
    print(summary)
    print(f"\nSaved figures to {out.resolve()}")


if __name__ == "__main__":
    main()
