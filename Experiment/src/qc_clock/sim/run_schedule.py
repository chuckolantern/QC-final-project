"""Run a day-by-day schedule (from the HTML editor) through Qiskit Aer.

  python -m qc_clock.sim.run_schedule --config configs/baseline.toml \
      --schedule schedules/jetlag_delay6.json --output outputs/jetlag_001

Model parameters, initial state, max_step_h and output_step_h come from the
TOML config; the duration comes from the schedule (24 h per day), so the
config's duration_h is ignored. Outputs are the same files as qc_clock.sim.run_baseline
plus drives.csv (the drive used in every step) and a copy of the schedule.
"""

import argparse
import csv
import json
from pathlib import Path
import shutil
from .run_baseline import write_run
from ..config import load_config
from ..physics.schedule import build_schedule_circuit, load_schedule
from .simulator import run_density_circuit


def main():
    parser = argparse.ArgumentParser(description="Run a drive schedule through Qiskit Aer")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--schedule", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True,
                        help="New run directory; existing directories are never overwritten")
    args = parser.parse_args()
    config = load_config(args.config)
    schedule = load_schedule(args.schedule)
    if args.output.exists():
        parser.error(f"Output already exists: {args.output}")
    circuit, times, steps, mids, drives = build_schedule_circuit(config, schedule)
    result = run_density_circuit(circuit, times, steps, config.simulation.seed)
    write_run(args.output, args.config, config, result,
              "second-order Strang splitting; local R(theta, phi) gates with drives at step midpoints"
              + ("; dissipation channels after each step" if schedule.dissipation.active else ""),
              extra_arrays={"step_mid_h": mids, "drives": drives},
              extra_metadata={"schedule_name": schedule.name, "schedule_days": len(schedule.days),
                              "dissipation": vars(schedule.dissipation),
                              "source_schedule": str(args.schedule.resolve())})
    shutil.copy(args.schedule, args.output / "schedule.json")
    with (args.output / "drives.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["step_mid_h", "b_scn_per_h", "b_liver_per_h"])
        writer.writerows([[m, *b] for m, b in zip(mids, drives)])


if __name__ == "__main__":
    main()
