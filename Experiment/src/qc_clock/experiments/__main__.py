"""Run experiments: python -m qc_clock.experiments [E1 E5 E2 E6 E7 E3 E4 | all] --root outputs/experiments"""

import argparse
from pathlib import Path
import time
from . import readme
from . import e1_coupling, e2_scan, e3_phase_offset, e4_trotter, e5_entanglement, e6_meanfield, e7_dissipation

ORDER = {"E1": e1_coupling, "E5": e5_entanglement, "E2": e2_scan, "E6": e6_meanfield, "E7": e7_dissipation,
         "E3": e3_phase_offset, "E4": e4_trotter}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiments", nargs="+", choices=[*ORDER, "all"])
    parser.add_argument("--root", type=Path, default=Path("outputs/experiments"))
    args = parser.parse_args()
    chosen = list(ORDER) if "all" in args.experiments else args.experiments
    for exp_id in chosen:
        start = time.perf_counter()
        print(f"{exp_id} ...", flush=True)
        folder = ORDER[exp_id].main(args.root)
        print(f"{exp_id} done in {time.perf_counter() - start:.0f} s -> {folder}", flush=True)
    readme.main([str(args.root)])  # index README.md over every experiment in --root


if __name__ == "__main__":
    main()
