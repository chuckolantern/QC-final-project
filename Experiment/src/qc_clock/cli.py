"""Reproducible run output: config, versions, CSV and complete density matrices."""

import argparse
from pathlib import Path
import sys
from .config import load_config
from .runio import save_run
from .simulator import simulate


def main():
    parser = argparse.ArgumentParser(description="Qiskit two-qubit circadian model (H0, optional Lindblad)")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True,
                        help="New run directory; existing directories are never overwritten")
    args = parser.parse_args()
    config = load_config(args.config)
    if args.output.exists():
        parser.error(f"Output already exists: {args.output}")
    result = simulate(config)
    save_run(result, config, args.output, str(args.config.resolve()))
    message = f"Saved {len(result.times_h)} snapshots to {args.output.resolve()}"
    encoding = sys.stdout.encoding or "utf-8"
    print(message.encode(encoding, errors="backslashreplace").decode(encoding))


if __name__ == "__main__":
    main()
