#!/usr/bin/env python3
"""Global-null calibration experiment for released and rescued AdaFDR rules."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import signal

import numpy as np

from adafdr_rescue import benjamini_hochberg
from authors_v017_adapter import (
    apply_plus_one_to_authors_shape,
    apply_released_v017_rescaler,
    apply_theorem_to_authors_shape,
    fit_authors_v017_fast_shapes,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--replicates", type=int, default=200)
    parser.add_argument("--n-tests", type=int, default=2_000)
    parser.add_argument("--level", type=float, default=0.1)
    parser.add_argument("--c0", type=float, default=0.01)
    parser.add_argument("--first-seed", type=int, default=0)
    parser.add_argument("--split-seed", type=int, default=0)
    parser.add_argument(
        "--timeout-seconds",
        type=float,
        default=20.0,
        help="guard against nonterminating v0.1.7 shape fits",
    )
    args = parser.parse_args()

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        fieldnames = [
            "simulation_seed",
            "method",
            "level",
            "n_tests",
            "discoveries",
            "fdp",
            "status",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for offset in range(args.replicates):
            simulation_seed = args.first_seed + offset
            rng = np.random.default_rng(simulation_seed)
            p = rng.uniform(size=args.n_tests)
            x = rng.uniform(size=(args.n_tests, 1))

            def timeout_handler(signum, frame):
                del signum, frame
                raise TimeoutError("v0.1.7 shape fit exceeded time limit")

            previous_handler = signal.signal(signal.SIGALRM, timeout_handler)
            signal.setitimer(signal.ITIMER_REAL, args.timeout_seconds)
            try:
                fit = fit_authors_v017_fast_shapes(
                    p, x, level=args.level, random_state=args.split_seed
                )
            except TimeoutError:
                writer.writerow(
                    {
                        "simulation_seed": simulation_seed,
                        "method": "__fit__",
                        "level": args.level,
                        "n_tests": args.n_tests,
                        "discoveries": "",
                        "fdp": "",
                        "status": "timeout",
                    }
                )
                handle.flush()
                print(f"timed out seed {simulation_seed}", flush=True)
                continue
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
                signal.signal(signal.SIGALRM, previous_handler)

            decisions = {
                "released_v0.1.7_fast": apply_released_v017_rescaler(
                    p, fit, args.level
                ).reject,
                "authors_shape_plus_one_alpha_over_2": apply_plus_one_to_authors_shape(
                    p, fit, args.level
                ).reject,
                f"authors_shape_theorem_c0={args.c0:g}": apply_theorem_to_authors_shape(
                    p, fit, args.level, c0=args.c0
                ).reject,
                "BH": benjamini_hochberg(p, args.level),
            }
            for method, decision in decisions.items():
                discoveries = int(np.count_nonzero(decision))
                writer.writerow(
                    {
                        "simulation_seed": simulation_seed,
                        "method": method,
                        "level": args.level,
                        "n_tests": args.n_tests,
                        "discoveries": discoveries,
                        # Under the global null FDP is exactly this indicator.
                        "fdp": int(discoveries > 0),
                        "status": "ok",
                    }
                )
            handle.flush()
            if (offset + 1) % 20 == 0 or offset == 0:
                print(f"finished {offset + 1}/{args.replicates}", flush=True)


if __name__ == "__main__":
    main()
