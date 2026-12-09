#!/usr/bin/env python3
"""Extend the paper's weak/strong-dependence simulations."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import signal
import time

import numpy as np

from adafdr_rescue import benjamini_hochberg
from authors_v017_adapter import (
    _authors_method,
    apply_plus_one_to_authors_shape,
    apply_released_v017_rescaler,
    apply_theorem_to_authors_shape,
    fit_authors_v017_fast_shapes,
)
from run_archived_simulations import add_row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("dependence", choices=["weak", "strong"])
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--replicates", type=int, default=200)
    parser.add_argument("--first-seed", type=int, default=10)
    parser.add_argument("--level", type=float, default=0.1)
    parser.add_argument("--c0", type=float, default=0.01)
    parser.add_argument("--split-seed", type=int, default=0)
    parser.add_argument("--fit-timeout-seconds", type=float, default=30.0)
    args = parser.parse_args()

    _authors_method()
    from adafdr.data_loader import load_data_sd, load_data_wd

    if args.dependence == "weak":
        generator = load_data_wd
        n_tests = 20_000
    else:
        generator = load_data_sd
        n_tests = 50_000

    rows = []
    for offset in range(args.replicates):
        simulation_seed = args.first_seed + offset
        p, x, truth = generator(n_sample=n_tests, random_state=simulation_seed)

        def timeout_handler(signum, frame):
            del signum, frame
            raise TimeoutError("v0.1.7 shape fit exceeded time limit")

        previous_handler = signal.signal(signal.SIGALRM, timeout_handler)
        signal.setitimer(signal.ITIMER_REAL, args.fit_timeout_seconds)
        start = time.perf_counter()
        try:
            fit = fit_authors_v017_fast_shapes(
                p, x, level=args.level, random_state=args.split_seed
            )
        except TimeoutError:
            rows.append(
                {
                    "dataset": f"generated_seed_{simulation_seed}",
                    "method": "__fit__",
                    "level": args.level,
                    "split_seed": args.split_seed,
                    "n_tests": n_tests,
                    "n_alternatives": int(np.count_nonzero(truth)),
                    "elapsed_seconds": args.fit_timeout_seconds,
                    "status": "timeout",
                    "discoveries": "",
                    "true_discoveries": "",
                    "false_discoveries": "",
                    "fdp": "",
                    "power": "",
                    "any_rejection": "",
                }
            )
            print(f"timed out seed {simulation_seed}", flush=True)
            continue
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous_handler)
        fit_seconds = time.perf_counter() - start
        dataset = f"generated_seed_{simulation_seed}"

        released = apply_released_v017_rescaler(p, fit, args.level)
        add_row(
            rows,
            dataset=dataset,
            method="released_v0.1.7_fast",
            decision=released.reject,
            truth=truth,
            level=args.level,
            split_seed=args.split_seed,
            elapsed_seconds=fit_seconds,
        )
        rescued = apply_plus_one_to_authors_shape(p, fit, args.level)
        add_row(
            rows,
            dataset=dataset,
            method="authors_shape_plus_one_alpha_over_2",
            decision=rescued.reject,
            truth=truth,
            level=args.level,
            split_seed=args.split_seed,
            elapsed_seconds=fit_seconds,
        )
        theorem = apply_theorem_to_authors_shape(p, fit, args.level, c0=args.c0)
        add_row(
            rows,
            dataset=dataset,
            method=f"authors_shape_theorem_c0={args.c0:g}",
            decision=theorem.reject,
            truth=truth,
            level=args.level,
            split_seed=args.split_seed,
            elapsed_seconds=fit_seconds,
        )
        add_row(
            rows,
            dataset=dataset,
            method="BH",
            decision=benjamini_hochberg(p, args.level),
            truth=truth,
            level=args.level,
            split_seed=args.split_seed,
            elapsed_seconds=0.0,
        )
        if (offset + 1) % 20 == 0 or offset == 0:
            print(f"finished {offset + 1}/{args.replicates}", flush=True)

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
