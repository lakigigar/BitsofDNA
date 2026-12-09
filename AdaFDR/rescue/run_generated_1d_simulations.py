#!/usr/bin/env python3
"""Extend the authors' exact one-covariate simulation beyond ten replicates."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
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
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--replicates", type=int, default=200)
    parser.add_argument("--first-seed", type=int, default=10)
    parser.add_argument("--n-tests", type=int, default=20_000)
    parser.add_argument("--levels", type=float, nargs="+", default=[0.05, 0.1, 0.15, 0.2])
    parser.add_argument("--c0", type=float, default=0.01)
    parser.add_argument("--split-seed", type=int, default=0)
    args = parser.parse_args()

    # Loading after the adapter installs its fast-mode torch import shim ensures
    # this is the exact generator in the tagged 0.1.7 source.
    _authors_method()
    from adafdr.data_loader import load_1d_bump_slope

    rows = []
    for offset in range(args.replicates):
        simulation_seed = args.first_seed + offset
        p, x, truth, _, _ = load_1d_bump_slope(
            n_sample=args.n_tests, random_state=simulation_seed
        )
        start = time.perf_counter()
        fit = fit_authors_v017_fast_shapes(
            p, x, level=0.1, random_state=args.split_seed
        )
        fit_seconds = time.perf_counter() - start
        dataset = f"generated_seed_{simulation_seed}"

        for level in args.levels:
            start = time.perf_counter()
            released = apply_released_v017_rescaler(p, fit, level)
            add_row(
                rows,
                dataset=dataset,
                method="released_v0.1.7_fast",
                decision=released.reject,
                truth=truth,
                level=level,
                split_seed=args.split_seed,
                elapsed_seconds=fit_seconds + time.perf_counter() - start,
            )

            start = time.perf_counter()
            rescued = apply_plus_one_to_authors_shape(p, fit, level)
            add_row(
                rows,
                dataset=dataset,
                method="authors_shape_plus_one_alpha_over_2",
                decision=rescued.reject,
                truth=truth,
                level=level,
                split_seed=args.split_seed,
                elapsed_seconds=fit_seconds + time.perf_counter() - start,
            )

            start = time.perf_counter()
            theorem = apply_theorem_to_authors_shape(
                p, fit, level, c0=args.c0
            )
            add_row(
                rows,
                dataset=dataset,
                method=f"authors_shape_theorem_c0={args.c0:g}",
                decision=theorem.reject,
                truth=truth,
                level=level,
                split_seed=args.split_seed,
                elapsed_seconds=fit_seconds + time.perf_counter() - start,
            )

            start = time.perf_counter()
            bh = benjamini_hochberg(p, level)
            add_row(
                rows,
                dataset=dataset,
                method="BH",
                decision=bh,
                truth=truth,
                level=level,
                split_seed=args.split_seed,
                elapsed_seconds=time.perf_counter() - start,
            )

        if (offset + 1) % 10 == 0 or offset == 0:
            print(f"finished {offset + 1}/{args.replicates}", flush=True)

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
