#!/usr/bin/env python3
"""Reanalyze archived AdaFDR simulations with released and rescued rules."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import signal
import time

import numpy as np

from adafdr_rescue import benjamini_hochberg
from authors_v017_adapter import (
    apply_plus_one_to_authors_shape,
    apply_released_v017_rescaler,
    apply_theorem_to_authors_shape,
    fit_authors_v017_fast_shapes,
)


def metrics(decision: np.ndarray, truth: np.ndarray) -> dict:
    alternative = truth.astype(bool)
    discoveries = int(np.count_nonzero(decision))
    true_discoveries = int(np.count_nonzero(decision & alternative))
    false_discoveries = discoveries - true_discoveries
    return {
        "discoveries": discoveries,
        "true_discoveries": true_discoveries,
        "false_discoveries": false_discoveries,
        "fdp": false_discoveries / max(discoveries, 1),
        "power": true_discoveries / max(int(np.count_nonzero(alternative)), 1),
        "any_rejection": int(discoveries > 0),
    }


def add_row(
    rows: list,
    *,
    dataset: str,
    method: str,
    decision: np.ndarray,
    truth: np.ndarray,
    level: float,
    split_seed: int,
    elapsed_seconds: float,
) -> None:
    row = {
        "dataset": dataset,
        "method": method,
        "level": level,
        "split_seed": split_seed,
        "n_tests": truth.size,
        "n_alternatives": int(np.count_nonzero(truth)),
        "elapsed_seconds": elapsed_seconds,
        "status": "ok",
    }
    row.update(metrics(decision, truth))
    rows.append(row)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_folder", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--level", type=float, default=0.1)
    parser.add_argument("--split-seed", type=int, default=0)
    parser.add_argument(
        "--c0", type=float, nargs="+", default=[0.001, 0.005, 0.01]
    )
    parser.add_argument(
        "--limit", type=int, default=None, help="process only the first files"
    )
    parser.add_argument("--filename-prefix", default="data_")
    parser.add_argument(
        "--fit-timeout-seconds",
        type=float,
        default=30.0,
        help="guard against nonterminating v0.1.7 mixture fits",
    )
    args = parser.parse_args()

    files = sorted(
        (path for path in args.input_folder.iterdir() if path.name.startswith(args.filename_prefix)),
        key=lambda path: path.name,
    )
    if args.limit is not None:
        files = files[: args.limit]
    if not files:
        raise ValueError(f"no {args.filename_prefix}* files found in {args.input_folder}")

    rows = []
    for path in files:
        data = np.loadtxt(path, delimiter=",")
        p = data[:, 0]
        truth = data[:, 1].astype(bool)
        x = data[:, 2:]
        start = time.perf_counter()

        def timeout_handler(signum, frame):
            del signum, frame
            raise TimeoutError("v0.1.7 shape fit exceeded time limit")

        previous_handler = signal.signal(signal.SIGALRM, timeout_handler)
        signal.setitimer(signal.ITIMER_REAL, args.fit_timeout_seconds)
        try:
            fit = fit_authors_v017_fast_shapes(
                p, x, level=args.level, random_state=args.split_seed
            )
        except TimeoutError:
            rows.append(
                {
                    "dataset": path.name,
                    "method": "__fit__",
                    "level": args.level,
                    "split_seed": args.split_seed,
                    "n_tests": truth.size,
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
            print(f"timed out {path.name}", flush=True)
            continue
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous_handler)
        fit_seconds = time.perf_counter() - start

        start = time.perf_counter()
        released = apply_released_v017_rescaler(p, fit, args.level)
        add_row(
            rows,
            dataset=path.name,
            method="released_v0.1.7_fast",
            decision=released.reject,
            truth=truth,
            level=args.level,
            split_seed=args.split_seed,
            elapsed_seconds=fit_seconds + time.perf_counter() - start,
        )

        start = time.perf_counter()
        rescued = apply_plus_one_to_authors_shape(p, fit, args.level)
        add_row(
            rows,
            dataset=path.name,
            method="authors_shape_plus_one_alpha_over_2",
            decision=rescued.reject,
            truth=truth,
            level=args.level,
            split_seed=args.split_seed,
            elapsed_seconds=fit_seconds + time.perf_counter() - start,
        )

        for c0 in args.c0:
            start = time.perf_counter()
            theorem = apply_theorem_to_authors_shape(
                p, fit, args.level, c0=c0
            )
            add_row(
                rows,
                dataset=path.name,
                method=f"authors_shape_theorem_c0={c0:g}",
                decision=theorem.reject,
                truth=truth,
                level=args.level,
                split_seed=args.split_seed,
                elapsed_seconds=fit_seconds + time.perf_counter() - start,
            )

        start = time.perf_counter()
        bh = benjamini_hochberg(p, args.level)
        add_row(
            rows,
            dataset=path.name,
            method="BH",
            decision=bh,
            truth=truth,
            level=args.level,
            split_seed=args.split_seed,
            elapsed_seconds=time.perf_counter() - start,
        )
        print(f"finished {path.name}", flush=True)

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
