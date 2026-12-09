#!/usr/bin/env python3
"""Compare AdaFDR 0.1.7 full and fast learners under identical test rules."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import signal
import time
from typing import Optional

import numpy as np

from authors_v017_adapter import (
    _authors_method,
    apply_plus_one_to_authors_shape,
    apply_released_v017_rescaler,
    apply_theorem_to_authors_shape,
    fit_authors_v017_fast_shapes,
    fit_authors_v017_full_shapes,
)


def metrics(decision: np.ndarray, truth: np.ndarray) -> dict:
    discoveries = int(np.count_nonzero(decision))
    alternatives = truth.astype(bool)
    true_discoveries = int(np.count_nonzero(decision & alternatives))
    return {
        "discoveries": discoveries,
        "fdp": (discoveries - true_discoveries) / max(discoveries, 1),
        "power": (
            true_discoveries / int(np.count_nonzero(alternatives))
            if np.any(alternatives)
            else ""
        ),
    }


def jaccard(first: np.ndarray, second: np.ndarray) -> float:
    union = int(np.count_nonzero(first | second))
    return (
        int(np.count_nonzero(first & second)) / union
        if union
        else 1.0
    )


def log_shape_rms(first: np.ndarray, second: np.ndarray) -> float:
    first_log = np.log(first)
    second_log = np.log(second)
    first_log -= np.mean(first_log)
    second_log -= np.mean(second_log)
    return float(np.sqrt(np.mean((first_log - second_log) ** 2)))


def load_files(
    folder: Path,
    limit: Optional[int],
    filename_prefix: Optional[str],
) -> list:
    prefix = "data_" if filename_prefix is None else filename_prefix
    paths = sorted(path for path in folder.iterdir() if path.name.startswith(prefix))
    return paths if limit is None else paths[:limit]


def load_dataset(path: Path) -> tuple:
    data = np.loadtxt(path, delimiter=",")
    return data[:, 0], data[:, 2:], data[:, 1].astype(bool)


def fit_with_timeout(function, timeout_seconds: float, *args, **kwargs):
    def timeout_handler(signum, frame):
        del signum, frame
        raise TimeoutError("AdaFDR shape fit exceeded time limit")

    previous_handler = signal.signal(signal.SIGALRM, timeout_handler)
    signal.setitimer(signal.ITIMER_REAL, timeout_seconds)
    start = time.perf_counter()
    try:
        result = function(*args, **kwargs)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous_handler)
    return result, time.perf_counter() - start


def decisions_for_fit(p: np.ndarray, fit, level: float, c0_values: list) -> dict:
    decisions = {
        "released_v0.1.7": apply_released_v017_rescaler(p, fit, level).reject,
        "plus_one_alpha_over_2": apply_plus_one_to_authors_shape(
            p, fit, level
        ).reject,
    }
    for c0 in c0_values:
        decisions[f"theorem_c0={c0:g}"] = apply_theorem_to_authors_shape(
            p, fit, level, c0=c0
        ).reject
    return decisions


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_folder", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--filename-prefix")
    parser.add_argument("--level", type=float, default=0.1)
    parser.add_argument("--c0", type=float, nargs="+", default=[0.001, 0.005, 0.01])
    parser.add_argument("--split-seed", type=int, default=0)
    parser.add_argument("--n-itr", type=int, default=1500)
    parser.add_argument("--fast-timeout-seconds", type=float, default=30.0)
    parser.add_argument("--full-timeout-seconds", type=float, default=900.0)
    parser.add_argument(
        "--verify-direct",
        action="store_true",
        help="rerun the first dataset through adafdr_test and assert equivalence",
    )
    args = parser.parse_args()

    fieldnames = [
        "dataset",
        "method",
        "level",
        "n_tests",
        "n_alternatives",
        "n_itr",
        "split_seed",
        "fast_fit_seconds",
        "full_fit_seconds",
        "status",
        "fold_1_log_shape_rms",
        "fold_2_log_shape_rms",
        "fast_discoveries",
        "full_discoveries",
        "delta_discoveries",
        "fast_fdp",
        "full_fdp",
        "fast_power",
        "full_power",
        "decision_jaccard",
    ]
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for path in load_files(
            args.input_folder,
            args.limit,
            args.filename_prefix,
        ):
            p, x, truth = load_dataset(path)
            n_alternatives = int(np.count_nonzero(truth))
            fast_seconds = ""
            full_seconds = ""
            fit_stage = "fast"
            try:
                fast_fit, fast_seconds = fit_with_timeout(
                    fit_authors_v017_fast_shapes,
                    args.fast_timeout_seconds,
                    p,
                    x,
                    level=args.level,
                    random_state=args.split_seed,
                )
                fit_stage = "full"
                full_fit, full_seconds = fit_with_timeout(
                    fit_authors_v017_full_shapes,
                    args.full_timeout_seconds,
                    p,
                    x,
                    level=args.level,
                    random_state=args.split_seed,
                    n_itr=args.n_itr,
                )
            except TimeoutError:
                writer.writerow(
                    {
                        "dataset": path.name,
                        "method": "__fit__",
                        "level": args.level,
                        "n_tests": p.size,
                        "n_alternatives": n_alternatives,
                        "n_itr": args.n_itr,
                        "split_seed": args.split_seed,
                        "fast_fit_seconds": fast_seconds,
                        "full_fit_seconds": full_seconds,
                        "status": f"{fit_stage}_timeout",
                    }
                )
                handle.flush()
                print(f"timed out {path.name}", flush=True)
                continue

            shape_rms = [
                log_shape_rms(fast_shape, full_shape)
                for fast_shape, full_shape in zip(
                    fast_fit.shapes, full_fit.shapes
                )
            ]
            fast_decisions = decisions_for_fit(
                p, fast_fit, args.level, args.c0
            )
            full_decisions = decisions_for_fit(
                p, full_fit, args.level, args.c0
            )
            if args.verify_direct:
                method_module = _authors_method(torch_compat=True)
                direct = method_module.adafdr_test(
                    p,
                    x,
                    alpha=args.level,
                    n_itr=args.n_itr,
                    random_state=args.split_seed,
                    single_core=True,
                    fast_mode=False,
                )
                adapter_released = apply_released_v017_rescaler(
                    p, full_fit, args.level
                )
                if not np.array_equal(direct["fold_idx"], full_fit.fold):
                    raise AssertionError("adapter and direct fold assignments differ")
                if not np.array_equal(
                    direct["decision"], adapter_released.reject
                ):
                    raise AssertionError("adapter and direct decisions differ")
                if not np.allclose(
                    direct["threshold"],
                    adapter_released.thresholds,
                    rtol=1e-8,
                    atol=1e-12,
                ):
                    raise AssertionError("adapter and direct thresholds differ")
                print(f"verified direct equivalence for {path.name}", flush=True)
                args.verify_direct = False
            for method in fast_decisions:
                fast_metrics = metrics(fast_decisions[method], truth)
                full_metrics = metrics(full_decisions[method], truth)
                writer.writerow(
                    {
                        "dataset": path.name,
                        "method": method,
                        "level": args.level,
                        "n_tests": p.size,
                        "n_alternatives": n_alternatives,
                        "n_itr": args.n_itr,
                        "split_seed": args.split_seed,
                        "fast_fit_seconds": fast_seconds,
                        "full_fit_seconds": full_seconds,
                        "status": "ok",
                        "fold_1_log_shape_rms": shape_rms[0],
                        "fold_2_log_shape_rms": shape_rms[1],
                        "fast_discoveries": fast_metrics["discoveries"],
                        "full_discoveries": full_metrics["discoveries"],
                        "delta_discoveries": (
                            full_metrics["discoveries"]
                            - fast_metrics["discoveries"]
                        ),
                        "fast_fdp": fast_metrics["fdp"],
                        "full_fdp": full_metrics["fdp"],
                        "fast_power": fast_metrics["power"],
                        "full_power": full_metrics["power"],
                        "decision_jaccard": jaccard(
                            fast_decisions[method], full_decisions[method]
                        ),
                    }
                )
            handle.flush()
            print(
                f"finished {path.name}: fast={fast_seconds:.1f}s, "
                f"full={full_seconds:.1f}s",
                flush=True,
            )


if __name__ == "__main__":
    main()
