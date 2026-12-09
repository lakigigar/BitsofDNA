"""Repeat the review's two global-null checks with constant threshold shapes."""

import argparse

import numpy as np

from authors_v017_adapter import _authors_method
from summarize_global_null import wilson


def printed_algorithm_rejects(p, level):
    # At a constant shape of one, discoveries enter at p and mirrors at 1-p.
    # The global-null p-values are continuous, so the event times do not tie.
    n = len(p)
    order = np.argsort(np.concatenate([p, 1 - p]))
    discoveries = np.cumsum(order < n)
    mirrors = np.arange(1, 2 * n + 1) - discoveries
    return np.any((discoveries > 0) & (mirrors <= level * discoveries))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rule", choices=("algorithm1", "released"))
    parser.add_argument("--replicates", type=int)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    level = 0.1
    if args.rule == "algorithm1":
        fold_size, default_replicates = 500, 20_000

        def rejects(p):
            return printed_algorithm_rejects(p, level)
    else:
        fold_size, default_replicates = 10_000, 5_000
        shape = np.ones(fold_size)
        rescale = _authors_method().rescale_mirror

        def rejects(p):
            return p.min() < rescale(shape, p, level, n_full=fold_size)

    replicates = default_replicates if args.replicates is None else args.replicates
    if replicates <= 0:
        parser.error("--replicates must be positive")
    rng = np.random.default_rng(args.seed)
    fold_hits = 0
    union_hits = 0
    for _ in range(replicates):
        first = rejects(rng.random(fold_size))
        second = rejects(rng.random(fold_size))
        fold_hits += int(first) + int(second)
        union_hits += int(first or second)
    low, high = wilson(union_hits, replicates)
    print(f"{args.rule}: {replicates} replicates of two {fold_size}-test folds")
    print(f"Per-fold FDR: {fold_hits / (2 * replicates):.4f}")
    print(f"Union FDR: {union_hits / replicates:.4f} (95% Wilson CI {low:.4f}–{high:.4f})")


if __name__ == "__main__":
    main()
