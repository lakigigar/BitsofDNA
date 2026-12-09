"""Null-alternative dependence breaks Theorem 1 of Zhang, Xia & Zou (2019).

Loci carry one null (z0 ~ N(0,1)) and one alternative (z1 = mu + rho*z0 + sqrt(1-rho^2)*e)
sharing a categorical covariate (the locus).  Null p-values are iid Unif(0,1) given the
covariates, as Theorem 1 assumes.  The threshold shape is learned by the released AdaFDR
0.1.7 fast mode with covariate_type=[True] (its categorical reordering by training pi1/pi0),
then calibrated by the released hybrid rescaler and by Rescue (Eq. 7 with cap).
Released ML_slope loops forever when the EM weights sum to zero; that case is guarded.

Usage: python3 run_dependence_counterexample.py [m_pairs] [replicates] [m_singletons]
"""
import argparse
import time

import numpy as np
from scipy.stats import norm

from authors_v017_adapter import (
    _authors_method,
    apply_released_v017_rescaler,
    apply_theorem_to_authors_shape,
    fit_authors_v017_fast_shapes,
)

def make(m_pair, m_lone, mu, rho, rng):
    z0 = rng.standard_normal(m_pair)
    z1 = mu + rho*z0 + np.sqrt(1-rho**2)*rng.standard_normal(m_pair)
    zl = rng.standard_normal(m_lone)
    p = norm.sf(np.concatenate([z0, z1, zl]))
    loc = np.concatenate([np.arange(m_pair), np.arange(m_pair), m_pair+np.arange(m_lone)]).astype(float)
    null = np.concatenate([np.ones(m_pair,bool), np.zeros(m_pair,bool), np.ones(m_lone,bool)])
    return p, loc, null


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", type=int, nargs="?", default=2500)
    parser.add_argument("replicates", type=int, nargs="?", default=5)
    parser.add_argument("singletons", type=int, nargs="?")
    args = parser.parse_args()
    pairs = args.pairs
    singletons = pairs if args.singletons is None else args.singletons
    if pairs < 1 or args.replicates < 1 or singletons < 0:
        parser.error("pairs and replicates must be positive; singletons must be nonnegative")

    method = _authors_method()
    original_slope = method.ML_slope
    guarded_calls = 0

    def guarded_slope(x, v=None, c=0.005):
        nonlocal guarded_calls
        # The released EM initializer can loop if its weights sum to zero.
        if v is not None and not np.sum(v) > 0:
            guarded_calls += 1
            return np.zeros(x.shape[1])
        return original_slope(x, v, c)

    method.ML_slope = guarded_slope
    rng = np.random.default_rng(11)
    try:
        for rho in (0.0, 0.5, 0.9):
            start = time.time()
            releases, rescues = [], []
            guarded_calls = 0
            for seed in range(args.replicates):
                p, locus, null = make(pairs, singletons, 2.0, rho, rng)
                fit = fit_authors_v017_fast_shapes(
                    p, locus, level=0.1, covariate_type=[True], random_state=seed
                )
                released = apply_released_v017_rescaler(p, fit, 0.1).reject
                rescue = apply_theorem_to_authors_shape(p, fit, 0.1, c0=0.01).reject
                releases.append((np.count_nonzero(released & null) / max(released.sum(), 1), released.sum()))
                rescues.append((np.count_nonzero(rescue & null) / max(rescue.sum(), 1), rescue.sum()))
            release_fdr, release_count = np.mean(releases, axis=0)
            rescue_fdr, rescue_count = np.mean(rescues, axis=0)
            std = np.std(np.asarray(releases)[:, 0], ddof=1) if args.replicates > 1 else float("nan")
            se = std / np.sqrt(args.replicates)
            print(
                f"rho={rho:.1f} N={2 * pairs + singletons} pairs={pairs} singletons={singletons} "
                f"reps={args.replicates} released_FDR={release_fdr:.4f} SE={se:.4f} "
                f"released_R={release_count:.1f} Rescue_FDR={rescue_fdr:.4f} "
                f"Rescue_R={rescue_count:.1f} guarded_calls={guarded_calls} "
                f"seconds={time.time() - start:.1f}",
                flush=True,
            )
    finally:
        method.ML_slope = original_slope


if __name__ == "__main__":
    main()
