"""Corrected cross-fit mirror procedures for auditing AdaFDR.

This module deliberately separates threshold-shape learning from testing.  A shape
may be arbitrarily complicated, but it must be learned using only the other fold.
The testing-fold calibration is then performed exactly at the observed event
breakpoints rather than on a numerical grid.

Two calibrations are provided:

* ``theorem_mirror`` implements the estimator and minimum-discovery restriction
  appearing in Eq. (7) of Zhang et al. (2019), with the additional threshold cap
  required by the proof's sign argument.  This is only an implementation of the
  paper's high-probability, asymptotic FDP result; it is not an exact FDR method.
* ``plus_one_mirror`` adds the target-decoy/knockoff+ correction.  Conditional on
  a training-only shape, iid uniform testing-fold null p-values have independent
  fair lower/upper-tail labels.  The stopped-sign argument then gives finite-
  sample, fold-specific FDR control.

For a two-fold union, ``crossfit_plus_one`` spends half of the requested FDR level
in each fold.  This conservative allocation is intentional: fold-specific FDR
bounds add, whereas calibrating both folds at the full level does not in general
control the FDR of their union.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional, Sequence, Tuple

import numpy as np


Array = np.ndarray
ShapeLearner = Callable[[Array, Array, Array], Array]


@dataclass(frozen=True)
class MirrorResult:
    """Result from testing one fold with a fixed, externally learned shape."""

    reject: Array
    mirror: Array
    thresholds: Array
    shape: Array
    gamma: float
    discoveries: int
    mirror_count: int
    estimated_fdp: float
    level: float
    offset: int
    min_discoveries: int


@dataclass(frozen=True)
class CrossfitResult:
    """Combined result from the two directions of a cross-fit analysis."""

    reject: Array
    fold: Array
    fold_results: Tuple[MirrorResult, MirrorResult]
    fold_indices: Tuple[Array, Array]
    level: float
    method: str


def _as_pvalues(pvalues: Sequence[float]) -> Array:
    p = np.asarray(pvalues, dtype=float)
    if p.ndim != 1 or p.size == 0:
        raise ValueError("pvalues must be a nonempty one-dimensional array")
    if not np.all(np.isfinite(p)) or np.any((p < 0.0) | (p > 1.0)):
        raise ValueError("pvalues must be finite and lie in [0, 1]")
    return p


def _as_covariates(covariates: Sequence[float], n: int) -> Array:
    x = np.asarray(covariates, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
    if x.ndim != 2 or x.shape[0] != n:
        raise ValueError("covariates must have one row per p-value")
    if not np.all(np.isfinite(x)):
        raise ValueError("covariates must be finite")
    return x


def _normalised_shape(shape: Sequence[float], n: int) -> Array:
    t = np.asarray(shape, dtype=float)
    if t.ndim != 1 or t.shape[0] != n:
        raise ValueError("shape must be one-dimensional with one value per p-value")
    if not np.all(np.isfinite(t)) or np.any(t <= 0.0):
        raise ValueError("shape values must be finite and strictly positive")
    # Multiplying every t_i by a constant only divides gamma by that constant.
    # Normalisation makes gamma numerically stable and easy to compare across folds.
    return t / np.mean(t)


def select_mirror_scale(
    pvalues: Sequence[float],
    shape: Sequence[float],
    level: float,
    *,
    offset: int,
    min_discoveries: int = 0,
    max_threshold: float = 0.5,
) -> MirrorResult:
    """Select the largest admissible mirror threshold at exact breakpoints.

    At scale ``gamma``, hypothesis i enters the discovery tail when
    ``p_i / t_i <= gamma`` and the mirror tail when
    ``(1-p_i) / t_i <= gamma``.  All entry events up to the common cap are
    sorted once, giving O(n log n) time and O(n) memory.

    ``offset=0`` is the raw estimator in the paper.  ``offset=1`` is the
    finite-sample target-decoy/knockoff+ correction.
    """

    p = _as_pvalues(pvalues)
    t = _normalised_shape(shape, p.size)
    if not 0.0 < level < 1.0:
        raise ValueError("level must lie strictly between zero and one")
    if offset not in (0, 1):
        raise ValueError("offset must be zero or one")
    if int(min_discoveries) != min_discoveries or min_discoveries < 0:
        raise ValueError("min_discoveries must be a nonnegative integer")
    if not 0.0 < max_threshold <= 0.5:
        raise ValueError("max_threshold must lie in (0, 0.5]")

    min_discoveries = int(min_discoveries)
    gamma_cap = float(max_threshold / np.max(t))
    low_entry = p / t
    high_entry = (1.0 - p) / t

    low_ok = low_entry <= gamma_cap
    high_ok = high_entry <= gamma_cap
    event_gamma = np.concatenate((low_entry[low_ok], high_entry[high_ok]))
    # One for a discovery event, zero for a mirror event.
    event_is_discovery = np.concatenate(
        (
            np.ones(np.count_nonzero(low_ok), dtype=np.int8),
            np.zeros(np.count_nonzero(high_ok), dtype=np.int8),
        )
    )

    best_gamma: Optional[float] = None
    if event_gamma.size:
        order = np.argsort(event_gamma, kind="mergesort")
        event_gamma = event_gamma[order]
        event_is_discovery = event_is_discovery[order]
        starts = np.concatenate(
            (np.array([0]), np.flatnonzero(np.diff(event_gamma) != 0.0) + 1)
        )
        candidates = event_gamma[starts]
        discovery_increments = np.add.reduceat(event_is_discovery, starts)
        event_counts = np.diff(np.append(starts, event_gamma.size))
        mirror_increments = event_counts - discovery_increments
        discoveries = np.cumsum(discovery_increments, dtype=np.int64)
        mirrors = np.cumsum(mirror_increments, dtype=np.int64)
        estimates = (offset + mirrors) / np.maximum(discoveries, 1)
        feasible = (estimates <= level) & (discoveries >= min_discoveries)
        feasible_at = np.flatnonzero(feasible)
        if feasible_at.size:
            last = int(feasible_at[-1])
            best_gamma = float(candidates[last])
            # Past the last entry event the rejection set is unchanged, so the
            # largest admissible scale is the cap itself.
            if last == candidates.size - 1:
                best_gamma = gamma_cap

    if best_gamma is None:
        best_gamma = 0.0
        reject = np.zeros(p.size, dtype=bool)
        mirror = np.zeros(p.size, dtype=bool)
    else:
        # Comparing entry times avoids losing equality to floating-point
        # multiplication at a selected event breakpoint.
        reject = low_entry <= best_gamma
        mirror = high_entry <= best_gamma

    thresholds = np.minimum(best_gamma * t, max_threshold)
    n_reject = int(np.count_nonzero(reject))
    n_mirror = int(np.count_nonzero(mirror))
    estimate = float((offset + n_mirror) / max(n_reject, 1))
    return MirrorResult(
        reject=reject,
        mirror=mirror,
        thresholds=thresholds,
        shape=t,
        gamma=best_gamma,
        discoveries=n_reject,
        mirror_count=n_mirror,
        estimated_fdp=estimate,
        level=float(level),
        offset=offset,
        min_discoveries=min_discoveries,
    )


def theorem_mirror(
    pvalues: Sequence[float],
    shape: Sequence[float],
    level: float,
    *,
    min_discoveries: int,
) -> MirrorResult:
    """Raw-mirror calibration for the paper's repaired Eq. (7) theorem."""

    if min_discoveries < 1:
        raise ValueError("the theorem rescue requires a positive discovery minimum")
    return select_mirror_scale(
        pvalues,
        shape,
        level,
        offset=0,
        min_discoveries=min_discoveries,
    )


def plus_one_mirror(
    pvalues: Sequence[float], shape: Sequence[float], level: float
) -> MirrorResult:
    """Finite-sample mirror calibration for one independently tested fold."""

    return select_mirror_scale(pvalues, shape, level, offset=1)


def constant_shape_learner(p_train: Array, x_train: Array, x_test: Array) -> Array:
    """Return an unweighted threshold shape (a useful calibration control)."""

    del p_train, x_train
    return np.ones(x_test.shape[0], dtype=float)


def histogram_shape_learner(
    p_train: Array,
    x_train: Array,
    x_test: Array,
    *,
    n_bins: int = 10,
    tail: float = 0.1,
    pseudocount: float = 5.0,
    max_weight: float = 20.0,
) -> Array:
    """Learn a transparent covariate-enrichment shape from the training fold.

    For each covariate and quantile bin, this estimates the ratio of lower-tail to
    upper-tail training p-values.  Feature log-ratios are averaged, exponentiated,
    clipped, and evaluated on the test fold.  The learner is intentionally simple:
    its role is to demonstrate a theorem-concordant, training-only shape before
    substituting the authors' Gaussian-mixture/GLM shape.
    """

    p = _as_pvalues(p_train)
    xtr = _as_covariates(x_train, p.size)
    xte = _as_covariates(x_test, np.asarray(x_test).shape[0])
    if xtr.shape[1] != xte.shape[1]:
        raise ValueError("training and testing covariates need the same columns")
    if n_bins < 2:
        raise ValueError("n_bins must be at least two")
    if not 0.0 < tail < 0.5:
        raise ValueError("tail must lie in (0, 0.5)")
    if pseudocount <= 0.0 or max_weight <= 1.0:
        raise ValueError("pseudocount must be positive and max_weight exceed one")

    log_shape = np.zeros(xte.shape[0], dtype=float)
    used_features = 0
    quantiles = np.linspace(0.0, 1.0, n_bins + 1)
    for j in range(xtr.shape[1]):
        edges = np.unique(np.quantile(xtr[:, j], quantiles))
        if edges.size < 2:
            continue
        # Interior training quantiles define bins; searchsorted also extrapolates
        # test values below/above the observed training range into the end bins.
        cuts = edges[1:-1]
        train_bin = np.searchsorted(cuts, xtr[:, j], side="right")
        test_bin = np.searchsorted(cuts, xte[:, j], side="right")
        n_actual_bins = edges.size - 1
        low = np.bincount(
            train_bin, weights=(p <= tail), minlength=n_actual_bins
        ).astype(float)
        high = np.bincount(
            train_bin, weights=(p >= 1.0 - tail), minlength=n_actual_bins
        ).astype(float)
        bin_log_ratio = np.log((low + pseudocount) / (high + pseudocount))
        # Centre each feature so that it changes shape but not global scale.
        bin_size = np.bincount(train_bin, minlength=n_actual_bins).astype(float)
        bin_log_ratio -= np.average(bin_log_ratio, weights=bin_size)
        log_shape += bin_log_ratio[test_bin]
        used_features += 1

    if used_features == 0:
        return np.ones(xte.shape[0], dtype=float)
    log_shape /= used_features
    shape = np.exp(np.clip(log_shape, -np.log(max_weight), np.log(max_weight)))
    return shape / np.mean(shape)


def make_histogram_shape_learner(**kwargs: float) -> ShapeLearner:
    """Bind histogram learner settings for use by a cross-fit function."""

    def learner(p_train: Array, x_train: Array, x_test: Array) -> Array:
        return histogram_shape_learner(p_train, x_train, x_test, **kwargs)

    return learner


def _split_folds(n: int, random_state: Optional[int]) -> Tuple[Array, Array, Array]:
    rng = np.random.default_rng(random_state)
    permutation = rng.permutation(n)
    first, second = np.array_split(permutation, 2)
    fold = np.empty(n, dtype=np.int8)
    fold[first] = 0
    fold[second] = 1
    return first, second, fold


def crossfit_plus_one(
    pvalues: Sequence[float],
    covariates: Sequence[float],
    level: float,
    *,
    shape_learner: ShapeLearner = histogram_shape_learner,
    random_state: Optional[int] = None,
) -> CrossfitResult:
    """Two-fold finite-sample rescue, allocating ``level / 2`` to each fold."""

    p = _as_pvalues(pvalues)
    x = _as_covariates(covariates, p.size)
    if p.size < 2:
        raise ValueError("cross-fitting requires at least two hypotheses")
    first, second, fold = _split_folds(p.size, random_state)
    test_folds = (first, second)
    train_folds = (second, first)
    reject = np.zeros(p.size, dtype=bool)
    results = []
    for train, test in zip(train_folds, test_folds):
        shape = shape_learner(p[train], x[train], x[test])
        result = plus_one_mirror(p[test], shape, level / 2.0)
        reject[test] = result.reject
        results.append(result)
    return CrossfitResult(
        reject=reject,
        fold=fold,
        fold_results=(results[0], results[1]),
        fold_indices=test_folds,
        level=float(level),
        method="crossfit_plus_one",
    )


def crossfit_theorem(
    pvalues: Sequence[float],
    covariates: Sequence[float],
    level: float,
    *,
    c0: float,
    shape_learner: ShapeLearner = histogram_shape_learner,
    random_state: Optional[int] = None,
) -> CrossfitResult:
    """Two-fold implementation of the paper's repaired Eq. (7) procedure.

    Following the paper's notation, each testing fold must make at least
    ``ceil(c0 * N)`` discoveries, where N is the original full data size, not the
    fold size.  No claim beyond the paper's asymptotic high-probability FDP bound
    is attached to this implementation.
    """

    p = _as_pvalues(pvalues)
    x = _as_covariates(covariates, p.size)
    if p.size < 2:
        raise ValueError("cross-fitting requires at least two hypotheses")
    if not 0.0 < c0 <= 0.5:
        raise ValueError("c0 must lie in (0, 0.5]")
    first, second, fold = _split_folds(p.size, random_state)
    test_folds = (first, second)
    train_folds = (second, first)
    minimum = int(np.ceil(c0 * p.size))
    reject = np.zeros(p.size, dtype=bool)
    results = []
    for train, test in zip(train_folds, test_folds):
        shape = shape_learner(p[train], x[train], x[test])
        result = theorem_mirror(
            p[test], shape, level, min_discoveries=minimum
        )
        reject[test] = result.reject
        results.append(result)
    return CrossfitResult(
        reject=reject,
        fold=fold,
        fold_results=(results[0], results[1]),
        fold_indices=test_folds,
        level=float(level),
        method=f"crossfit_theorem_c0={c0:g}",
    )


def benjamini_hochberg(pvalues: Sequence[float], level: float) -> Array:
    """Return BH rejections for a complete vector of p-values."""

    p = _as_pvalues(pvalues)
    if not 0.0 < level < 1.0:
        raise ValueError("level must lie strictly between zero and one")
    order = np.argsort(p)
    ranked = p[order]
    eligible = np.flatnonzero(ranked <= level * np.arange(1, p.size + 1) / p.size)
    if eligible.size == 0:
        return np.zeros(p.size, dtype=bool)
    cutoff = ranked[int(eligible[-1])]
    return p <= cutoff
