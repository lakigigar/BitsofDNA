"""Adapter from AdaFDR 0.1.7's learned shape to the corrected test rules.

The exact tagged source is vendored at ``../vendor/adafdr-0.1.7``.  Its fast mode
only calls ``torch.manual_seed`` but imports PyTorch unconditionally, so this audit
installs a tiny import shim when PyTorch is absent.  No optimization-mode result is
claimed from the shim; full mode must be run in a PyTorch environment.  Because the
package pins PyTorch 0.3.1, full mode also needs the narrowly scoped modern-autograd
translation documented in ``_authors_method`` below.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from types import ModuleType
from typing import Optional, Sequence, Tuple
import collections
import sys

import numpy as np

from adafdr_rescue import (
    CrossfitResult,
    MirrorResult,
    _as_covariates,
    _as_pvalues,
    plus_one_mirror,
    theorem_mirror,
)


Array = np.ndarray
_TORCH_COMPAT_METHOD = None


@dataclass(frozen=True)
class AuthorsShapeFit:
    """Testing-fold shapes learned by the 0.1.7 fast or full code path."""

    fold: Array
    fold_indices: Tuple[Array, Array]
    shapes: Tuple[Array, Array]
    n_full: int
    random_state: int


@dataclass(frozen=True)
class ReleasedResult:
    """Result of applying the released 0.1.7 hybrid rescaler to fitted shapes."""

    reject: Array
    thresholds: Array
    fold: Array
    fold_indices: Tuple[Array, Array]
    fold_discoveries: Tuple[int, int]
    level: float


def _install_torch_import_shim() -> None:
    try:
        __import__("torch")
        return
    except ModuleNotFoundError:
        pass

    torch = ModuleType("torch")
    autograd = ModuleType("torch.autograd")
    nn = ModuleType("torch.nn")
    functional = ModuleType("torch.nn.functional")
    torch.manual_seed = lambda seed: None
    autograd.Variable = object
    functional.relu = lambda value: np.maximum(value, 0)
    torch.autograd = autograd
    torch.nn = nn
    nn.functional = functional
    sys.modules["torch"] = torch
    sys.modules["torch.autograd"] = autograd
    sys.modules["torch.nn"] = nn
    sys.modules["torch.nn.functional"] = functional


def _authors_method(torch_compat: bool = False):
    global _TORCH_COMPAT_METHOD
    vendor = (Path(__file__).resolve().parents[1] / "vendor" / "adafdr-0.1.7").resolve()
    if not vendor.is_dir():
        raise FileNotFoundError(f"AdaFDR 0.1.7 source not found at {vendor}")
    _install_torch_import_shim()
    vendor_string = str(vendor)
    if vendor_string not in sys.path:
        sys.path.insert(0, vendor_string)
    if torch_compat:
        torch_module = sys.modules.get("torch")
        if not hasattr(torch_module, "optim"):
            raise RuntimeError("full mode requires a real PyTorch installation")
        if _TORCH_COMPAT_METHOD is None:
            source = vendor / "adafdr" / "method.py"
            source_text = source.read_text()
            # PyTorch 0.3 allowed the code to replace an optimizer leaf with
            # sigma.clamp(...).  Modern autograd rejects the second backward
            # through that graph.  Keep sigma as the optimized leaf and use a
            # constrained temporary in the forward pass and final export.  The
            # archived source itself is never modified.
            replacements = {
                "        sigma = sigma.clamp(min=1e-4)": (
                    "        sigma_constrained = sigma.clamp(min=1e-4)"
                ),
                "torch.matmul((x-mu[i,:])**2,sigma[i,:] * sigma_mean)": (
                    "torch.matmul((x-mu[i,:])**2,"
                    "sigma_constrained[i,:] * sigma_mean)"
                ),
                "    sigma = (sigma * sigma_mean).data.numpy()": (
                    "    sigma = (sigma.clamp(min=1e-4) * "
                    "sigma_mean).data.numpy()"
                ),
            }
            for old, new in replacements.items():
                if source_text.count(old) != 1:
                    raise RuntimeError(
                        "could not locate a v0.1.7 sigma constraint"
                    )
                source_text = source_text.replace(old, new)
            module = ModuleType("adafdr_v017_torch_compat_method")
            module.__file__ = str(source)
            exec(compile(source_text, str(source), "exec"), module.__dict__)
            _TORCH_COMPAT_METHOD = module
        return _TORCH_COMPAT_METHOD
    import adafdr.method as method

    source = Path(method.__file__).resolve()
    if vendor not in source.parents:
        raise ImportError(f"loaded AdaFDR from {source}, not vendored 0.1.7")
    return method


def _same_covariate_values(raw_x_test: Array, shape: Array) -> Array:
    """Reproduce 0.1.7's averaging for duplicated raw covariate rows."""

    _, inverse = np.unique(raw_x_test, axis=0, return_inverse=True)
    values, counts = np.unique(inverse, return_counts=True)
    grouped = collections.defaultdict(list)
    for i, value in enumerate(inverse):
        grouped[value].append(i)
    shape = shape.copy()
    for value in values[counts > 1]:
        indices = grouped[value]
        shape[indices] = np.mean(shape[indices])
    return shape


def _fit_authors_v017_shapes(
    pvalues: Sequence[float],
    covariates: Sequence[float],
    *,
    level: float = 0.1,
    n_full: Optional[int] = None,
    K: int = 5,
    random_state: int = 0,
    covariate_type: Optional[Sequence[bool]] = None,
    n_itr: int,
    fast_mode: bool,
) -> AuthorsShapeFit:
    """Fit tagged 0.1.7 shapes in both cross-fit directions.

    Splitting, preprocessing seeds, categorical reordering, mixture fitting, and
    duplicate-covariate averaging follow ``method.py`` at tag 0.1.7.  The returned
    test-fold shapes are *not* calibrated; this lets the released and corrected
    rescalers operate on exactly the same fitted object.
    """

    method = _authors_method(torch_compat=not fast_mode)
    if int(n_itr) != n_itr or n_itr < 0:
        raise ValueError("n_itr must be a nonnegative integer")
    n_itr = int(n_itr)
    p = _as_pvalues(pvalues).copy()
    x = _as_covariates(covariates, p.size).copy()
    if n_full is None:
        n_full = p.size
    if int(n_full) != n_full or n_full < p.size:
        raise ValueError("n_full must be an integer at least as large as the input")
    n_full = int(n_full)
    if not 0.0 < level < 1.0:
        raise ValueError("level must lie strictly between zero and one")

    if covariate_type is None:
        feature_type = np.array(
            [method.get_feature_type(x[:, j]) for j in range(x.shape[1])],
            dtype=bool,
        )
    else:
        feature_type = np.asarray(covariate_type, dtype=bool)
        if feature_type.shape != (x.shape[1],):
            raise ValueError("covariate_type must have one entry per covariate")

    np.random.seed(random_state)
    permutation = np.random.permutation(p.size)
    n_first = int(p.size / 2)
    fold = np.ones(p.size, dtype=np.int8)
    fold[permutation[:n_first]] = 0
    first = np.flatnonzero(fold == 0)
    second = np.flatnonzero(fold == 1)
    test_folds = (first, second)
    train_folds = (second, first)
    n_full_fold = int(n_full / 2)

    shapes = []
    for fold_number, (train, test) in enumerate(zip(train_folds, test_folds), 1):
        # This is the seed set at the beginning of method_single_fold_wrapper.
        np.random.seed(random_state + fold_number)
        x_train, x_test = method.preprocess_two_fold(
            p[train], x[train], x[test], n_full_fold, None, feature_type
        )
        _, _, theta = method.method_single_fold(
            p[train],
            x_train,
            K=K,
            alpha=level,
            n_full=n_full_fold,
            n_itr=n_itr,
            verbose=False,
            output_folder=None,
            fold_number=fold_number,
            random_state=random_state,
            f_write=None,
            fast_mode=fast_mode,
        )
        a, b, w, mu, sigma, _ = theta
        shape = method.t_cal(x_test, a, b, w, mu, sigma)
        shape = _same_covariate_values(x[test], shape)
        if not np.all(np.isfinite(shape)) or np.any(shape <= 0):
            raise RuntimeError("AdaFDR 0.1.7 returned an invalid threshold shape")
        shapes.append(shape)

    return AuthorsShapeFit(
        fold=fold,
        fold_indices=test_folds,
        shapes=(shapes[0], shapes[1]),
        n_full=n_full,
        random_state=random_state,
    )


def fit_authors_v017_fast_shapes(
    pvalues: Sequence[float],
    covariates: Sequence[float],
    *,
    level: float = 0.1,
    n_full: Optional[int] = None,
    K: int = 5,
    random_state: int = 0,
    covariate_type: Optional[Sequence[bool]] = None,
) -> AuthorsShapeFit:
    """Fit the exact tagged 0.1.7 fast-mode shape."""

    return _fit_authors_v017_shapes(
        pvalues,
        covariates,
        level=level,
        n_full=n_full,
        K=K,
        random_state=random_state,
        covariate_type=covariate_type,
        n_itr=0,
        fast_mode=True,
    )


def fit_authors_v017_full_shapes(
    pvalues: Sequence[float],
    covariates: Sequence[float],
    *,
    level: float = 0.1,
    n_full: Optional[int] = None,
    K: int = 5,
    random_state: int = 0,
    covariate_type: Optional[Sequence[bool]] = None,
    n_itr: int = 1500,
) -> AuthorsShapeFit:
    """Fit the tagged 0.1.7 full shape through the PyTorch compatibility port."""

    return _fit_authors_v017_shapes(
        pvalues,
        covariates,
        level=level,
        n_full=n_full,
        K=K,
        random_state=random_state,
        covariate_type=covariate_type,
        n_itr=n_itr,
        fast_mode=False,
    )


def apply_released_v017_rescaler(
    pvalues: Sequence[float], fit: AuthorsShapeFit, level: float
) -> ReleasedResult:
    """Apply 0.1.7's hybrid, full-alpha-per-fold testing rule."""

    method = _authors_method()
    p = _as_pvalues(pvalues)
    if p.shape != fit.fold.shape:
        raise ValueError("fit and pvalues have different lengths")
    threshold = np.zeros(p.size, dtype=float)
    reject = np.zeros(p.size, dtype=bool)
    counts = []
    for test, shape in zip(fit.fold_indices, fit.shapes):
        gamma = method.rescale_mirror(
            shape, p[test], level, f_write=None, n_full=int(fit.n_full / 2)
        )
        threshold[test] = gamma * shape
        reject[test] = p[test] <= threshold[test]
        counts.append(int(np.count_nonzero(reject[test])))
    return ReleasedResult(
        reject=reject,
        thresholds=threshold,
        fold=fit.fold,
        fold_indices=fit.fold_indices,
        fold_discoveries=(counts[0], counts[1]),
        level=float(level),
    )


def apply_plus_one_to_authors_shape(
    pvalues: Sequence[float], fit: AuthorsShapeFit, level: float
) -> CrossfitResult:
    """Apply the finite-sample rescue to the authors' fixed learned shapes."""

    p = _as_pvalues(pvalues)
    reject = np.zeros(p.size, dtype=bool)
    results = []
    for test, shape in zip(fit.fold_indices, fit.shapes):
        result = plus_one_mirror(p[test], shape, level / 2.0)
        reject[test] = result.reject
        results.append(result)
    return CrossfitResult(
        reject=reject,
        fold=fit.fold,
        fold_results=(results[0], results[1]),
        fold_indices=fit.fold_indices,
        level=float(level),
        method="authors_v017_shape_plus_one",
    )


def apply_theorem_to_authors_shape(
    pvalues: Sequence[float], fit: AuthorsShapeFit, level: float, *, c0: float
) -> CrossfitResult:
    """Apply the repaired Eq. (7) rule to the authors' fixed learned shapes."""

    p = _as_pvalues(pvalues)
    if not 0.0 < c0 <= 0.5:
        raise ValueError("c0 must lie in (0, 0.5]")
    minimum = int(np.ceil(c0 * fit.n_full))
    reject = np.zeros(p.size, dtype=bool)
    results = []
    for test, shape in zip(fit.fold_indices, fit.shapes):
        result = theorem_mirror(
            p[test], shape, level, min_discoveries=minimum
        )
        reject[test] = result.reject
        results.append(result)
    return CrossfitResult(
        reject=reject,
        fold=fit.fold,
        fold_results=(results[0], results[1]),
        fold_indices=fit.fold_indices,
        level=float(level),
        method=f"authors_v017_shape_theorem_c0={c0:g}",
    )
