"""Counterexample to Theorem 1 of Zhang, Xia & Zou (2019), checked numerically.

Each of m loci carries one null and one alternative test statistic that share their noise:
z0 ~ N(0,1) (null), z1 = mu + z0 (alternative); p = 1 - Phi(z).  The covariate is the locus.
Null p-values are iid Unif(0,1) and independent of the covariates, as Theorem 1 assumes.
The shape learned on the training fold is 1 at loci whose training p-value is below s and
eta elsewhere (a simple locus-level rule motivated by categorical preprocessing).
Testing uses the theorem's procedure, Eq. (7): raw mirror estimator, D >= c0 N, cap t <= 1/2
(adafdr_rescue.crossfit_theorem).  Limiting FDP as the low-shape threshold tends to zero:
    FDP_inf = S(q - mu) / (S(q - mu) + s),   q = Phi^{-1}(1 - s),  S = 1 - Phi,
valid when 0 <= q - mu (all selected nulls then have p <= 1/2 and no mirror event).
"""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import norm
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "rescue"))
from adafdr_rescue import crossfit_theorem

EXPECT = "false"           # the claim tested is Theorem 1's bound FDP <= 2*alpha (generous (1+eps))
ALPHA, S_SEL, MU, ETA, C0 = 0.1, 0.05, 1.0, 1e-6, 0.01
COUNTEREXAMPLE = (100000, 1)

def fdp_limit(s=S_SEL, mu=MU):
    q = norm.isf(s); return norm.sf(q - mu) / (norm.sf(q - mu) + s)

def learner(p_tr, x_tr, x_te):
    hit = set(x_tr[p_tr < S_SEL, 0].tolist())
    return np.where(np.isin(x_te[:, 0], list(hit)), 1.0, ETA)

def run(m, seed):
    rng = np.random.default_rng(seed)
    z0 = rng.standard_normal(m)
    p = norm.sf(np.concatenate([z0, MU + z0]))
    x = np.concatenate([np.arange(m), np.arange(m)]).astype(float)
    null = np.arange(2 * m) < m
    res = crossfit_theorem(p, x, ALPHA, c0=C0, shape_learner=learner, random_state=seed)
    R = res.reject.sum(); V = (res.reject & null).sum()
    est = max(r.estimated_fdp for r in res.fold_results)
    return V / max(R, 1), R, est

def claim(m, seed):
    """Theorem 1, generously read with (1 + eps) <= 2: FDP <= 2 * alpha."""
    return run(m, seed)[0] <= 2 * ALPHA

def instances():
    for m in (1000, 10000, 100000, 1000000):
        for seed in (1, 2, 3):
            yield (m, seed)

STEPS = {
    "limit formula applies (q - mu >= 0)": lambda m, seed: norm.isf(S_SEL) - MU >= 0,
    "FDP within 0.03 of closed form": lambda m, seed: m < 100000 or abs(run(m, seed)[0] - fdp_limit()) < 0.03,
    "procedure's own FDP estimate <= alpha": lambda m, seed: run(m, seed)[2] <= ALPHA,
    "discoveries meet c0 N": lambda m, seed: run(m, seed)[1] >= C0 * 2 * m,
}

if __name__ == "__main__":
    print("closed-form limiting FDP:", round(fdp_limit(), 4))
    for m in (1000, 10000, 100000, 1000000):
        f, R, est = run(m, 1); print(f"N={2*m:>8}: FDP={f:.4f}  discoveries={R}  estimated FDP={est:.4f}")
