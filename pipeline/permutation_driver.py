r"""
permutation_driver.py  (post-registration; library, reads no data)

Permutation inference for H2 and H3 (spec Sections 15.4, 15.9, 15.10).

  registered null : raw outcome permuted across subjects; covariates and features stay put
  Freedman-Lane   : raw outcome regressed (full sample, OLS) on covariates + the 3 FC edges;
                    null outcome = fitted values + permuted residuals
Both nulls rerun the full nested procedure (in-fold residualisation, inner tuning, both
models) on every permuted dataset, with the same outer/inner fold seeds as the observed run.
Permutation b uses default_rng([20261028, b]) (identical indices for both nulls).
p = (1 + #{null >= observed}) / (B + 1), one-tailed.

Statistics per dataset: mean over `repeats` CV repeats of the pooled out-of-fold
delta R^2 (H3) and of the Pearson r of Model 1 (H2).
Parallel use: run_test(..., n_jobs>1) uses multiprocessing; call it only from code guarded
by `if __name__ == "__main__":` (required on Windows).
"""
import numpy as np
from multiprocessing import Pool

import analysis_core as ac

SEED_PERM = 20261028
_G = {}


def perm_indices(n, b):
    return np.random.default_rng([SEED_PERM, b]).permutation(n)


def statistic(X_fc, X_all, y, C, repeats, exclude):
    ds, rs, r1, r2 = [], [], [], []
    for r in range(repeats):
        s = ac.summarise(ac.run_cv(X_fc, X_all, y, C, r, exclude))
        ds.append(s["delta"]); rs.append(s["r_m1"]); r1.append(s["r2_m1"]); r2.append(s["r2_m2"])
    return dict(delta=float(np.mean(ds)), r=float(np.mean(rs)),
                r2_m1=float(np.mean(r1)), r2_m2=float(np.mean(r2)))


def freedman_lane_parts(y, C, X_fc):
    """Fitted values and residuals of the raw outcome on covariates + FC (full sample)."""
    D = np.column_stack([C, X_fc])
    fit = D @ (np.linalg.pinv(D) @ y)
    return fit, y - fit


def null_outcome(mode, y, fit, res, idx):
    if mode == "registered":
        return y[idx]
    if mode == "fl":
        return fit + res[idx]
    raise ValueError("mode must be 'registered' or 'fl'")


def _init(X_fc, X_all, y, C, repeats, exclude, mode, fit, res):
    _G.update(X_fc=X_fc, X_all=X_all, y=y, C=C, repeats=repeats, exclude=exclude,
              mode=mode, fit=fit, res=res)


def _one(b):
    g = _G
    yb = null_outcome(g["mode"], g["y"], g["fit"], g["res"], perm_indices(len(g["y"]), b))
    return statistic(g["X_fc"], g["X_all"], yb, g["C"], g["repeats"], g["exclude"])


def run_test(X_fc, X_all, y, C, B=1000, repeats=10, exclude=False, mode="registered", n_jobs=1):
    """Observed statistic plus B permuted statistics; returns p-values for delta (H3) and
    r (H2) and the null arrays."""
    fit = res = None
    if mode == "fl":
        fit, res = freedman_lane_parts(y, C, X_fc)
    obs = statistic(X_fc, X_all, y, C, repeats, exclude)
    args = (X_fc, X_all, y, C, repeats, exclude, mode, fit, res)
    if n_jobs > 1:
        with Pool(n_jobs, initializer=_init, initargs=args) as pool:
            nulls = pool.map(_one, range(B), chunksize=max(1, B // (4 * n_jobs)))
    else:
        _init(*args)
        nulls = [_one(b) for b in range(B)]
    nd = np.array([z["delta"] for z in nulls]); nr = np.array([z["r"] for z in nulls])
    return dict(observed=obs, null_delta=nd, null_r=nr,
                p_delta=(1 + np.sum(nd >= obs["delta"])) / (B + 1),
                p_r=(1 + np.sum(nr >= obs["r"])) / (B + 1))
