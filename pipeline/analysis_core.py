r"""
analysis_core.py  (post-registration; library only, reads no data, fits nothing by itself)

Core routines for the registered prediction analyses, as fixed in spec Section 15:
  15.1  in-fold covariate residualisation (OLS via pseudo-inverse)
  15.3  nested ridge CV: outer 10-fold, inner 5-fold, fixed 61-value lambda grid,
        objective MSE + lambda*||beta||^2, unpenalised intercept, ties -> larger lambda
  15.4  seeds (outer 20261025, inner 20261026), PCG64, fresh folds per repeat
  15.6  outliers-excluded variant: ONE common mask per training partition for both models
        and all lambdas (+-3 SD screen on the adjusted outcome and the 9 features, union
        OLS Cook's D > 4/n for the 9-feature regression), applied inside every training
        partition, never to validation/test rows
  15.9  pooled out-of-fold R^2 with the training-fold mean as reference

Row order must be subject-ID numeric order (the analysis table is already sorted).
"""
import numpy as np

SEED_OUTER = 20261025
SEED_INNER = 20261026
LAMBDAS = np.logspace(-6, 6, 61)
N_OUTER = 10
N_INNER = 5
Z_CUT = 3.0
AGE_LEVELS = ["22-25", "26-30", "31-35", "36+"]   # reference = 22-25


# ---------------------------------------------------------------- covariates
def build_covariates(sex, age_band, mean_fd, pmat):
    """Intercept, 3 age indicators (26-30, 31-35, 36+), sex (M=1), mean FD, PMAT24."""
    sex, age_band = np.asarray(sex).astype(str), np.asarray(age_band).astype(str)
    if not set(np.unique(sex)) <= {"F", "M"}:
        raise ValueError("sex must be F/M")
    if not set(np.unique(age_band)) <= set(AGE_LEVELS):
        raise ValueError("unexpected age band")
    cols = [np.ones(len(sex))]
    cols += [(age_band == a).astype(float) for a in AGE_LEVELS[1:]]
    cols += [(sex == "M").astype(float), np.asarray(mean_fd, float), np.asarray(pmat, float)]
    C = np.column_stack(cols)
    if not np.all(np.isfinite(C)):
        raise ValueError("non-finite covariates")
    return C


def adjust(y, C, train):
    """Fit OLS of y on C using train rows only (pseudo-inverse: an empty indicator column
    gets a zero coefficient); return residuals for ALL rows."""
    beta = np.linalg.pinv(C[train]) @ y[train]
    return y - C @ beta


# --------------------------------------------------------------------- ridge
def _check_sd(sd):
    if np.any(sd <= 0) or not np.all(np.isfinite(sd)):
        raise ValueError("zero-variance or non-finite predictor in a training partition")


def fit_single(X, y, lam):
    """Ridge, standardised with the given rows' mean/SD, objective MSE + lam*||b||^2."""
    mu, sd = X.mean(0), X.std(0)
    _check_sd(sd)
    Z = (X - mu) / sd
    ym, n = y.mean(), len(y)
    beta = np.linalg.solve(Z.T @ Z + n * lam * np.eye(X.shape[1]), Z.T @ (y - ym))
    return mu, sd, beta, ym


def predict_single(model, Xnew):
    mu, sd, beta, ym = model
    return ((Xnew - mu) / sd) @ beta + ym


def ridge_path_predict(Xtr, ytr, Xnew, lambdas=LAMBDAS):
    """Predictions for every lambda at once (one SVD). Returns (n_new, n_lambda)."""
    mu, sd = Xtr.mean(0), Xtr.std(0)
    _check_sd(sd)
    Z = (Xtr - mu) / sd
    ym, n = ytr.mean(), len(ytr)
    U, d, Vt = np.linalg.svd(Z, full_matrices=False)
    c = U.T @ (ytr - ym)
    coef = (Vt.T[:, None, :] * (d[None, None, :] / (d[None, None, :] ** 2 + n * lambdas[None, :, None]))
            * c[None, None, :]).sum(2)                      # (p, L)
    return ((Xnew - mu) / sd) @ coef + ym


# ------------------------------------------------- outlier rule (Section 15.6)
def ridge_influence(Xm, y, lambdas=LAMBDAS):
    """Cook-type deletion influence on the fitted values of the ridge smoother at a fixed
    penalty (intercept unpenalised, standardisation held fixed under deletion).
    D_i = e_i^2 (H^2)_ii / (p_eff s^2 (1-h_ii)^2). Returns (n, n_lambda). Equals OLS
    Cook's D at lambda=0."""
    n = len(y)
    mu, sd = Xm.mean(0), Xm.std(0)
    _check_sd(sd)
    U, d, _ = np.linalg.svd((Xm - mu) / sd, full_matrices=False)
    ym = y.mean()
    c = U.T @ (y - ym)
    f = d[None, :] ** 2 / (d[None, :] ** 2 + n * np.asarray(lambdas, float)[:, None])   # (L,p)
    yhat = ym + np.einsum("ik,lk,k->il", U, f, c)
    h = 1.0 / n + np.einsum("ik,lk->il", U ** 2, f)
    h2 = 1.0 / n + np.einsum("ik,lk->il", U ** 2, f ** 2)
    e = y[:, None] - yhat
    peff = 1.0 + f.sum(1)
    s2 = (e ** 2).sum(0) / (n - peff)
    return e ** 2 * h2 / (peff * s2 * (1.0 - h) ** 2)


def common_keep(Xall, y):
    """One training-only mask for a partition (rows kept = True): not flagged by the +-3 SD
    screen on [y, all 9 features] (partition mean/SD) and not flagged by OLS Cook's D > 4/n
    from the regression of y on all 9 features plus intercept (the lambda = 0 case of
    ridge_influence). The same mask is used for Model 1, Model 2 and every lambda, so the
    two models are always fitted on the same participants."""
    n = len(y)
    A = np.column_stack([y, Xall])
    sdA = A.std(0)
    _check_sd(sdA)
    zflag = (np.abs((A - A.mean(0)) / sdA) > Z_CUT).any(1)
    dflag = ridge_influence(Xall, y, np.array([0.0]))[:, 0] > 4.0 / n
    return ~(zflag | dflag)


# ------------------------------------------------------------- nested tuning
def make_outer_folds(n, repeat, k=N_OUTER):
    rng = np.random.default_rng([SEED_OUTER, repeat])
    perm = rng.permutation(n)
    folds = np.empty(n, int)
    for f, idx in enumerate(np.array_split(perm, k)):
        folds[idx] = f
    return folds


def make_inner_folds(n_tr, repeat, outer_k, k=N_INNER):
    rng = np.random.default_rng([SEED_INNER, repeat, outer_k])
    perm = rng.permutation(n_tr)
    folds = np.empty(n_tr, int)
    for f, idx in enumerate(np.array_split(perm, k)):
        folds[idx] = f
    return folds


def choose_lambda(mse):
    """Lowest inner MSE; ties (to numerical precision) go to the larger lambda."""
    cand = np.where(mse <= mse.min() * (1 + 1e-12) + 1e-15)[0]
    return int(cand[-1])


def tune_lambda(Xm, Xflag, y, C, train, inner_folds, exclude):
    """Inner CV on the outer training rows. Residualisation (and, if exclude, the outlier
    rule) are refitted inside each inner training partition. Returns the lambda index and
    the inner MSE vector."""
    sse = np.zeros(len(LAMBDAS))
    for g in range(inner_folds.max() + 1):
        itr, iva = train[inner_folds != g], train[inner_folds == g]
        yadj = adjust(y, C, itr)
        if not exclude:
            pred = ridge_path_predict(Xm[itr], yadj[itr], Xm[iva])
        else:
            keep = common_keep(Xflag[itr], yadj[itr])
            pred = ridge_path_predict(Xm[itr][keep], yadj[itr][keep], Xm[iva])
        sse += ((yadj[iva][:, None] - pred) ** 2).sum(0)
    mse = sse / len(train)
    return choose_lambda(mse), mse


def pooled_r2(y, yhat, ref):
    den = np.sum((y - ref) ** 2)
    if not np.isfinite(den) or den <= 0:
        raise ValueError("R^2 denominator is not positive and finite")
    r2 = 1.0 - np.sum((y - yhat) ** 2) / den
    if not np.isfinite(r2):
        raise ValueError("non-finite R^2")
    return r2


def _validate(X_fc, X_all, y, C, extra):
    for name, a in (("X_fc", X_fc), ("X_all", X_all), ("y", y), ("C", C)):
        if not np.all(np.isfinite(a)):
            raise ValueError(f"non-finite values in {name}")
    for name, yy in (extra or {}).items():
        if not np.all(np.isfinite(yy)) or np.std(yy) <= 0:
            raise ValueError(f"extra outcome {name}: non-finite or constant")
    if not (len(y) == len(X_fc) == len(X_all) == len(C)):
        raise ValueError("row counts differ")
    if np.std(y) <= 0:
        raise ValueError("outcome has no variation")
    if X_fc.shape[1] != 3 or X_all.shape[1] != 9:
        raise ValueError("expected 3 FC and 9 total features")


def run_cv(X_fc, X_all, y, C, repeat, exclude=False, extra=None):
    """One repeat of nested 10-fold CV for Model 1 (FC) and Model 2 (FC+EC) on shared
    outer folds. y is the RAW outcome; covariate adjustment happens inside every fold.
    extra: optional dict name -> raw outcome, adjusted in-fold and scaled by the
    training-fold SD of its adjusted values (for later transfer scoring).
    Returns a dict of per-row arrays and per-fold diagnostics."""
    _validate(X_fc, X_all, y, C, extra)
    n = len(y)
    folds = make_outer_folds(n, repeat)
    out = dict(folds=folds, pred1=np.full(n, np.nan), pred2=np.full(n, np.nan),
               y=np.full(n, np.nan), ref=np.full(n, np.nan), lam1=[], lam2=[],
               drop=[], extra={k: np.full(n, np.nan) for k in (extra or {})},
               extra_ref={k: np.full(n, np.nan) for k in (extra or {})})
    for k in range(N_OUTER):
        test = np.where(folds == k)[0]
        train = np.where(folds != k)[0]
        inner = make_inner_folds(len(train), repeat, k)
        yadj = adjust(y, C, train)
        sdy = yadj[train].std()
        if not np.isfinite(sdy) or sdy <= 0:
            raise ValueError("adjusted outcome has no variation in a training fold")
        out["y"][test] = yadj[test] / sdy
        out["ref"][test] = yadj[train].mean() / sdy
        for name, yy in (extra or {}).items():
            ya = adjust(yy, C, train)
            sd = ya[train].std()
            if not np.isfinite(sd) or sd <= 0:
                raise ValueError(f"extra outcome {name} has no variation in a training fold")
            out["extra"][name][test] = ya[test] / sd
            out["extra_ref"][name][test] = ya[train].mean() / sd
        keep = common_keep(X_all[train], yadj[train]) if exclude else np.ones(len(train), bool)
        out["drop"].append(float(1 - keep.mean()))
        for tag, Xm in (("1", X_fc), ("2", X_all)):
            j, _ = tune_lambda(Xm, X_all, y, C, train, inner, exclude)
            model = fit_single(Xm[train][keep], yadj[train][keep], LAMBDAS[j])
            out["pred" + tag][test] = predict_single(model, Xm[test]) / sdy
            out["lam" + tag].append(j)
    for key in ("pred1", "pred2", "y", "ref"):
        if not np.all(np.isfinite(out[key])):
            raise ValueError(f"non-finite values in {key}")
    return out


def summarise(res):
    r1 = pooled_r2(res["y"], res["pred1"], res["ref"])
    r2 = pooled_r2(res["y"], res["pred2"], res["ref"])
    r = float(np.corrcoef(res["y"], res["pred1"])[0, 1])
    if not np.isfinite(r):
        raise ValueError("non-finite Pearson r (constant predictions)")
    return dict(r2_m1=r1, r2_m2=r2, delta=r2 - r1, r_m1=r)
