r"""
run_motion_fdres.py  (post-registration; registered motion variant of 15.2 and its extension to the CPM check; spec Section 15.24)

Features residualised on mean FD and its square, coefficients fitted on the outer TRAINING rows only and applied to the
outer test rows (OLS on [1, mean_fd_all, mean_fd_all^2], pseudo-inverse); the outcome adjustment of the primary
(sex, age_band, mean_fd_all, pmat24, in-fold) is kept unchanged.
Modes:
  h3           H3 on the primary (deconvolved, 4-run) features: Model 1 = 3 FC edges, Model 2 = FC + 6 EC coefficients, all nine
               residualised; nested ridge CV of analysis_core (its tuning routines are used unchanged), 1,000 permutations of the
               registered null and of the Freedman-Lane companion (the companion's FC regressor is the unresidualised FC), 10 repeats,
               outliers included and excluded (the outlier rule acts on the residualised features).
  cpm_nodeconv the whole-connectome CPM of run_cpm_whole.py on the no-deconvolution matrix with all 44,850 edges residualised in
               each training fold; the CPM steps are those of run_h6b_cpm.py, unchanged.
Inner-fold lambda tuning sees features residualised on all outer-training rows (not refitted per inner fold); outer test rows never
enter any fit.

Usage (repo root, Windows):
  py pipeline\run_motion_fdres.py h3 docs\analysis_table_864_fc.csv - docs\POST_REGISTRATION_CHECKSUMS.txt docs\motion_fdres_h3_results.json 1000 10 8
  py pipeline\run_motion_fdres.py cpm_nodeconv docs\analysis_table_864_fc.csv E:\HCP\h6b\wholebrain_fc_nodeconv.npy docs\POST_REGISTRATION_CHECKSUMS.txt docs\motion_fdres_cpm_nodeconv_results.json 1000 10 4
Safeguards: aborts if analysis_core.py, permutation_driver.py, run_h6b_cpm.py, run_h6a_h3.py or the matrix differs from its recorded SHA-256;
aborts if the output exists; aborts unless N = 864 in numeric subject order.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import analysis_core as ac
import permutation_driver as pdv
import run_h6b_cpm as cpm
from run_h6a_h3 import sha, recorded_hashes, verify

EC_ORDER = ["SN_FPCN", "SN_DMN", "FPCN_SN", "FPCN_DMN", "DMN_SN", "DMN_FPCN"]
FC_ORDER = ["SN_FPCN", "FPCN_DMN", "SN_DMN"]
BENCH = 0.145
_H = {}


def fd_design(fd):
    fd = np.asarray(fd, float)
    return np.column_stack([np.ones(len(fd)), fd, fd ** 2])


def fd_resid(Xtr, fdtr, Xte, fdte):
    """Residualise columns on [1, fd, fd^2], coefficients from the training rows only."""
    Dtr, Dte = fd_design(fdtr), fd_design(fdte)
    beta = np.linalg.pinv(Dtr) @ Xtr
    return Xtr - Dtr @ beta, Xte - Dte @ beta


# ------------------------------------------------------------------ H3 mode
def run_cv_fdres(X_fc, X_all, y, C, repeat, exclude=False, fd=None, residualise=True, extra=None):
    """analysis_core.run_cv with the features residualised on FD and FD^2 inside every outer fold.
    residualise=False reproduces analysis_core.run_cv exactly."""
    ac._validate(X_fc, X_all, y, C, extra)
    n = len(y)
    folds = ac.make_outer_folds(n, repeat)
    out = dict(folds=folds, pred1=np.full(n, np.nan), pred2=np.full(n, np.nan), y=np.full(n, np.nan), ref=np.full(n, np.nan),
               lam1=[], lam2=[], drop=[])
    for k in range(ac.N_OUTER):
        test, train = np.where(folds == k)[0], np.where(folds != k)[0]
        inner = ac.make_inner_folds(len(train), repeat, k)
        yadj = ac.adjust(y, C, train)
        sdy = yadj[train].std()
        if not np.isfinite(sdy) or sdy <= 0:
            raise ValueError("adjusted outcome has no variation in a training fold")
        out["y"][test], out["ref"][test] = yadj[test] / sdy, yadj[train].mean() / sdy
        if residualise:
            Xa = np.empty_like(X_all, dtype=float)
            Xa[train], Xa[test] = fd_resid(X_all[train], fd[train], X_all[test], fd[test])
        else:
            Xa = X_all
        Xf = Xa[:, :3]
        keep = ac.common_keep(Xa[train], yadj[train]) if exclude else np.ones(len(train), bool)
        out["drop"].append(float(1 - keep.mean()))
        for tag, Xm in (("1", Xf), ("2", Xa)):
            j, _ = ac.tune_lambda(Xm, Xa, y, C, train, inner, exclude)
            model = ac.fit_single(Xm[train][keep], yadj[train][keep], ac.LAMBDAS[j])
            out["pred" + tag][test] = ac.predict_single(model, Xm[test]) / sdy
            out["lam" + tag].append(j)
    for key in ("pred1", "pred2", "y", "ref"):
        if not np.all(np.isfinite(out[key])):
            raise ValueError(f"non-finite values in {key}")
    return out


def stat_h3(X_fc, X9, y, C, fd, R, exclude, residualise=True):
    ds, rs, r1, r2 = [], [], [], []
    for r in range(R):
        s = ac.summarise(run_cv_fdres(X_fc, X9, y, C, r, exclude, fd, residualise))
        ds.append(s["delta"]); rs.append(s["r_m1"]); r1.append(s["r2_m1"]); r2.append(s["r2_m2"])
    return dict(delta=float(np.mean(ds)), r=float(np.mean(rs)), r2_m1=float(np.mean(r1)), r2_m2=float(np.mean(r2)))


def _init_h3(X_fc, X9, y, C, fd, R, exclude, mode, fit, res):
    _H.update(X_fc=X_fc, X9=X9, y=y, C=C, fd=fd, R=R, exclude=exclude, mode=mode, fit=fit, res=res)


def _one_h3(b):
    g = _H
    yb = pdv.null_outcome(g["mode"], g["y"], g["fit"], g["res"], pdv.perm_indices(len(g["y"]), b))
    return stat_h3(g["X_fc"], g["X9"], yb, g["C"], g["fd"], g["R"], g["exclude"])


def run_test_h3(X_fc, X9, y, C, fd, B, R, exclude, mode, jobs):
    fit = res = None
    if mode == "fl":
        fit, res = pdv.freedman_lane_parts(y, C, X_fc)
    obs = stat_h3(X_fc, X9, y, C, fd, R, exclude)
    args = (X_fc, X9, y, C, fd, R, exclude, mode, fit, res)
    if jobs > 1:
        with Pool(jobs, initializer=_init_h3, initargs=args) as pool:
            nulls = pool.map(_one_h3, range(B), chunksize=max(1, B // (4 * jobs)))
    else:
        _init_h3(*args); nulls = [_one_h3(b) for b in range(B)]
    nd = np.array([z["delta"] for z in nulls])
    return obs, float((1 + np.sum(nd >= obs["delta"])) / (B + 1))


# ----------------------------------------------------------------- CPM mode
def cpm_repeat_fd(X, y, C, fd, repeat):
    n = len(y)
    folds = ac.make_outer_folds(n, repeat)
    yo, po, ref = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)
    npos, nneg = [], []
    for k in range(ac.N_OUTER):
        te, tr = np.where(folds == k)[0], np.where(folds != k)[0]
        yadj = ac.adjust(y, C, tr)
        sd = yadj[tr].std()
        if not np.isfinite(sd) or sd <= 0:
            raise ValueError("adjusted outcome has no variation in a training fold")
        Xtr, Xte = fd_resid(X[tr], fd[tr], X[te], fd[te])
        pred, a, b = cpm.select_and_fit(Xtr, yadj[tr] / sd, Xte)
        yo[te], po[te], ref[te] = yadj[te] / sd, pred, yadj[tr].mean() / sd
        npos.append(a); nneg.append(b)
    if not np.all(np.isfinite(po)):
        raise ValueError("non-finite predictions")
    r = float(np.corrcoef(yo, po)[0, 1])
    return (r if np.isfinite(r) else 0.0), float(ac.pooled_r2(yo, po, ref)), float(np.mean(npos)), float(np.mean(nneg))


def stat_cpm(X, y, C, fd, R):
    o = np.array([cpm_repeat_fd(X, y, C, fd, r) for r in range(R)])
    return dict(r=float(o[:, 0].mean()), r2=float(o[:, 1].mean()), mean_pos_edges=float(o[:, 2].mean()), mean_neg_edges=float(o[:, 3].mean()))


def _init_cpm(X, y, C, fd, R):
    _H.update(X=X, y=y, C=C, fd=fd, R=R)


def _one_cpm(b):
    g = _H
    return stat_cpm(g["X"], g["y"][pdv.perm_indices(len(g["y"]), b)], g["C"], g["fd"], g["R"])["r"]


def run_test_cpm(X, y, C, fd, B, R, jobs):
    obs = stat_cpm(X, y, C, fd, R)
    if jobs > 1:
        with Pool(jobs, initializer=_init_cpm, initargs=(X, y, C, fd, R)) as pool:
            nulls = pool.map(_one_cpm, range(B), chunksize=max(1, B // (4 * jobs)))
    else:
        _init_cpm(X, y, C, fd, R); nulls = [_one_cpm(b) for b in range(B)]
    nulls = np.array(nulls)
    return obs, float((1 + np.sum(nulls >= obs["r"])) / (B + 1)), dict(null_mean=float(nulls.mean()), null_sd=float(nulls.std(ddof=1)),
                                                                          null_q95=float(np.quantile(nulls, 0.95)))


# --------------------------------------------------------------------- main
def run(mode, table, npy, chk, out_f, B, R, jobs, expected_n=864, n_edges=300 * 299 // 2, here=None):
    out_f = Path(out_f)
    if mode not in ("h3", "cpm_nodeconv"):
        print("mode must be h3 or cpm_nodeconv"); sys.exit(1)
    if out_f.exists():
        print(f"ABORT: {out_f} exists. Each mode is run once."); sys.exit(1)
    here = Path(here) if here else Path(__file__).resolve().parent
    files = [here / "analysis_core.py", here / "permutation_driver.py", here / "run_h6b_cpm.py", here / "run_h6a_h3.py"]
    if mode == "cpm_nodeconv":
        files.append(npy)
    verify(files, recorded_hashes(chk))
    cols = ["subject", "sex", "age_band", "mean_fd_all", "pmat24", "dccs"]
    if mode == "h3":
        cols += [f"fc_{p}" for p in FC_ORDER] + [f"ec_{p}" for p in EC_ORDER]
    d = pd.read_csv(table, usecols=cols, dtype={"subject": str})
    if len(d) != expected_n or not np.array_equal(d["subject"].astype(int).values, np.sort(d["subject"].astype(int).values)) or d["subject"].duplicated().any():
        print(f"ABORT: need {expected_n} unique rows in numeric subject order"); sys.exit(1)
    num = d.drop(columns=["subject", "sex", "age_band"])
    if d[["sex", "age_band"]].isna().any().any() or not np.all(np.isfinite(num.to_numpy(float))):
        print("ABORT: missing or non-finite values"); sys.exit(1)
    C = ac.build_covariates(d["sex"], d["age_band"], d["mean_fd_all"], d["pmat24"])
    y, fd = d["dccs"].to_numpy(float), d["mean_fd_all"].to_numpy(float)
    meta = dict(mode=mode, started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs, n=int(len(d)),
                sha256=dict(analysis_core=sha(here / "analysis_core.py"), permutation_driver=sha(here / "permutation_driver.py"),
                            run_h6b_cpm=sha(here / "run_h6b_cpm.py"), run_motion_fdres=sha(__file__), analysis_table=sha(table)))
    if mode == "h3":
        X_fc = d[[f"fc_{p}" for p in FC_ORDER]].to_numpy(float)
        X9 = np.column_stack([X_fc, d[[f"ec_{p}" for p in EC_ORDER]].to_numpy(float)])
        res = dict(meta=meta, analyses={})
        for exclude in (False, True):
            tag = "outliers_excluded" if exclude else "outliers_included"
            t0 = time.time()
            obs, p_reg = run_test_h3(X_fc, X9, y, C, fd, B, R, exclude, "registered", jobs)
            _, p_fl = run_test_h3(X_fc, X9, y, C, fd, B, R, exclude, "fl", jobs)
            res["analyses"][tag] = dict(observed=obs, h3_registered_p=p_reg, h3_freedman_lane_p=p_fl,
                                        h3_pass_registered=bool(p_reg < 0.05 and obs["delta"] >= 0.02), seconds=round(time.time() - t0))
            print(tag, json.dumps(res["analyses"][tag]))
        A = res["analyses"]
        res["decision"] = dict(h3_pass=bool(A["outliers_included"]["h3_pass_registered"] and A["outliers_excluded"]["h3_pass_registered"]),
                               rule="both outlier versions pass (rule of 15.10); reported only, no gate")
    else:
        M = np.load(npy)
        if M.shape != (expected_n, n_edges) or not np.all(np.isfinite(M)):
            print(f"ABORT: need {expected_n} rows and {n_edges} finite edges"); sys.exit(1)
        t0 = time.time()
        obs, p, nul = run_test_cpm(M, y, C, fd, B, R, jobs)
        z, se = np.arctanh(obs["r"]), 1 / np.sqrt(expected_n - 3)
        res = dict(meta=meta, observed=obs, p_one_tailed=p, null=nul, seconds=round(time.time() - t0),
                   ci95_approx=[float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))], benchmark=BENCH,
                   difference_from_benchmark=float(obs["r"] - BENCH), association_present=bool(p < 0.05 and obs["r"] > 0))
        meta["sha256"]["matrix"] = sha(npy)
        print(json.dumps({k: res[k] for k in ("observed", "p_one_tailed", "null", "ci95_approx", "association_present")}, indent=1))
    out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("Wrote", out_f)
    return res


def main():
    if len(sys.argv) != 9:
        print(__doc__); sys.exit(1)
    m, t, npy, chk, out = sys.argv[1:6]
    run(m, t, npy, chk, out, int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]))


if __name__ == "__main__":
    main()
