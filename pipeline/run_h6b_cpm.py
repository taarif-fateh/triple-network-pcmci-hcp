r"""
run_h6b_cpm.py  (post-registration; registered robustness item H6(b), parcel-level FC arm; spec Section 15.21)

Connectome-based predictive modelling on the 145 triple-network parcels (SN 39, FPCN 48, DMN 58): 10,440
Fisher-z FC edges of the deconvolved parcel series over the 4,800 frames (make_h6_features.py).
Outcome DCCS, covariates sex, age_band, mean_fd_all, pmat24, residualised in-fold (analysis_core.adjust).
Per outer fold (10-fold; fold assignment analysis_core.make_outer_folds, repeats 0..R-1):
  1. edges whose Pearson correlation with the training-row adjusted outcome has two-tailed p < 0.01
     (training rows only) are split into positive and negative sets
  2. features: sum of the positive-set edges and sum of the negative-set edges, per subject
  3. OLS (intercept + the two sums; an empty set contributes a zero column) on training rows, predict test rows
Statistic: pooled out-of-fold Pearson r between held-out adjusted outcome and prediction, and pooled R^2
(analysis_core.pooled_r2), each averaged over R repeats. Null: raw outcome permuted across subjects,
permutation b uses permutation_driver.perm_indices(n, b); p = (1 + #{null >= observed}) / (B + 1), one-tailed on r.
Outliers: included only (the registered +-3 SD / Cook's D screens act on a handful of features and do not
carry over to 10,440 edges; stated in 15.21). No EC arm at parcel level (15.21).

Usage (repo root, Windows):
  py pipeline\run_h6b_cpm.py docs\analysis_table_864_fc.csv docs\session_fc_864.csv E:\HCP\h6b\parcel_fc_864.npy docs\POST_REGISTRATION_CHECKSUMS.txt docs\h6b_cpm_results.json 1000 10 8
Safeguards: aborts if analysis_core.py, permutation_driver.py, the session csv or the npy differs from its recorded
SHA-256; aborts if the output exists; aborts unless the csv and npy hold the table's 864 subjects (row order is
checked through the csv's subject column).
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
from scipy import stats

import analysis_core as ac
import permutation_driver as pdv
from run_h6a_h3 import sha, recorded_hashes, verify

P_EDGE = 0.01
_G = {}


def select_and_fit(Xtr, ytr, Xte):
    """CPM step on training rows; returns predictions for Xte (in the units of ytr)."""
    n = len(ytr)
    Xc = Xtr - Xtr.mean(0)
    yc = ytr - ytr.mean()
    sx = np.sqrt((Xc ** 2).sum(0)); sy = np.sqrt((yc ** 2).sum())
    if sy <= 0 or np.any(sx <= 0) or not np.all(np.isfinite(sx)):
        raise ValueError("zero-variance outcome or edge in a training partition")
    r = (Xc.T @ yc) / (sx * sy)
    r = np.clip(r, -1 + 1e-12, 1 - 1e-12)
    t = r * np.sqrt((n - 2) / (1 - r ** 2))
    p = 2 * stats.t.sf(np.abs(t), n - 2)
    pos, neg = (r > 0) & (p < P_EDGE), (r < 0) & (p < P_EDGE)
    def feats(X):
        return np.column_stack([X[:, pos].sum(1) if pos.any() else np.zeros(len(X)),
                                X[:, neg].sum(1) if neg.any() else np.zeros(len(X))])
    F = feats(Xtr)
    D = np.column_stack([np.ones(n), F])
    beta = np.linalg.pinv(D) @ ytr
    return np.column_stack([np.ones(len(Xte)), feats(Xte)]) @ beta, int(pos.sum()), int(neg.sum())


def cpm_repeat(X, y, C, repeat):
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
        pred, a, b = select_and_fit(X[tr], yadj[tr] / sd, X[te])
        yo[te], po[te], ref[te] = yadj[te] / sd, pred, yadj[tr].mean() / sd
        npos.append(a); nneg.append(b)
    if not np.all(np.isfinite(po)):
        raise ValueError("non-finite predictions")
    r = float(np.corrcoef(yo, po)[0, 1])
    if not np.isfinite(r):
        r = 0.0      # constant predictions (no edge selected anywhere): no association
    return r, float(ac.pooled_r2(yo, po, ref)), float(np.mean(npos)), float(np.mean(nneg))


def statistic(X, y, C, R):
    out = np.array([cpm_repeat(X, y, C, r) for r in range(R)])
    return dict(r=float(out[:, 0].mean()), r2=float(out[:, 1].mean()),
                mean_pos_edges=float(out[:, 2].mean()), mean_neg_edges=float(out[:, 3].mean()))


def _init(X, y, C, R):
    _G.update(X=X, y=y, C=C, R=R)


def _one(b):
    g = _G
    return statistic(g["X"], g["y"][pdv.perm_indices(len(g["y"]), b)], g["C"], g["R"])["r"]


def run_test(X, y, C, B, R, jobs):
    obs = statistic(X, y, C, R)
    if jobs > 1:
        with Pool(jobs, initializer=_init, initargs=(X, y, C, R)) as pool:
            nulls = pool.map(_one, range(B), chunksize=max(1, B // (4 * jobs)))
    else:
        _init(X, y, C, R); nulls = [_one(b) for b in range(B)]
    nulls = np.array(nulls)
    return obs, float((1 + np.sum(nulls >= obs["r"])) / (B + 1)), dict(null_mean=float(nulls.mean()), null_sd=float(nulls.std(ddof=1)),
                                                                          null_q95=float(np.quantile(nulls, 0.95)))


def load(table, fc_csv, npy, expected_n):
    d = pd.read_csv(table, usecols=["subject", "sex", "age_band", "mean_fd_all", "pmat24", "dccs"], dtype={"subject": str})
    s = pd.read_csv(fc_csv, usecols=["subject"], dtype={"subject": str})["subject"].tolist()
    M = np.load(npy)
    if len(d) != expected_n or d["subject"].duplicated().any() or M.shape[0] != expected_n or len(s) != expected_n:
        print(f"ABORT: need {expected_n} unique subjects in the table, the csv and the npy"); sys.exit(1)
    if set(s) != set(d.subject) or M.shape[1] != 145 * 144 // 2 or not np.all(np.isfinite(M)):
        print("ABORT: subject sets differ or the parcel FC matrix is malformed"); sys.exit(1)
    M = pd.DataFrame(M, index=s).loc[d["subject"]].to_numpy()          # align rows to the table
    d = d.reset_index(drop=True)
    order = d["subject"].astype(int).to_numpy()
    srt = np.argsort(order, kind="stable")
    d, M = d.iloc[srt].reset_index(drop=True), M[srt]
    num = d.drop(columns=["subject", "sex", "age_band"])
    if d[["sex", "age_band"]].isna().any().any() or not np.all(np.isfinite(num.to_numpy(float))):
        print("ABORT: missing or non-finite values"); sys.exit(1)
    return d, M


def run(table, fc_csv, npy, chk, out_f, B, R, jobs, expected_n=864, here=None):
    out_f = Path(out_f)
    if out_f.exists():
        print(f"ABORT: {out_f} exists. The H6(b) run is made once."); sys.exit(1)
    here = Path(here) if here else Path(__file__).resolve().parent
    verify([here / "analysis_core.py", here / "permutation_driver.py", fc_csv, npy], recorded_hashes(chk))
    d, M = load(table, fc_csv, npy, expected_n)
    C = ac.build_covariates(d["sex"], d["age_band"], d["mean_fd_all"], d["pmat24"])
    y = d["dccs"].to_numpy(float)
    t0 = time.time()
    obs, p, nul = run_test(M, y, C, B, R, jobs)
    res = dict(meta=dict(started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs, n=int(len(d)), edges=int(M.shape[1]),
                         p_edge=P_EDGE, sha256=dict(analysis_core=sha(here / "analysis_core.py"),
                                                    permutation_driver=sha(here / "permutation_driver.py"),
                                                    run_h6b_cpm=sha(__file__), session_csv=sha(fc_csv), parcel_npy=sha(npy),
                                                    analysis_table=sha(table))),
               observed=obs, p_one_tailed=p, null=nul, seconds=round(time.time() - t0),
               criterion="positive out-of-sample r with permutation p < 0.05 (the H2 criterion applied to the parcel-level model)",
               h6b_h2_type_pass=bool(p < 0.05 and obs["r"] > 0))
    out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps({k: res[k] for k in ("observed", "p_one_tailed", "null", "h6b_h2_type_pass")}, indent=1)); print("Wrote", out_f)
    return res


def main():
    if len(sys.argv) != 9:
        print(__doc__); sys.exit(1)
    t, fc, npy, chk, out = sys.argv[1:6]
    run(t, fc, npy, chk, out, int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]))


if __name__ == "__main__":
    main()
