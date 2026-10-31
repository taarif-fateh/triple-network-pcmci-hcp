r"""
run_cpm_whole.py  (post-registration; registered whole-connectome CPM replication check; spec Section 15.23)

CPM (the implementation of run_h6b_cpm.py, imported unchanged: p < 0.01 edge selection inside each training fold,
positive-set and negative-set edge sums, OLS, pooled out-of-fold r, 10-fold CV, 10 repeats, registered permutation null with
1,000 permutations) applied to ALL 300-parcel edges (44,850), for DCCS with the registered covariates residualised in-fold.
One arm per call: `deconv` (the pipeline's deconvolved parcel series) or `nodeconv` (z-scored raw parcellated BOLD, the series of
15.19). The matrix is held as float32. Benchmark: Qu et al. (2025), r about 0.14-0.15 (resting state, DCCS).
Reported: observed r, permutation p, null summary, approximate 95% CI of r (Fisher z, n = 864; it ignores the dependence
between CV folds and is narrower than the true interval) and the difference from 0.145.

Usage (repo root, Windows):
  py pipeline\run_cpm_whole.py deconv docs\analysis_table_864_fc.csv E:\HCP\h6b\wholebrain_fc_deconv.npy docs\POST_REGISTRATION_CHECKSUMS.txt docs\cpm_whole_deconv_results.json 1000 10 4
Safeguards: aborts if analysis_core.py, permutation_driver.py, run_h6b_cpm.py or the matrix differs from its recorded SHA-256;
aborts if the output exists; aborts unless the matrix has 864 rows and 44,850 columns.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

import analysis_core as ac
import run_h6b_cpm as cpm
from run_h6a_h3 import sha, recorded_hashes, verify

BENCH = 0.145
ARMS = ("deconv", "nodeconv")


def run(arm, table, npy, chk, out_f, B, R, jobs, expected_n=864, n_edges=300 * 299 // 2, here=None):
    out_f = Path(out_f)
    if arm not in ARMS:
        print("arm must be one of", ARMS); sys.exit(1)
    if out_f.exists():
        print(f"ABORT: {out_f} exists. Each arm is run once."); sys.exit(1)
    here = Path(here) if here else Path(__file__).resolve().parent
    verify([here / "analysis_core.py", here / "permutation_driver.py", here / "run_h6b_cpm.py", npy], recorded_hashes(chk))
    d = pd.read_csv(table, usecols=["subject", "sex", "age_band", "mean_fd_all", "pmat24", "dccs"], dtype={"subject": str})
    M = np.load(npy)
    if len(d) != expected_n or M.shape != (expected_n, n_edges) or not np.all(np.isfinite(M)):
        print(f"ABORT: need {expected_n} rows and {n_edges} finite edges"); sys.exit(1)
    if not np.array_equal(d["subject"].astype(int).values, np.sort(d["subject"].astype(int).values)) or d["subject"].duplicated().any():
        print("ABORT: table rows are not in numeric subject order"); sys.exit(1)
    num = d.drop(columns=["subject", "sex", "age_band"])
    if d[["sex", "age_band"]].isna().any().any() or not np.all(np.isfinite(num.to_numpy(float))):
        print("ABORT: missing or non-finite values"); sys.exit(1)
    C = ac.build_covariates(d["sex"], d["age_band"], d["mean_fd_all"], d["pmat24"])
    y = d["dccs"].to_numpy(float)
    t0 = time.time()
    obs, p, nul = cpm.run_test(M, y, C, B, R, jobs)
    z, se = np.arctanh(obs["r"]), 1 / np.sqrt(expected_n - 3)
    res = dict(meta=dict(arm=arm, started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs, n=int(len(d)), edges=int(M.shape[1]),
                         dtype=str(M.dtype), p_edge=cpm.P_EDGE,
                         sha256=dict(analysis_core=sha(here / "analysis_core.py"), permutation_driver=sha(here / "permutation_driver.py"),
                                     run_h6b_cpm=sha(here / "run_h6b_cpm.py"), run_cpm_whole=sha(__file__), matrix=sha(npy), analysis_table=sha(table))),
               observed=obs, p_one_tailed=p, null=nul, seconds=round(time.time() - t0),
               ci95_approx=[float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))], benchmark=BENCH,
               difference_from_benchmark=float(obs["r"] - BENCH),
               ci_contains_benchmark=bool(np.tanh(z - 1.96 * se) <= BENCH <= np.tanh(z + 1.96 * se)),
               association_present=bool(p < 0.05 and obs["r"] > 0))
    out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps({k: res[k] for k in ("observed", "p_one_tailed", "null", "ci95_approx", "difference_from_benchmark",
                                           "ci_contains_benchmark", "association_present")}, indent=1)); print("Wrote", out_f)
    return res


def main():
    if len(sys.argv) != 9:
        print(__doc__); sys.exit(1)
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]))


if __name__ == "__main__":
    main()
