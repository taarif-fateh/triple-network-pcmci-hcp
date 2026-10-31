r"""
run_h6c_h3.py  (post-registration; registered robustness item H6(c), H3 only; spec Section 15.21)

The H3 test of the primary analysis (Section 15.10) run separately on REST1-only and on REST2-only data.
Per session: Model 1 = the 3 network FC edges over that session's 2,400 frames; Model 2 = those edges + the
6 frozen min-p selected EC coefficients of that session's PCMCI (qc_fixed_lag_diagnostic.py); outcome DCCS;
covariates sex, age_band, pmat24 and the SAME session's mean FD (mean_fd_REST1 or mean_fd_REST2);
sample N = 864; nested ridge CV (analysis_core.py); 1,000 permutations of the registered null and of the
Freedman-Lane companion; 10 CV repeats; outliers included and excluded. The concatenated 4-run result is the
primary analysis (15.17) and is not rerun. Not run: H2, H4, H5, halves.

Reads: analysis table (subject, sex, age_band, mean_fd_REST1, mean_fd_REST2, pmat24, dccs); session FC from
docs\session_fc_864.csv (make_h6_features.py); EC from docs\qc_fixed_lag_report_subjects.csv (sel_*__s1/__s2).

Usage (repo root, Windows):
  py pipeline\run_h6c_h3.py docs\analysis_table_864_fc.csv docs\session_fc_864.csv docs\qc_fixed_lag_report_subjects.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\h6c_h3_results.json 1000 10 8

Safeguards: aborts if analysis_core.py, permutation_driver.py or either feature file differs from its recorded
SHA-256; aborts if the output exists (made once); aborts unless the three files hold the same 864 subjects.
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
import permutation_driver as pdv
from run_h6a_h3 import sha, recorded_hashes, verify, edge_shares

EC_ORDER = ["SN_FPCN", "SN_DMN", "FPCN_SN", "FPCN_DMN", "DMN_SN", "DMN_FPCN"]
FC_ORDER = ["SN_FPCN", "FPCN_DMN", "SN_DMN"]


def load(table, fc_csv, ec_csv, expected_n):
    d = pd.read_csv(table, usecols=["subject", "sex", "age_band", "mean_fd_REST1", "mean_fd_REST2", "pmat24", "dccs"],
                    dtype={"subject": str})
    fc = pd.read_csv(fc_csv, usecols=["subject"] + [f"fc_{p}__s{s}" for p in FC_ORDER for s in (1, 2)], dtype={"subject": str})
    ec = pd.read_csv(ec_csv, usecols=["subject"] + [f"sel_{p}__s{s}" for p in EC_ORDER for s in (1, 2)], dtype={"subject": str})
    for x in (d, fc, ec):
        if x["subject"].duplicated().any():
            print("ABORT: duplicate subjects"); sys.exit(1)
    if len(d) != expected_n or set(d.subject) != set(fc.subject) or set(d.subject) != set(ec.subject) or len(fc) != expected_n or len(ec) != expected_n:
        print(f"ABORT: need the same {expected_n} subjects in all three files (the diagnostic file must hold exactly these)"); sys.exit(1)
    d = d.merge(fc, on="subject", validate="one_to_one").merge(ec, on="subject", validate="one_to_one")
    d = d.sort_values("subject", key=lambda s: s.astype(int)).reset_index(drop=True)
    num = d.drop(columns=["subject", "sex", "age_band"])
    if d[["sex", "age_band"]].isna().any().any() or not np.all(np.isfinite(num.to_numpy(float))):
        print("ABORT: missing or non-finite values"); sys.exit(1)
    return d


def run(table, fc_csv, ec_csv, chk, out_f, B, R, jobs, expected_n=864, here=None):
    out_f = Path(out_f)
    if out_f.exists():
        print(f"ABORT: {out_f} exists. The H6(c) run is made once."); sys.exit(1)
    here = Path(here) if here else Path(__file__).resolve().parent
    verify([here / "analysis_core.py", here / "permutation_driver.py", fc_csv, ec_csv], recorded_hashes(chk))
    d = load(table, fc_csv, ec_csv, expected_n)
    y = d["dccs"].to_numpy(float)
    res = dict(meta=dict(started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs, n=int(len(d)),
                         sha256=dict(analysis_core=sha(here / "analysis_core.py"),
                                     permutation_driver=sha(here / "permutation_driver.py"),
                                     run_h6c_h3=sha(__file__), session_fc=sha(fc_csv), session_ec=sha(ec_csv),
                                     analysis_table=sha(table))), analyses={})
    for s in (1, 2):
        C = ac.build_covariates(d["sex"], d["age_band"], d[f"mean_fd_REST{s}"], d["pmat24"])
        X_fc = d[[f"fc_{p}__s{s}" for p in FC_ORDER]].to_numpy(float)
        X9 = np.column_stack([X_fc, d[[f"sel_{p}__s{s}" for p in EC_ORDER]].to_numpy(float)])
        for exclude in (False, True):
            tag = f"REST{s}|{'outliers_excluded' if exclude else 'outliers_included'}"
            t0 = time.time()
            a = (X_fc, X9, y, C)
            reg = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="registered", n_jobs=jobs)
            fl = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="fl", n_jobs=jobs)
            ob = reg["observed"]
            res["analyses"][tag] = dict(
                observed=ob, h3_registered_p=reg["p_delta"], h3_freedman_lane_p=fl["p_delta"], h2_p=reg["p_r"],
                h3_criterion_delta_ge_0p02=bool(ob["delta"] >= 0.02),
                h3_pass_registered=bool(reg["p_delta"] < 0.05 and ob["delta"] >= 0.02),
                lambda_edges=edge_shares(*a, R, exclude), seconds=round(time.time() - t0))
            print(tag, json.dumps({k: res["analyses"][tag][k] for k in
                  ("observed", "h3_registered_p", "h3_freedman_lane_p", "h2_p", "h3_pass_registered")}))
    A = res["analyses"]
    res["decision"] = {f"REST{s}_h3_pass": bool(A[f"REST{s}|outliers_included"]["h3_pass_registered"] and
                                                 A[f"REST{s}|outliers_excluded"]["h3_pass_registered"]) for s in (1, 2)}
    res["decision"]["rule"] = "per session, both outlier versions pass (same rule as 15.10); reported only, no gate"
    out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("\nDECISION:", json.dumps(res["decision"])); print("Wrote", out_f)
    return res


def main():
    if len(sys.argv) != 9:
        print(__doc__); sys.exit(1)
    t, fc, ec, chk, out = sys.argv[1:6]
    run(t, fc, ec, chk, out, int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]))


if __name__ == "__main__":
    main()
