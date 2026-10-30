r"""
run_h6a_h3.py  (post-registration; registered robustness item H6(a), H3 only; spec Section 15.20)

The H3 test of the primary analysis (Section 15.10), repeated with FC and EC recomputed from the
NO-DECONVOLUTION network series. Everything else is unchanged: sample (N = 864), outcome (DCCS), covariates
(sex, age_band, mean_fd_all, pmat24; residualised in-fold), nested ridge CV (analysis_core.py), 1,000
permutations of the registered null and of the Freedman-Lane companion, 10 CV repeats, outliers included and
excluded. Model 1 = the 3 no-deconvolution FC edges; Model 2 = those edges + the 6 no-deconvolution EC
coefficients (the 4,800-frame frozen min-p selected coefficients). Not run: H2, H4, H5, the split halves.

Reads: from the analysis table subject, sex, age_band, mean_fd_all, pmat24, dccs; the features from
docs\nodeconv_fc_864.csv (made by make_nodeconv_fc.py) and docs\nodeconv_all_report_subjects.csv
(ec_* columns). No deconvolved feature is used.

Usage (repo root, Windows):
  py pipeline\run_h6a_h3.py docs\analysis_table_864_fc.csv docs\nodeconv_fc_864.csv docs\nodeconv_all_report_subjects.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\h6a_h3_results.json 1000 10 8

Safeguards: aborts if analysis_core.py, permutation_driver.py or either feature file differs from its recorded
SHA-256; aborts if the output exists (the run is made once; a rerun is logged in the spec first); aborts unless
the three files hold the same 864 subjects.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import hashlib
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

import analysis_core as ac
import permutation_driver as pdv

EC_ORDER = ["SN_FPCN", "SN_DMN", "FPCN_SN", "FPCN_DMN", "DMN_SN", "DMN_FPCN"]
FC_ORDER = ["SN_FPCN", "FPCN_DMN", "SN_DMN"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def recorded_hashes(path):
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        m = re.search(r"\b([0-9a-fA-F]{64})\b", line)
        if not m:
            continue
        rest = (line[:m.start()] + " " + line[m.end():]).strip()
        name = re.split(r"[\\/]", rest.split()[-1])[-1] if rest else ""
        out[name.lower()] = m.group(1).lower()
    return out


def verify(files, rec):
    bad = []
    for f in files:
        key = Path(f).name.lower()
        if key not in rec:
            bad.append(f"{key}: no recorded hash")
        elif sha(f) != rec[key]:
            bad.append(f"{key}: hash differs from the recorded value")
    if bad:
        print("ABORT: frozen-file check failed:\n  " + "\n  ".join(bad)); sys.exit(1)


def edge_shares(X_fc, X_all, y, C, R, exclude):
    out = {}
    for tag in ("1", "2"):
        lam, drop = [], []
        for r in range(R):
            res = ac.run_cv(X_fc, X_all, y, C, r, exclude)
            lam += res["lam" + tag]; drop += res["drop"]
        lam = np.array(lam)
        out["model" + tag] = dict(lower_edge=float(np.mean(lam == 0)),
                                  upper_edge=float(np.mean(lam == len(ac.LAMBDAS) - 1)),
                                  between=float(np.mean((lam > 0) & (lam < len(ac.LAMBDAS) - 1))))
    out["mean_drop_share"] = float(np.mean(drop))
    return out


def load(table, fc_csv, ec_csv, expected_n):
    d = pd.read_csv(table, usecols=["subject", "sex", "age_band", "mean_fd_all", "pmat24", "dccs"], dtype={"subject": str})
    fc = pd.read_csv(fc_csv, usecols=["subject"] + [f"fc_{p}" for p in FC_ORDER], dtype={"subject": str})
    ec = pd.read_csv(ec_csv, usecols=["subject"] + [f"ec_{p}" for p in EC_ORDER], dtype={"subject": str})
    for x in (d, fc, ec):
        if len(x) != expected_n or x["subject"].duplicated().any():
            print(f"ABORT: need {expected_n} unique subjects in each file"); sys.exit(1)
    if set(d.subject) != set(fc.subject) or set(d.subject) != set(ec.subject):
        print("ABORT: the three files hold different subjects"); sys.exit(1)
    d = d.merge(fc, on="subject", validate="one_to_one").merge(ec, on="subject", validate="one_to_one")
    d = d.sort_values("subject", key=lambda s: s.astype(int)).reset_index(drop=True)
    num = d.drop(columns=["subject", "sex", "age_band"])
    if d[["sex", "age_band"]].isna().any().any() or num.isna().any().any() or not np.all(np.isfinite(num.to_numpy(float))):
        print("ABORT: missing or non-finite values"); sys.exit(1)
    return d


def run(table, fc_csv, ec_csv, chk, out_f, B, R, jobs, expected_n=864, here=None):
    out_f = Path(out_f)
    if out_f.exists():
        print(f"ABORT: {out_f} exists. The H6(a) run is made once."); sys.exit(1)
    here = Path(here) if here else Path(__file__).resolve().parent
    verify([here / "analysis_core.py", here / "permutation_driver.py", fc_csv, ec_csv], recorded_hashes(chk))
    d = load(table, fc_csv, ec_csv, expected_n)
    C = ac.build_covariates(d["sex"], d["age_band"], d["mean_fd_all"], d["pmat24"])
    X_fc = d[[f"fc_{p}" for p in FC_ORDER]].to_numpy(float)
    X9 = np.column_stack([X_fc, d[[f"ec_{p}" for p in EC_ORDER]].to_numpy(float)])
    y = d["dccs"].to_numpy(float)
    res = dict(meta=dict(started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs, n=int(len(d)),
                         sha256=dict(analysis_core=sha(here / "analysis_core.py"),
                                     permutation_driver=sha(here / "permutation_driver.py"),
                                     run_h6a_h3=sha(__file__), nodeconv_fc=sha(fc_csv), nodeconv_ec=sha(ec_csv),
                                     analysis_table=sha(table))), analyses={})
    for exclude in (False, True):
        tag = "outliers_excluded" if exclude else "outliers_included"
        t0 = time.time()
        a = (X_fc, X9, y, C)
        reg = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="registered", n_jobs=jobs)
        fl = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="fl", n_jobs=jobs)
        ob = reg["observed"]
        res["analyses"][tag] = dict(
            observed=ob, h3_registered_p=reg["p_delta"], h3_freedman_lane_p=fl["p_delta"],
            h3_criterion_delta_ge_0p02=bool(ob["delta"] >= 0.02),
            h3_pass_registered=bool(reg["p_delta"] < 0.05 and ob["delta"] >= 0.02),
            lambda_edges=edge_shares(*a, R, exclude), seconds=round(time.time() - t0))
        print(tag, json.dumps({k: res["analyses"][tag][k] for k in
              ("observed", "h3_registered_p", "h3_freedman_lane_p", "h3_pass_registered")}))
    inc, exc = res["analyses"]["outliers_included"], res["analyses"]["outliers_excluded"]
    res["decision"] = dict(
        h6a_h3_pass=bool(inc["h3_pass_registered"] and exc["h3_pass_registered"]),
        rule="both outlier versions pass on N=864 (same rule as the primary gate, 15.10)",
        freedman_lane_both_below_0p05=bool(inc["h3_freedman_lane_p"] < 0.05 and exc["h3_freedman_lane_p"] < 0.05),
        primary_gate_unchanged="the primary H3 gate of 15.17 stays closed whatever this result is")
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
