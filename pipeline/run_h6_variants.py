r"""
run_h6_variants.py  (post-registration; registered robustness items H6(e), motion and sex-stratified; spec Section 15.22)

The H3 test of the primary analysis (Section 15.10) on the PRIMARY (deconvolved, 4-run) features, repeated on a
variant of the sample or of the adjustment set. One variant per call; one single-use output file per variant.
  h6e          the 864 subjects without HCP QC_Issue code A and/or B (`structural_qc_flag`); N = 820 (the registered H6(e) sample)
  motion_drop  all 864, with mean_fd_all removed from the outcome adjustment set (second motion variant of 15.2)
  sex_F        female subjects only (registered sex-stratified sub-analysis)
  sex_M        male subjects only
Everything else is as the primary: outcome DCCS, covariates (sex, age_band, mean_fd_all, pmat24 unless removed, residualised in-fold),
Model 1 = 3 FC edges, Model 2 = FC + 6 EC coefficients, nested ridge CV (analysis_core.py), 1,000 permutations of the
registered null and of the Freedman-Lane companion, 10 CV repeats, outliers included and excluded.
Removing mean_fd_all is done by passing a zero column to analysis_core.build_covariates; its pseudo-inverse residualisation
gives that column a zero coefficient (15.1). In a sex stratum the sex column is constant and is handled the same way.

Reads: subject, sex, age_band, structural_qc_flag, mean_fd_all, pmat24, dccs, the 3 fc_* and 6 ec_* columns of the analysis table.
Usage (repo root, Windows):
  py pipeline\run_h6_variants.py h6e docs\analysis_table_864_fc.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\h6x_h6e_results.json 1000 10 8
Safeguards: aborts if analysis_core.py or permutation_driver.py differs from its recorded SHA-256; aborts if the output exists;
aborts unless N = 864 in numeric subject order; h6e aborts unless exactly 44 subjects are flagged.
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
VARIANTS = ("h6e", "motion_drop", "sex_F", "sex_M")
TRUE, FALSE = {"1", "true", "yes", "y", "1.0"}, {"0", "false", "no", "n", "0.0"}


def parse_flag(col):
    v = col.astype(str).str.strip().str.lower()
    if not set(v) <= TRUE | FALSE:
        raise ValueError(f"unrecognised structural_qc_flag values: {sorted(set(v) - TRUE - FALSE)}")
    return v.isin(TRUE).to_numpy()


def select(d, variant, expected_flagged=44, min_stratum=300):
    """Returns (subset mask, zero_fd flag). Raises on any unexpected count."""
    if variant == "h6e":
        fl = parse_flag(d["structural_qc_flag"])
        if int(fl.sum()) != expected_flagged:
            raise ValueError(f"expected {expected_flagged} flagged subjects, found {int(fl.sum())}")
        return ~fl, False
    if variant == "motion_drop":
        return np.ones(len(d), bool), True
    if variant in ("sex_F", "sex_M"):
        m = (d["sex"] == variant[-1]).to_numpy()
        if int(m.sum()) < min_stratum:
            raise ValueError(f"stratum {variant} has only {int(m.sum())} subjects")
        return m, False
    raise ValueError(f"unknown variant {variant}")


def run(variant, table, chk, out_f, B, R, jobs, expected_n=864, expected_flagged=44, min_stratum=300, here=None):
    out_f = Path(out_f)
    if variant not in VARIANTS:
        print("variant must be one of", VARIANTS); sys.exit(1)
    if out_f.exists():
        print(f"ABORT: {out_f} exists. Each variant is run once."); sys.exit(1)
    here = Path(here) if here else Path(__file__).resolve().parent
    verify([here / "analysis_core.py", here / "permutation_driver.py"], recorded_hashes(chk))
    cols = ["subject", "sex", "age_band", "structural_qc_flag", "mean_fd_all", "pmat24", "dccs"] + \
           [f"fc_{p}" for p in FC_ORDER] + [f"ec_{p}" for p in EC_ORDER]
    d = pd.read_csv(table, usecols=cols, dtype={"subject": str})
    if len(d) != expected_n or not np.array_equal(d["subject"].astype(int).values, np.sort(d["subject"].astype(int).values)):
        print(f"ABORT: need {expected_n} rows in numeric subject order"); sys.exit(1)
    num = d.drop(columns=["subject", "sex", "age_band", "structural_qc_flag"])
    if d[["sex", "age_band", "structural_qc_flag"]].isna().any().any() or not np.all(np.isfinite(num.to_numpy(float))):
        print("ABORT: missing or non-finite values"); sys.exit(1)
    mask, zero_fd = select(d, variant, expected_flagged, min_stratum)
    d = d[mask].reset_index(drop=True)
    fd = np.zeros(len(d)) if zero_fd else d["mean_fd_all"].to_numpy(float)
    C = ac.build_covariates(d["sex"], d["age_band"], fd, d["pmat24"])
    X_fc = d[[f"fc_{p}" for p in FC_ORDER]].to_numpy(float)
    X9 = np.column_stack([X_fc, d[[f"ec_{p}" for p in EC_ORDER]].to_numpy(float)])
    y = d["dccs"].to_numpy(float)
    res = dict(meta=dict(variant=variant, started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs, n=int(len(d)),
                         age_band_counts=d["age_band"].value_counts().to_dict(), sex_counts=d["sex"].value_counts().to_dict(),
                         sha256=dict(analysis_core=sha(here / "analysis_core.py"), permutation_driver=sha(here / "permutation_driver.py"),
                                     run_h6_variants=sha(__file__), analysis_table=sha(table))), analyses={})
    for exclude in (False, True):
        tag = "outliers_excluded" if exclude else "outliers_included"
        t0 = time.time(); a = (X_fc, X9, y, C)
        reg = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="registered", n_jobs=jobs)
        fl = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="fl", n_jobs=jobs)
        ob = reg["observed"]
        res["analyses"][tag] = dict(observed=ob, h3_registered_p=reg["p_delta"], h3_freedman_lane_p=fl["p_delta"], h2_p=reg["p_r"],
                                    h3_criterion_delta_ge_0p02=bool(ob["delta"] >= 0.02),
                                    h3_pass_registered=bool(reg["p_delta"] < 0.05 and ob["delta"] >= 0.02),
                                    lambda_edges=edge_shares(*a, R, exclude), seconds=round(time.time() - t0))
        print(variant, tag, json.dumps({k: res["analyses"][tag][k] for k in
              ("observed", "h3_registered_p", "h3_freedman_lane_p", "h2_p", "h3_pass_registered")}))
    A = res["analyses"]
    res["decision"] = dict(h3_pass=bool(A["outliers_included"]["h3_pass_registered"] and A["outliers_excluded"]["h3_pass_registered"]),
                           rule="both outlier versions pass (rule of 15.10); reported only, no gate")
    out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("\nDECISION:", json.dumps(res["decision"])); print("Wrote", out_f)
    return res


def main():
    if len(sys.argv) != 8:
        print(__doc__); sys.exit(1)
    v, t, chk, out = sys.argv[1:5]
    run(v, t, chk, out, int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]))


if __name__ == "__main__":
    main()
