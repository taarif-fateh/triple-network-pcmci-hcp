r"""
run_fourier_h3.py  (post-registration; Wiener-versus-Fourier comparison, H3 only; spec Section 15.25, Stage 2)

The H3 test of the primary analysis (Section 15.10) with FC and EC from the Fourier-deconvolved network series. Sample N = 864; outcome DCCS;
covariates sex, age_band, mean_fd_all, pmat24 (residualised in-fold); Model 1 = the 3 Fourier FC edges, Model 2 = those + the 6 Fourier EC
coefficients (the 4,800-frame frozen min-p selected coefficients); nested ridge CV (analysis_core.py); 1,000 permutations of the registered null
and of the Freedman-Lane companion; 10 CV repeats; outliers included and excluded. Not run: H2, H4, H5, the halves.
Features come from one CSV written by run_fourier_variant.py in mode 'all' (columns subject, fc_*, ec_*).

Usage (repo root, Windows):
  py pipeline\run_fourier_h3.py docs\analysis_table_864_fc.csv docs\fourier_all_report_subjects.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\fourier_h3_results.json 1000 10 8
Safeguards: aborts if analysis_core.py, permutation_driver.py, run_h6a_h3.py (whose loader is used) or the feature file differs from its recorded
SHA-256; aborts if the output exists; aborts unless the files hold the same 864 subjects.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from pathlib import Path

import numpy as np

import analysis_core as ac
import permutation_driver as pdv
from run_h6a_h3 import sha, recorded_hashes, verify, edge_shares, load, FC_ORDER, EC_ORDER


def run(table, feat_csv, chk, out_f, B, R, jobs, expected_n=864, here=None):
    out_f = Path(out_f)
    if out_f.exists():
        print(f"ABORT: {out_f} exists. The Fourier H3 run is made once."); sys.exit(1)
    here = Path(here) if here else Path(__file__).resolve().parent
    verify([here / "analysis_core.py", here / "permutation_driver.py", here / "run_h6a_h3.py", feat_csv], recorded_hashes(chk))
    d = load(table, feat_csv, feat_csv, expected_n)
    C = ac.build_covariates(d["sex"], d["age_band"], d["mean_fd_all"], d["pmat24"])
    X_fc = d[[f"fc_{p}" for p in FC_ORDER]].to_numpy(float)
    X9 = np.column_stack([X_fc, d[[f"ec_{p}" for p in EC_ORDER]].to_numpy(float)])
    y = d["dccs"].to_numpy(float)
    res = dict(meta=dict(started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs, n=int(len(d)),
                         sha256=dict(analysis_core=sha(here / "analysis_core.py"), permutation_driver=sha(here / "permutation_driver.py"),
                                     run_h6a_h3=sha(here / "run_h6a_h3.py"), run_fourier_h3=sha(__file__), features=sha(feat_csv), analysis_table=sha(table))),
               analyses={})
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
        print(tag, json.dumps({k: res["analyses"][tag][k] for k in ("observed", "h3_registered_p", "h3_freedman_lane_p", "h2_p", "h3_pass_registered")}))
    A = res["analyses"]
    res["decision"] = dict(fourier_h3_pass=bool(A["outliers_included"]["h3_pass_registered"] and A["outliers_excluded"]["h3_pass_registered"]),
                           rule="both outlier versions pass (rule of 15.10); reported only, no gate",
                           primary_gate_unchanged="the primary H3 gate of 15.17 stays closed whatever this result is")
    out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("\nDECISION:", json.dumps(res["decision"])); print("Wrote", out_f)
    return res


def main():
    if len(sys.argv) != 8:
        print(__doc__); sys.exit(1)
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]))


if __name__ == "__main__":
    main()
