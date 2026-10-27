r"""
run_h2_h3.py  (post-registration; THE confirmatory H2/H3 run; spec Sections 15.3-15.10)

Runs, for the full sample (N = 864) and for Split-Half A and B, each with outliers
included and outliers excluded (15.6):
  * observed Model 1 / Model 2 statistics (mean over R CV repeats): R2, delta R2, Pearson r
  * registered permutation null (raw DCCS permuted) and Freedman-Lane companion,
    B permutations each  ->  p for H3 (delta R2) and H2 (r), one-tailed
  * lambda-edge shares (lower, upper, in between) per model and the outlier drop share
Then evaluates the gate of 15.10 on the full sample and writes ONE results file.

Reads: subject, sex, age_band, mean_fd_all, pmat24, dccs, the 3 fc_* and 6 ec_* columns.
Does not read flanker or wm_2bk_acc (H5 is a separate script).

Usage (from the repo root, Windows; threads are pinned to 1 inside this script):
  py pipeline\run_h2_h3.py docs\analysis_table_864_fc.csv docs\split_halves.txt docs\POST_REGISTRATION_CHECKSUMS.txt docs\h2_h3_results.json 1000 10 8

Safeguards: aborts if the SHA-256 of analysis_core.py, permutation_driver.py or the split
file differs from the value recorded in the checksum file; aborts if the output file exists
(the confirmatory run is made once; any rerun is logged in spec Section 15 first);
aborts unless N = 864 and rows are in numeric subject order.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"          # one BLAS thread per process; avoids oversubscription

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
        print("ABORT: frozen-file check failed:\n  " + "\n  ".join(bad))
        sys.exit(1)


def edge_shares(X_fc, X_all, y, C, R, exclude):
    out = {}
    for tag in ("1", "2"):
        lam = []
        drop = []
        for r in range(R):
            res = ac.run_cv(X_fc, X_all, y, C, r, exclude)
            lam += res["lam" + tag]
            drop += res["drop"]
        lam = np.array(lam)
        out["model" + tag] = dict(lower_edge=float(np.mean(lam == 0)),
                                  upper_edge=float(np.mean(lam == len(ac.LAMBDAS) - 1)),
                                  between=float(np.mean((lam > 0) & (lam < len(ac.LAMBDAS) - 1))))
    out["mean_drop_share"] = float(np.mean(drop))
    return out


def main():
    if len(sys.argv) != 8:
        print(__doc__); sys.exit(1)
    table, split_f, chk_f, out_f = map(Path, sys.argv[1:5])
    B, R, jobs = int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    if out_f.exists():
        print(f"ABORT: {out_f} exists. The confirmatory run is made once."); sys.exit(1)
    rec = recorded_hashes(chk_f)
    here = Path(__file__).resolve().parent
    verify([here / "analysis_core.py", here / "permutation_driver.py", split_f], rec)

    cols = ["subject", "sex", "age_band", "mean_fd_all", "pmat24", "dccs"] + \
           [f"fc_{p}" for p in FC_ORDER] + [f"ec_{p}" for p in EC_ORDER]
    d = pd.read_csv(table, usecols=cols, dtype={"subject": str})
    sp = pd.read_csv(split_f, sep=" ", dtype=str)
    if len(d) != 864 or not np.array_equal(d["subject"].astype(int).values, np.sort(d["subject"].astype(int).values)):
        print("ABORT: need 864 rows in numeric subject order"); sys.exit(1)
    d = d.merge(sp, on="subject", how="left", validate="one_to_one")
    if d["half"].isna().any() or set(d["half"]) != {"A", "B"}:
        print("ABORT: split file does not match the table"); sys.exit(1)
    d = d.sort_values("subject", key=lambda s: s.astype(int)).reset_index(drop=True)

    C_all = ac.build_covariates(d["sex"], d["age_band"], d["mean_fd_all"], d["pmat24"])
    X_fc_all = d[[f"fc_{p}" for p in FC_ORDER]].to_numpy(float)
    X9_all = np.column_stack([X_fc_all, d[[f"ec_{p}" for p in EC_ORDER]].to_numpy(float)])
    y_all = d["dccs"].to_numpy(float)

    samples = {"full": np.ones(len(d), bool), "A": (d["half"] == "A").to_numpy(),
               "B": (d["half"] == "B").to_numpy()}
    results = dict(meta=dict(
        started=time.strftime("%Y-%m-%d %H:%M:%S"), B=B, repeats=R, jobs=jobs,
        grid=[float(ac.LAMBDAS[0]), float(ac.LAMBDAS[-1]), len(ac.LAMBDAS)],
        sha256=dict(analysis_core=sha(here / "analysis_core.py"),
                    permutation_driver=sha(here / "permutation_driver.py"),
                    run_h2_h3=sha(__file__), analysis_table=sha(table), split_file=sha(split_f))),
        analyses={})
    for name, m in samples.items():
        for exclude in (False, True):
            tag = f"{name}|{'outliers_excluded' if exclude else 'outliers_included'}"
            t = time.time()
            a = (X_fc_all[m], X9_all[m], y_all[m], C_all[m])
            reg = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="registered", n_jobs=jobs)
            fl = pdv.run_test(*a, B=B, repeats=R, exclude=exclude, mode="fl", n_jobs=jobs)
            ob = reg["observed"]
            results["analyses"][tag] = dict(
                n=int(m.sum()), observed=ob,
                h3_registered_p=reg["p_delta"], h3_freedman_lane_p=fl["p_delta"],
                h2_p=reg["p_r"], h3_criterion_delta_ge_0p02=bool(ob["delta"] >= 0.02),
                h3_pass_registered=bool(reg["p_delta"] < 0.05 and ob["delta"] >= 0.02),
                lambda_edges=edge_shares(*a, R, exclude), seconds=round(time.time() - t))
            print(tag, json.dumps({k: results["analyses"][tag][k] for k in
                  ("observed", "h3_registered_p", "h3_freedman_lane_p", "h2_p", "h3_pass_registered")}))

    inc, exc = results["analyses"]["full|outliers_included"], results["analyses"]["full|outliers_excluded"]
    results["gate"] = dict(
        h3_gate_open=bool(inc["h3_pass_registered"] and exc["h3_pass_registered"]),
        rule="both outlier versions pass on N=864 (spec 15.10)",
        halves_delta_positive={k: bool(results["analyses"][f"{k}|outliers_included"]["observed"]["delta"] > 0) for k in "AB"},
        incremental_claim_allowed=bool(inc["h3_freedman_lane_p"] < 0.05 and exc["h3_freedman_lane_p"] < 0.05))
    out_f.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("\nGATE:", json.dumps(results["gate"])); print("Wrote", out_f)


if __name__ == "__main__":
    main()
