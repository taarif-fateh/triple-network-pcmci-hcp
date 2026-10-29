r"""
run_nodeconv_variant.py  (post hoc, exploratory, outcome-blind; spec Section 15.19; the "without HRF
deconvolution" arm of registered robustness item H6(a), restricted to the EC reliability and H1 checks)

Question: does the lag structure, the session-to-session reliability and the H1 pattern found in the
deconvolved series (15.14b, 15.18) depend on the rsHRF Wiener deconvolution?

Per subject, from files already on disk (no reprocessing, no raw HCP data):
  1. loads the four stored parcellated BOLD runs (<subject>\..\rsHRF_Schaefer300_TR072\bold\REST{1,2}_{LR,RL}_1200x300.npy);
  2. z-scores each parcel within each run (mean 0, SD 1);
  3. concatenates REST1_LR, REST1_RL, REST2_LR, REST2_RL (4800 x 300), the same order as the primary pipeline;
  4. averages the parcels of each network (unweighted), using the frozen mapping CSV in row order;
  5. runs the frozen PCMCI call (run_pcmci.py) on REST1 (rows 1-2400), REST2 (rows 2401-4800) and on all
     4800 frames; the min-p selected coefficient of the 4800-frame run plays the role of the ec_* values of H1.
The row-order use of the mapping CSV is verified for EVERY subject: the same column indices applied to the
stored deconvolved matrix must reproduce the stored network_averaged_SN_FPCN_DMN.npy (atol 1e-8); any
mismatch aborts the run before anything is written.

Outputs (one text report, one per-subject CSV that stays local): REST1-vs-REST2 reliability at each lag
(qc_fixed_lag_diagnostic.report_block), group means by session (qc_group_mean_sessions.build), the H1 tests on
the 4800-frame coefficients (run_h1.analyse), and the agreement of the raw MCI values with those of the
deconvolved series for the same subjects and sessions.
Subjects: "subset" = the 150 flagged in_subset150 in docs\qc_fixed_lag_report_subjects.csv; "all" = all 864.
Reads no outcome, covariate or FC column. Changes no registered rule.

Usage (repo root, Windows):
  py pipeline\run_nodeconv_variant.py subset E:\HCP mapping\schaefer300_17network_mapping.csv docs\qc_fixed_lag_report_subjects.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\nodeconv_subset_report.txt 8
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import csv
import hashlib
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import run_pcmci as rp
import qc_fixed_lag_diagnostic as dg
import qc_group_mean_sessions as gm
import run_h1 as h1

NET = rp.NETWORKS
RUNS = ["REST1_LR", "REST1_RL", "REST2_LR", "REST2_RL"]
FROZEN = ["run_pcmci.py", "qc_fixed_lag_diagnostic.py", "qc_group_mean_sessions.py", "run_h1.py"]
EXPECTED = {"subset": 150, "all": 864}


def verify_frozen(chk):
    rec = dg.recorded_hashes(chk)
    bad = [f for f in FROZEN
           if rec.get(f.lower()) != hashlib.sha256((HERE / f).read_bytes()).hexdigest()]
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad)); sys.exit(1)


def load_mapping_indices(mapping_csv):
    with open(mapping_csv, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if len(rows) != 300:
        raise ValueError(f"mapping CSV has {len(rows)} rows, expected 300")
    idx = {n: [i for i, r in enumerate(rows) if r["network_group"] == n] for n in NET}
    if any(len(v) == 0 for v in idx.values()):
        raise ValueError("a network has no parcels in the mapping CSV")
    return idx


def net_average(x, idx):
    return np.column_stack([x[:, idx[n]].mean(axis=1) for n in NET])


def process(args):
    sid, root, idx = args
    base = Path(root) / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072"
    comb = np.load(base / "combined" / "REST1_REST2_PCMCI_deconvolved_4800x300.npy")
    stored = np.load(base / "combined" / "network_averaged_SN_FPCN_DMN.npy")
    if comb.shape != (4800, 300) or stored.shape != (4800, 3):
        raise ValueError(f"{sid}: unexpected stored shapes {comb.shape}, {stored.shape}")
    if not np.allclose(net_average(comb, idx), stored, atol=1e-8, rtol=0):
        raise ValueError(f"{sid}: mapping row order does not reproduce the stored network series")
    parts = []
    for r in RUNS:
        b = np.load(base / "bold" / f"{r}_1200x300.npy").astype(float)
        if b.shape != (1200, 300) or not np.all(np.isfinite(b)):
            raise ValueError(f"{sid}: bad BOLD run {r}: {b.shape}")
        sd = b.std(axis=0)
        if np.any(sd == 0):
            raise ValueError(f"{sid}: zero-variance parcel in {r}")
        parts.append((b - b.mean(axis=0)) / sd)
    nd = net_average(np.vstack(parts), idx)
    if not np.all(np.isfinite(nd)):
        raise ValueError(f"{sid}: non-finite network series")
    row = dg.subject_row(sid, nd)
    full = dg.session_stats(nd)
    for a in NET:
        for b2 in NET:
            if a != b2:
                row[f"ec_{a}_{b2}"] = full[f"sel_{a}_{b2}"]
    return row


def agreement_block(d, dec):
    m = d.merge(dec, on="subject", suffixes=("", "_dec"))
    L = ["Agreement of the no-deconvolution values with the deconvolved values (Pearson r across subjects, same session):"]
    for s in (1, 2):
        for p in dg.PATHS:
            parts = []
            for k in ["sel"] + [f"L{l}" for l in dg.LAGS]:
                c = gm.colname(k, p, s)
                a, b = m[c].to_numpy(float), m[c + "_dec"].to_numpy(float)
                parts.append(f"{k} {np.corrcoef(a, b)[0, 1]:6.3f}" if np.ptp(a) and np.ptp(b) else f"{k}    n/a")
            L.append(f"REST{s} {p:9} " + "  ".join(parts))
    return L


def run(mode, root, mapping, subj_csv, chk, out_txt, jobs, expected_n=None):
    out_txt = Path(out_txt); out_csv = out_txt.with_name(out_txt.stem + "_subjects.csv")
    if out_txt.exists() or out_csv.exists():
        print(f"ABORT: {out_txt} or {out_csv} exists."); sys.exit(1)
    if mode not in EXPECTED:
        print("ABORT: mode must be 'subset' or 'all'"); sys.exit(1)
    expected_n = EXPECTED[mode] if expected_n is None else expected_n
    verify_frozen(chk)
    sc = pd.read_csv(subj_csv, dtype={"subject": str})
    dec_cols = ["subject"] + [c for c in sc.columns if c.startswith(("sel_", "v_"))]
    sel = sc if mode == "all" else sc[sc["in_subset150"].astype(bool)]
    subs = sorted(sel["subject"], key=int)
    if len(subs) != expected_n or len(set(subs)) != expected_n:
        raise ValueError(f"expected {expected_n} unique subjects, found {len(subs)}")
    idx = load_mapping_indices(mapping)
    args = [(s, root, idx) for s in subs]
    if jobs > 1:
        with Pool(jobs) as pool:
            rows = pool.map(process, args, chunksize=2)
    else:
        rows = [process(a) for a in args]
    d = pd.DataFrame(rows)
    ec = d[["subject"] + [f"ec_{p}" for p in h1.PATHS]]
    res = h1.analyse(ec)
    dec = sc[dec_cols]
    L = [f"No-deconvolution variant ({mode}; n = {len(d)}; outcome-blind; EXPLORATORY; post hoc).",
         "Series: stored parcellated BOLD, per-run per-parcel z-score, 4 runs concatenated, unweighted network means,",
         "frozen PCMCI call. Mapping row order verified against the stored network series for every subject.", ""]
    L += dg.report_block(d, f"no deconvolution, {mode}") + [""]
    L += gm.build(d) + [""]
    L += ["H1 tests on the 4800-frame selected coefficients of the no-deconvolution series:", dg_h1_table(res), ""]
    L += agreement_block(d, dec)
    txt = "\n".join(L) + "\n"
    out_txt.write_text(txt, encoding="utf-8"); d.to_csv(out_csv, index=False); print(txt)


def dg_h1_table(res):
    return h1.format_table(res)


def main():
    if len(sys.argv) != 8:
        print(__doc__); sys.exit(1)
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6], int(sys.argv[7]))


if __name__ == "__main__":
    main()
