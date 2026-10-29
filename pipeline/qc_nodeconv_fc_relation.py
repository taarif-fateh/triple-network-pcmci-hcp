r"""
qc_nodeconv_fc_relation.py  (post hoc, exploratory, outcome-blind; spec Section 15.19)

Question: are the reliable no-deconvolution lagged coefficients a re-expression of the zero-lag
functional connectivity (FC) of the same pair and session, or do they carry something beyond it?

Input: the per-subject file written by run_nodeconv_variant.py (docs\nodeconv_<mode>_report_subjects.csv).
For every subject the no-deconvolution network series is rebuilt exactly as in run_nodeconv_variant.py
(per-run per-parcel z-score, four runs concatenated, unweighted network means, frozen mapping row order),
and the Fisher-z zero-lag correlation of each pair is computed separately in REST1 and REST2.
For each ordered path and for the sum and the asymmetry of each pair, for the frozen selected coefficient
and for the raw lag-1 value:
  r(coefficient, same-session FC of the pair) in REST1 and REST2,
  REST1-vs-REST2 Pearson r of the coefficient, and of the coefficient after a linear fit on the same-session FC
  has been removed within each session (residual reliability).
FC reliability is reported for reference. Reads no outcome or covariate column; changes no registered rule.
A rebuilt-series check recomputes two subjects' coefficients with the frozen PCMCI call and requires
agreement with the CSV (atol 1e-9) before anything is written.

Usage (repo root, Windows):
  py pipeline\qc_nodeconv_fc_relation.py docs\nodeconv_subset_report_subjects.csv E:\HCP mapping\schaefer300_17network_mapping.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\nodeconv_subset_fc_relation.txt
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import run_nodeconv_variant as nv
import qc_fixed_lag_diagnostic as dg
import qc_group_mean_sessions as gm

NET = nv.NET
PAIRS = [("SN", "FPCN"), ("FPCN", "DMN"), ("SN", "DMN")]
KINDS = ["sel", "L1"]
FROZEN = ["run_nodeconv_variant.py", "run_pcmci.py", "qc_fixed_lag_diagnostic.py", "qc_group_mean_sessions.py"]


def verify_frozen(chk):
    rec = dg.recorded_hashes(chk)
    bad = [f for f in FROZEN if rec.get(f.lower()) != hashlib.sha256((HERE / f).read_bytes()).hexdigest()]
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad)); sys.exit(1)


def nd_series(sid, root, idx):
    base = Path(root) / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072" / "bold"
    parts = []
    for r in nv.RUNS:
        b = np.load(base / f"{r}_1200x300.npy").astype(float)
        if b.shape != (1200, 300) or not np.all(np.isfinite(b)) or np.any(b.std(axis=0) == 0):
            raise ValueError(f"{sid}: bad BOLD run {r}")
        parts.append((b - b.mean(axis=0)) / b.std(axis=0))
    return nv.net_average(np.vstack(parts), idx)


def fisher_fc(x):
    c = np.corrcoef(x.T)
    return {(a, b): float(np.arctanh(c[NET.index(a), NET.index(b)])) for a, b in PAIRS}


def pr(a, b):
    return float(np.corrcoef(a, b)[0, 1]) if np.ptp(a) > 0 and np.ptp(b) > 0 else float("nan")


def resid(y, x):
    X = np.column_stack([np.ones(len(x)), x])
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def coef(d, kind, path, s):
    return d[gm.colname(kind, path, s)].to_numpy(float)


def run(csv_path, root, mapping, chk, out_txt):
    out_txt = Path(out_txt)
    if out_txt.exists():
        print(f"ABORT: {out_txt} exists."); sys.exit(1)
    verify_frozen(chk)
    d = pd.read_csv(csv_path, dtype={"subject": str})
    idx = nv.load_mapping_indices(mapping)
    fc = {s: {p: [] for p in PAIRS} for s in (1, 2)}
    for n, sid in enumerate(d["subject"]):
        x = nd_series(sid, root, idx)
        if n < 2:
            row = dg.subject_row(sid, x)
            for k, v in row.items():
                if k != "subject" and not np.isclose(v, d.loc[n, k], atol=1e-9, rtol=0):
                    raise ValueError(f"{sid}: rebuilt value of {k} differs from the CSV")
        for s, sl in ((1, x[:2400]), (2, x[2400:])):
            f = fisher_fc(sl)
            for p in PAIRS:
                fc[s][p].append(f[p])
    fc = {s: {p: np.array(v) for p, v in fc[s].items()} for s in fc}
    L = [f"No-deconvolution coefficients and zero-lag FC (n = {len(d)}; outcome-blind; EXPLORATORY; post hoc).",
         "FC = Fisher-z correlation of the pair within the session. 'resid' = coefficient after a linear fit on the same-session FC.", ""]
    L.append("FC reliability, REST1 vs REST2: " + ", ".join(f"{a}-{b} {pr(fc[1][(a, b)], fc[2][(a, b)]):.3f}" for a, b in PAIRS))
    L.append("")
    for a, b in PAIRS:
        for kind in KINDS:
            items = [(f"{a}->{b}", lambda s: coef(d, kind, f"{a}_{b}", s)),
                     (f"{b}->{a}", lambda s: coef(d, kind, f"{b}_{a}", s)),
                     (f"sum {a}+{b}", lambda s: coef(d, kind, f"{a}_{b}", s) + coef(d, kind, f"{b}_{a}", s)),
                     (f"asym {a}-{b}", lambda s: coef(d, kind, f"{a}_{b}", s) - coef(d, kind, f"{b}_{a}", s))]
            for name, fn in items:
                c1, c2, f1, f2 = fn(1), fn(2), fc[1][(a, b)], fc[2][(a, b)]
                L.append(f"{kind:3} {name:14} r(coef,FC) R1 {pr(c1, f1):6.3f} R2 {pr(c2, f2):6.3f}   "
                         f"reliability raw {pr(c1, c2):6.3f}   resid {pr(resid(c1, f1), resid(c2, f2)):6.3f}")
            L.append("")
    txt = "\n".join(L) + "\n"
    out_txt.write_text(txt, encoding="utf-8"); print(txt)


def main():
    if len(sys.argv) != 6:
        print(__doc__); sys.exit(1)
    run(*sys.argv[1:6])


if __name__ == "__main__":
    main()
