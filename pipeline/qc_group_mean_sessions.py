r"""
qc_group_mean_sessions.py  (post hoc, exploratory, outcome-blind; spec Section 15.18)

Question: do the GROUP MEANS tested in H1 replicate across sessions, and is there any
directed (asymmetric) component beyond a shared reciprocal one?

Input: the per-subject file written by qc_fixed_lag_diagnostic.py (docs\qc_fixed_lag_report_subjects.csv;
local only; holds PCMCI-derived values from the stored network series, no outcome, covariate or FC column).
For each of the 6 cross paths, with the frozen selected coefficient and with the raw MCI value at
lags 1-5, in REST1 and REST2 separately:
  mean, one-sample t-test against 0 (uncorrected, descriptive), and the paired REST1-REST2 difference
For each of the 3 pairs: the reciprocal asymmetry (A->B minus B->A) per session, same statistics.
Hub quantity of H1 (|SN->FPCN|+|SN->DMN| minus |FPCN->SN|+|DMN->SN|) per session, selected and per lag.
Nothing here is corrected for multiplicity and nothing changes a registered rule.

Usage: py pipeline\qc_group_mean_sessions.py docs\qc_fixed_lag_report_subjects.csv docs\qc_group_mean_report.txt
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

NET = ["SN", "FPCN", "DMN"]
PATHS = [f"{a}_{b}" for a in NET for b in NET if a != b]
PAIRS = [("SN", "FPCN"), ("FPCN", "DMN"), ("SN", "DMN")]
LAGS = [1, 2, 3, 4, 5]
KEYS = ["sel"] + [f"L{l}" for l in LAGS]
EXPECTED_N = 864


def colname(kind, path, s):
    return (f"sel_{path}__s{s}" if kind == "sel" else f"v_{path}_{kind}__s{s}")


def stat(x):
    x = np.asarray(x, float)
    if np.ptp(x) == 0:
        return dict(m=float(x.mean()), t=float("nan"), p=float("nan"))
    t, p = stats.ttest_1samp(x, 0.0)
    return dict(m=float(x.mean()), t=float(t), p=float(p))


def fmt(label, a, b, diff):
    return (f"{label:26} REST1 {a['m']:7.4f} (p {a['p']:.2g})   REST2 {b['m']:7.4f} (p {b['p']:.2g})   "
            f"same sign {'yes' if np.sign(a['m']) == np.sign(b['m']) else 'NO '}   "
            f"R1-R2 {diff['m']:7.4f} (paired p {diff['p']:.2g})")


def build(d):
    L = ["Group means by session (uncorrected, descriptive). 'sel' = frozen min-p rule; L1-L5 = raw MCI at that lag.", ""]
    L.append("Cross paths:")
    for p in PATHS:
        for k in KEYS:
            x1, x2 = d[colname(k, p, 1)].to_numpy(float), d[colname(k, p, 2)].to_numpy(float)
            L.append(fmt(f"{p} {k}", stat(x1), stat(x2), stat(x1 - x2)))
        L.append("")
    L.append("Reciprocal asymmetry (A->B minus B->A):")
    for a, b in PAIRS:
        for k in KEYS:
            v = [d[colname(k, f"{a}_{b}", s)].to_numpy(float) - d[colname(k, f"{b}_{a}", s)].to_numpy(float) for s in (1, 2)]
            L.append(fmt(f"{a}-{b} asym {k}", stat(v[0]), stat(v[1]), stat(v[0] - v[1])))
        L.append("")
    L.append("Reciprocal sum (A->B plus B->A):")
    for a, b in PAIRS:
        for k in KEYS:
            v = [d[colname(k, f"{a}_{b}", s)].to_numpy(float) + d[colname(k, f"{b}_{a}", s)].to_numpy(float) for s in (1, 2)]
            L.append(fmt(f"{a}-{b} sum {k}", stat(v[0]), stat(v[1]), stat(v[0] - v[1])))
        L.append("")
    L.append("Hub quantity (|SN->FPCN|+|SN->DMN|) minus (|FPCN->SN|+|DMN->SN|):")
    for k in KEYS:
        v = []
        for s in (1, 2):
            g = lambda path: np.abs(d[colname(k, path, s)].to_numpy(float))
            v.append(g("SN_FPCN") + g("SN_DMN") - g("FPCN_SN") - g("DMN_SN"))
        L.append(fmt(f"hub {k}", stat(v[0]), stat(v[1]), stat(v[0] - v[1])))
    return L


def main():
    if len(sys.argv) != 3:
        print(__doc__); sys.exit(1)
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    if out.exists():
        print(f"ABORT: {out} exists."); sys.exit(1)
    d = pd.read_csv(src, dtype={"subject": str})
    if len(d) != EXPECTED_N or d["subject"].duplicated().any():
        print(f"ABORT: need {EXPECTED_N} unique subjects, found {len(d)}"); sys.exit(1)
    need = [colname(k, p, s) for k in KEYS for p in PATHS for s in (1, 2)]
    miss = [c for c in need if c not in d]
    if miss or d[need].isna().any().any():
        print("ABORT: missing columns or NaN values", miss[:3]); sys.exit(1)
    txt = "\n".join([f"Group means by session (N = {len(d)}); post hoc, exploratory.", ""] + build(d)) + "\n"
    out.write_text(txt, encoding="utf-8"); print(txt)


if __name__ == "__main__":
    main()
