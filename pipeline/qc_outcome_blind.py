r"""
qc_outcome_blind.py  (post-registration, outcome-blind; spec Section 15.14, table-based part)

Reads ONLY these columns of the analysis table: subject, sex, age_band, mean_fd_all and
every ec_*, lag_*, p_*, fc_* column. No outcome (dccs, flanker, wm_2bk_acc) and no
pmat24 is read. Reports; never excludes a subject or changes a feature.

Usage:
  py pipeline\qc_outcome_blind.py docs\analysis_table_864_fc.csv docs\qc_outcome_blind_report.txt

Report contents: per-path coefficient distribution, zero share, share |ec| > 0.6,
selected-lag distribution, sign consistency (overall and by selected lag), the 9 features'
extremes (beyond +-3 SD), Spearman correlation of each feature with mean_fd_all, and the
9x9 feature correlation matrix (EC-FC dependence). Not covered here: HRF lag / event rate
comparison and the REST1-vs-REST2 test-retest (need the per-subject rsHRF outputs).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PATHS = ["SN_FPCN", "SN_DMN", "FPCN_SN", "FPCN_DMN", "DMN_SN", "DMN_FPCN"]
FC = ["fc_SN_FPCN", "fc_FPCN_DMN", "fc_SN_DMN"]


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    head = pd.read_csv(src, nrows=0).columns
    use = ["subject", "sex", "age_band", "mean_fd_all"] + \
          [c for c in head if c.startswith(("ec_", "lag_", "p_", "fc_"))]
    forbidden = {"dccs", "flanker", "wm_2bk_acc", "pmat24"}
    assert not forbidden & set(use)
    d = pd.read_csv(src, usecols=use, dtype={"subject": str})
    L = []
    P = L.append
    P(f"Outcome-blind QC report. Table: {src.name}; N = {len(d)}. Columns read: {len(use)} "
      "(no outcome, no PMAT24).")
    P("This report describes; it creates no exclusion and changes no feature.\n")

    P("== 1. EC coefficients (ParCorr MCI statistic = partial correlation; 0 = not significant) ==")
    P(f"{'path':10} {'mean':>7} {'SD':>6} {'skew':>6} {'min':>6} {'max':>6} {'%zero':>6} {'%|ec|>.6':>9} {'%pos|nz':>8}")
    for pth in PATHS:
        x = d[f"ec_{pth}"]
        nz = x[x != 0]
        P(f"{pth:10} {x.mean():7.3f} {x.std():6.3f} {stats.skew(x):6.2f} {x.min():6.2f} {x.max():6.2f} "
          f"{100*(x==0).mean():6.1f} {100*(x.abs()>0.6).mean():9.1f} {100*(nz>0).mean():8.1f}")

    P("\n== 2. Selected lag (non-zero coefficients), count per lag; share positive per lag ==")
    for pth in PATHS:
        x, lg = d[f"ec_{pth}"], d[f"lag_{pth}"]
        m = x != 0
        cnt = lg[m].value_counts().sort_index()
        pos = {int(k): (x[m & (lg == k)] > 0).mean() for k in cnt.index}
        P(f"{pth:10} lags " + ", ".join(f"{int(k)}:{v}" for k, v in cnt.items()) +
          "   %pos " + ", ".join(f"{k}:{100*v:.0f}" for k, v in pos.items()))
    P("(Large positive/negative mixes within a lag mean the sign differs across subjects at "
      "the same lag; read with the test-retest check.)")

    P("\n== 3. Feature extremes: rows beyond +-3 SD of the sample (descriptive; not used for exclusion) ==")
    feats = [f"ec_{p}" for p in PATHS] + FC
    for c in feats:
        z = (d[c] - d[c].mean()) / d[c].std()
        P(f"{c:14} n beyond +-3 SD: {(z.abs() > 3).sum():3d}   max |z| {z.abs().max():.2f}")
    any3 = int((((d[feats] - d[feats].mean()) / d[feats].std()).abs() > 3).any(axis=1).sum())
    P(f"rows with at least one feature beyond +-3 SD: {any3} of {len(d)}")

    P("\n== 4. Spearman correlation of each feature with mean_fd_all ==")
    for c in feats:
        rho, pv = stats.spearmanr(d[c], d["mean_fd_all"])
        P(f"{c:14} rho {rho:6.3f}  p {pv:.2g}")
    for pth in PATHS:
        rho, pv = stats.spearmanr(d[f"ec_{pth}"].abs(), d["mean_fd_all"])
        P(f"|ec_{pth}|".ljust(15) + f"rho {rho:6.3f}  p {pv:.2g}")

    P("\n== 5. Correlation matrix of the 9 features (Pearson) ==")
    cm = d[feats].corr()
    P(cm.round(2).to_string())
    off = cm.values[np.triu_indices(9, 1)]
    P(f"largest |r| between two features: {np.abs(off).max():.2f}")
    ecfc = cm.loc[[f"ec_{p}" for p in PATHS], FC].abs().values
    P(f"largest |r| between an EC and an FC feature: {ecfc.max():.2f}")

    txt = "\n".join(L) + "\n"
    out.write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
