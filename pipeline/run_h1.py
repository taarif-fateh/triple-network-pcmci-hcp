r"""
run_h1.py  (post-registration; the H1 analysis exactly as fixed in spec Section 15.11)

H1 uses PCMCI outputs only. Reads from the analysis table ONLY `subject` and the six ec_*
columns. No outcome, covariate or FC column is read.

Eight tests, two-tailed, Holm over 8 at alpha = 0.01:
  1-6  one-sample test of each directed coefficient against 0 (zeros are kept: 0 = "not
       significant in that subject", as stored)
  7    hub test: out = |SN->FPCN| + |SN->DMN| against in = |FPCN->SN| + |DMN->SN|, paired
  8    suppression test: FPCN->DMN against 0 (same data and p-value as test 3; counted
       because the registration lists it separately)
Each quantity: t-test is primary unless |skew| of the tested vector exceeds 1, in which case
the Wilcoxon signed-rank test is primary. Both are always reported. Wilcoxon drops exact
zeros; the n used is reported.
Reading rules (15.11): FPCN->DMN is "supported" only if its test is significant AND its mean
is negative; the hub is "supported" only if significant AND mean(out - in) > 0; a path link is
"present" if its one-sample test is significant (either sign).

Usage (repo root, Windows):
  py pipeline\run_h1.py docs\analysis_table_864_fc.csv docs\h1_results.json

Aborts if the output file exists (run once; any rerun is logged in spec 15 first) or if the
table is not 864 rows / has missing EC values.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PATHS = ["SN_FPCN", "SN_DMN", "FPCN_SN", "FPCN_DMN", "DMN_SN", "DMN_FPCN"]
ALPHA = 0.01
SKEW_CUT = 1.0
EXPECTED_N = 864


def holm(p):
    """Holm step-down adjusted p-values (same order as input)."""
    p = np.asarray(p, float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for rank, idx in enumerate(order):
        run = max(run, (m - rank) * p[idx])
        adj[idx] = min(1.0, run)
    return adj


def test_vector(x):
    """One-sample test of x against 0 (x may be a paired difference)."""
    x = np.asarray(x, float)
    n = len(x)
    nz = x[x != 0]
    t, p_t = stats.ttest_1samp(x, 0.0)
    skew = float(stats.skew(x))
    if len(nz) >= 10:
        w = stats.wilcoxon(nz)
        p_w, n_w = float(w.pvalue), int(len(nz))
    else:
        p_w, n_w = float("nan"), int(len(nz))
    use_w = (abs(skew) > SKEW_CUT) and np.isfinite(p_w)
    return dict(n=int(n), n_nonzero=int(len(nz)), mean=float(x.mean()), median=float(np.median(x)),
                sd=float(x.std(ddof=1)), skew=skew, d=float(x.mean() / x.std(ddof=1)),
                t=float(t), p_t=float(p_t), p_wilcoxon=p_w, n_wilcoxon=n_w,
                primary="wilcoxon" if use_w else "t",
                p_primary=p_w if use_w else float(p_t))


def analyse(ec):
    """ec: DataFrame with the six ec_<path> columns. Returns the full results dict."""
    missing = [f"ec_{p}" for p in PATHS if f"ec_{p}" not in ec]
    if missing:
        raise ValueError(f"missing columns: {missing}")
    if ec[[f"ec_{p}" for p in PATHS]].isna().any().any():
        raise ValueError("NaN in EC columns")
    tests = {}
    for p in PATHS:
        tests[p] = test_vector(ec[f"ec_{p}"].to_numpy(float))
    out_ = ec["ec_SN_FPCN"].abs() + ec["ec_SN_DMN"].abs()
    in_ = ec["ec_FPCN_SN"].abs() + ec["ec_DMN_SN"].abs()
    hub = test_vector((out_ - in_).to_numpy(float))
    hub["mean_out"], hub["mean_in"] = float(out_.mean()), float(in_.mean())
    tests["hub_out_minus_in"] = hub
    tests["suppression_FPCN_DMN"] = dict(tests["FPCN_DMN"])
    names = list(tests)
    p_raw = np.array([tests[k]["p_primary"] for k in names])
    p_adj = holm(p_raw)
    for k, pa in zip(names, p_adj):
        tests[k]["p_holm"] = float(pa)
        tests[k]["significant_0.01"] = bool(pa < ALPHA)
    summary = dict(
        links_present={p: bool(tests[p]["significant_0.01"]) for p in ("SN_FPCN", "FPCN_DMN", "SN_DMN")},
        all_six_present={p: bool(tests[p]["significant_0.01"]) for p in PATHS},
        hub_supported=bool(tests["hub_out_minus_in"]["significant_0.01"] and tests["hub_out_minus_in"]["mean"] > 0),
        suppression_supported=bool(tests["suppression_FPCN_DMN"]["significant_0.01"]
                                   and tests["suppression_FPCN_DMN"]["mean"] < 0),
        share_nonzero={p: float((ec[f"ec_{p}"] != 0).mean()) for p in PATHS})
    return dict(n=int(len(ec)), alpha=ALPHA, holm_over=len(names), tests=tests, summary=summary)


def format_table(res):
    L = [f"H1 (N = {res['n']}; two-tailed; Holm over {res['holm_over']}; alpha = {res['alpha']})",
         f"{'test':24} {'mean':>7} {'SD':>6} {'skew':>6} {'d':>6} {'primary':>8} {'p raw':>10} {'p Holm':>10}  sig  (t p / Wilcoxon p, n used)"]
    for k, v in res["tests"].items():
        L.append(f"{k:24} {v['mean']:7.3f} {v['sd']:6.3f} {v['skew']:6.2f} {v['d']:6.2f} {v['primary']:>8} "
                 f"{v['p_primary']:10.3g} {v['p_holm']:10.3g}  {'YES' if v['significant_0.01'] else 'no ' }  "
                 f"({v['p_t']:.3g} / {v['p_wilcoxon']:.3g}, n={v['n_wilcoxon']})")
    s = res["summary"]
    h = res["tests"]["hub_out_minus_in"]
    L += ["", f"Hub: mean |out| {h['mean_out']:.4f} vs mean |in| {h['mean_in']:.4f}",
          f"Links present (the three registered paths): {s['links_present']}",
          f"All six paths significant: {s['all_six_present']}",
          f"Hub supported (significant and out > in): {s['hub_supported']}",
          f"FPCN->DMN suppression supported (significant and mean < 0): {s['suppression_supported']}",
          f"Share of subjects with a non-zero coefficient: " + ", ".join(f"{k} {v:.3f}" for k, v in s['share_nonzero'].items())]
    return "\n".join(L)


def main():
    if len(sys.argv) != 3:
        print(__doc__); sys.exit(1)
    table, out_f = Path(sys.argv[1]), Path(sys.argv[2])
    if out_f.exists():
        print(f"ABORT: {out_f} exists. H1 is run once."); sys.exit(1)
    cols = ["subject"] + [f"ec_{p}" for p in PATHS]
    d = pd.read_csv(table, usecols=cols, dtype={"subject": str})
    if len(d) != EXPECTED_N or d["subject"].duplicated().any():
        print(f"ABORT: need {EXPECTED_N} unique subjects, found {len(d)}"); sys.exit(1)
    res = analyse(d)
    out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(format_table(res)); print("\nWrote", out_f)


if __name__ == "__main__":
    main()
