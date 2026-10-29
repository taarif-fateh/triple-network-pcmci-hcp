r"""
qc_fixed_lag_diagnostic.py  (post-registration, outcome-blind, EXPLORATORY and post hoc relative
to the H2/H3 run; spec Section 15.18)

Question: is any REST1-vs-REST2 reliability present in the PCMCI/ParCorr (MCI) values when no
lag selection and no significance thresholding is applied?

For every analysed subject (864), the stored network_averaged_SN_FPCN_DMN.npy (4800 x 3, the
input of the primary PCMCI analysis) is split into REST1 (rows 1-2400) and REST2 (rows
2401-4800). PCMCI is run once per session with the frozen call of run_pcmci.py (tau 1-5,
ParCorr, pc_alpha None, alpha_level = Sidak per-lag value). From each run the raw MCI value
(partial correlation) is kept at EVERY lag 1-5 for all 9 (source, target) pairs, with no
thresholding and no min-p selection. Reported for each cross path (6) and each lag:
  Pearson r, 95% CI, Spearman rho, ICC(2,1), Spearman-Brown projected r (2r/(1+r), the
  reliability expected at 4,800 frames), the ceiling sqrt(projected r), and sign agreement.
Also reported:
  * the frozen min-p selected coefficient recomputed from the same sessions, printed for
    a reproduction check against the values in spec 15.14b;
  * a positive control: the autoregressive (diagonal) MCI values at lags 1-3, which should be
    reliable if the sessions carry stable subject-level temporal structure at all;
  * reciprocal asymmetry (lag 1: ec_AB - ec_BA) and sum.
The 150-subject subset of 15.14 (seed 20261030) is reported alongside all 864.

Reads from the analysis table ONLY the column `subject`. No outcome, covariate, FC or EC
column is read. Changes no feature, exclusion or registered analysis.

Usage (repo root, Windows):
  py pipeline\qc_fixed_lag_diagnostic.py E:\HCP docs\analysis_table_864_fc.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\qc_fixed_lag_report.txt 8

Safeguards: aborts if run_pcmci.py differs from its recorded SHA-256; aborts if the output
files already exist; fails loudly on any missing/odd input file (nothing written).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import hashlib
import re
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import run_pcmci as rp                   # frozen
from tigramite import data_processing as pp
from tigramite.independence_tests.parcorr import ParCorr
from tigramite.pcmci import PCMCI

warnings.filterwarnings("ignore", category=RuntimeWarning)

SEED_SUBSET = 20261030
N_SUBSET = 150
EXPECTED_N = 864
NET = rp.NETWORKS                                   # SN, FPCN, DMN
PATHS = [f"{a}_{b}" for a in NET for b in NET if a != b]
AUTO = [f"{a}_{a}" for a in NET]
PAIRS = [("SN", "FPCN"), ("FPCN", "DMN"), ("SN", "DMN")]
LAGS = list(range(rp.TAU_MIN, rp.TAU_MAX + 1))


# ----------------------------------------------------------------- utilities
def recorded_hashes(path):
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        m = re.search(r"\b([0-9a-fA-F]{64})\b", line)
        if m:
            rest = (line[:m.start()] + " " + line[m.end():]).strip()
            if rest:
                out[re.split(r"[\\/]", rest.split()[-1])[-1].lower()] = m.group(1).lower()
    return out


def verify_frozen(chk):
    rec, bad = recorded_hashes(chk), []
    f = HERE / "run_pcmci.py"
    h = hashlib.sha256(f.read_bytes()).hexdigest()
    if rec.get(f.name.lower()) != h:
        bad.append(f.name)
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad))
        sys.exit(1)


def sdir(root, sid):
    return Path(root) / sid / f"{sid}_Rest3TRecommended"


def session_stats(series):
    """One PCMCI run (frozen call). Returns raw MCI values at lags 1-5 for all 9 ordered
    pairs (keys v_<src>_<dst>_L<lag>) and the frozen min-p selected coefficient for the 6
    cross paths (keys sel_<src>_<dst>)."""
    x = np.asarray(series, float)
    if x.ndim != 2 or x.shape[1] != 3 or not np.all(np.isfinite(x)):
        raise ValueError(f"bad session series shape/values: {x.shape}")
    df = pp.DataFrame(x, var_names=NET)
    res = PCMCI(dataframe=df, cond_ind_test=ParCorr(significance="analytic"),
                verbosity=0).run_pcmci(tau_min=rp.TAU_MIN, tau_max=rp.TAU_MAX,
                                       pc_alpha=rp.PC_ALPHA, alpha_level=rp.ALPHA)
    val, p = res["val_matrix"], res["p_matrix"]
    out = {}
    for i, a in enumerate(NET):
        for j, b in enumerate(NET):
            for lag in LAGS:
                out[f"v_{a}_{b}_L{lag}"] = float(val[i, j, lag])
            if i != j:
                c, _, _ = rp.aggregate_pair(val, p, i, j)
                out[f"sel_{a}_{b}"] = float(c)
    return out


def subject_row(sid, net):
    """Row for one subject from its 4800 x 3 network series (REST1 = first 2400 rows)."""
    net = np.asarray(net)
    if net.shape != (4800, 3) or not np.all(np.isfinite(net)):
        raise ValueError(f"{sid}: invalid network-averaged series: {net.shape}")
    row = {"subject": sid}
    for sess, sl in ((1, net[:2400]), (2, net[2400:])):
        for k, v in session_stats(sl).items():
            row[f"{k}__s{sess}"] = v
    return row


def process(args):
    sid, root = args
    fp = sdir(root, sid) / "rsHRF_Schaefer300_TR072" / "combined" / "network_averaged_SN_FPCN_DMN.npy"
    return subject_row(sid, np.load(fp))


# ---------------------------------------------------------------- statistics
def icc21(a, b):
    x = np.column_stack([a, b]); n, k = x.shape; gm = x.mean()
    msr = k * np.sum((x.mean(1) - gm) ** 2) / (n - 1)
    msc = n * np.sum((x.mean(0) - gm) ** 2) / (k - 1)
    sse = np.sum((x - x.mean(1, keepdims=True) - x.mean(0, keepdims=True) + gm) ** 2)
    mse = sse / ((n - 1) * (k - 1))
    return float((msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n))


def rel_stats(a, b):
    """Reliability statistics for two paired vectors, or None if one is constant."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return None
    n = len(a)
    r = float(stats.pearsonr(a, b)[0])
    rho = float(stats.spearmanr(a, b)[0])
    se = 1.0 / np.sqrt(n - 3)
    z = np.arctanh(r)
    lo, hi = float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))
    sb = 2 * r / (1 + r) if r > -1 else float("nan")
    ceil = float(np.sqrt(sb)) if sb > 0 else 0.0
    nz = (a != 0) & (b != 0)
    sign = float(100 * np.mean(np.sign(a[nz]) == np.sign(b[nz]))) if nz.sum() else float("nan")
    return dict(r=r, lo=lo, hi=hi, rho=rho, icc=icc21(a, b), sb=sb, ceil=ceil, sign=sign, n=n)


def fmt_row(label, s):
    if s is None:
        return f"{label:24} not computable (constant in one session)"
    return (f"{label:24} r {s['r']:6.3f} [{s['lo']:6.3f},{s['hi']:6.3f}]  rho {s['rho']:6.3f}  "
            f"ICC {s['icc']:6.3f}  SB r {s['sb']:6.3f}  ceiling {s['ceil']:5.3f}  sign-agree {s['sign']:5.1f}%")


def col(d, key, sess):
    return d[f"{key}__s{sess}"].to_numpy(float)


def report_block(d, title):
    L = [f"-- {title} (n = {len(d)}) --",
         "Cross paths: raw MCI value at each lag (no thresholding, no selection), REST1 vs REST2:"]
    for p in PATHS:
        for lag in LAGS:
            L.append(fmt_row(f"{p} lag {lag}", rel_stats(col(d, f"v_{p}_L{lag}", 1), col(d, f"v_{p}_L{lag}", 2))))
        L.append(fmt_row(f"{p} SELECTED (frozen)", rel_stats(col(d, f"sel_{p}", 1), col(d, f"sel_{p}", 2))))
        L.append("")
    L.append("Positive control: autoregressive (diagonal) MCI values, REST1 vs REST2:")
    for a in AUTO:
        for lag in (1, 2, 3):
            L.append(fmt_row(f"{a} lag {lag}", rel_stats(col(d, f"v_{a}_L{lag}", 1), col(d, f"v_{a}_L{lag}", 2))))
    L.append("")
    L.append("Reciprocal asymmetry (ec_AB - ec_BA) and sum at lag 1, and with the frozen selection:")
    for a, b in PAIRS:
        for nm, sg in (("asym", -1), ("sum", 1)):
            for tag, k1, k2 in (("lag 1", f"v_{a}_{b}_L1", f"v_{b}_{a}_L1"),
                                ("SELECTED", f"sel_{a}_{b}", f"sel_{b}_{a}")):
                x1 = col(d, k1, 1) + sg * col(d, k2, 1)
                x2 = col(d, k1, 2) + sg * col(d, k2, 2)
                L.append(fmt_row(f"{nm} {a}-{b} {tag}", rel_stats(x1, x2)))
    return L


# Pearson r of the frozen selected coefficient, REST1 vs REST2, N = 864; PIPELINE_SPEC.md Section 15.14b
# (docs/qc_testretest_report_v2.txt). Used only as a reproduction check; 3-decimal values.
REFERENCE_R = {"SN_FPCN": 0.026, "SN_DMN": -0.034, "FPCN_SN": -0.070,
               "FPCN_DMN": 0.038, "DMN_SN": 0.005, "DMN_FPCN": 0.007}


def reproduction_check(d, check=True):
    """Recomputes the Pearson r of the frozen selected coefficient and compares it with 15.14b.
    The inputs and the rule are identical, so the values must agree to the 3 decimals reported."""
    L = ["Reproduction check against Section 15.14b (frozen selected coefficient, REST1 vs REST2):"]
    ok = True
    for p in PATHS:
        s = rel_stats(col(d, f"sel_{p}", 1), col(d, f"sel_{p}", 2))
        r = s["r"] if s else float("nan")
        good = abs(r - REFERENCE_R[p]) <= 0.0006
        ok &= good
        L.append(f"  {p:10} now {r:7.4f}   15.14b {REFERENCE_R[p]:7.3f}   {'match' if good else 'MISMATCH'}")
    if check:
        L.append("  Reproduction: " + ("PASSED" if ok else "FAILED - do not interpret the rest until resolved"))
    return L, ok


def run(root, table, chk, out_txt, jobs, expected_n=EXPECTED_N):
    out_txt = Path(out_txt)
    out_csv = out_txt.with_name(out_txt.stem + "_subjects.csv")
    if out_txt.exists() or out_csv.exists():
        print(f"ABORT: {out_txt} or {out_csv} exists; use a new filename to keep earlier runs."); sys.exit(1)
    verify_frozen(chk)
    tb = pd.read_csv(table, usecols=["subject"], dtype={"subject": str})
    subs = sorted(tb["subject"], key=int)
    if len(subs) != expected_n or len(set(subs)) != expected_n:
        raise ValueError(f"expected {expected_n} unique subject IDs, found {len(subs)}")
    args = [(s, root) for s in subs]
    if jobs > 1:
        with Pool(jobs) as pool:
            rows = pool.map(process, args, chunksize=4)
    else:
        rows = [process(a) for a in args]
    d = pd.DataFrame(rows)
    rng = np.random.default_rng(SEED_SUBSET)
    pick = np.sort(rng.choice(len(subs), min(N_SUBSET, len(subs)), replace=False))
    sub = set(np.array(subs)[pick])
    d["in_subset150"] = d["subject"].isin(sub)

    L = ["Fixed-lag reliability diagnostic (outcome-blind; EXPLORATORY; post hoc relative to the H2/H3 run).",
         f"Subjects: {len(d)}; pre-specified subset (seed {SEED_SUBSET}): {int(d.in_subset150.sum())}.",
         "Sessions = 2,400 frames (REST1 = rows 1-2400, REST2 = rows 2401-4800 of the stored 4800 x 3 series).",
         "Values are raw ParCorr MCI statistics (partial correlations). SB r = 2r/(1+r) projects to 4,800 frames;",
         "ceiling = sqrt(SB r) bounds the correlation of the measure with a perfectly reliable outcome.", ""]
    rep, ok = reproduction_check(d, check=(expected_n == EXPECTED_N))
    L += rep + [""]
    L += report_block(d, "all subjects") + [""] + report_block(d[d.in_subset150], "pre-specified subset")
    txt = "\n".join(L) + "\n"
    out_txt.write_text(txt, encoding="utf-8")
    d.to_csv(out_csv, index=False)
    print(txt)
    return ok


def main():
    if len(sys.argv) != 6:
        print(__doc__); sys.exit(1)
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]))


if __name__ == "__main__":
    main()
