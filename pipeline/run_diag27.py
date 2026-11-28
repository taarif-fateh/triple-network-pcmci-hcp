#!/usr/bin/env python
"""
run_diag27.py -- Section 15.27 of PIPELINE_SPEC.md.

Post hoc, outcome-blind diagnostic of the scaling confound between the deconvolved
and the no-deconvolution network series, and of the amplitude structure of the
deconvolved series.

Design: 3 signals x 3 scalings = 9 arms, identical network averaging and identical
frozen PCMCI call in every arm.
  signal   raw      stored parcellated BOLD, per-run per-parcel mean removed
           wiener   stored Wiener-deconvolved parcels, as stored
           fourier  Fourier filter of fourier_deconv.py (rho from docs/fourier_rho.json)
  scaling  U        no scaling
           P        each parcel z-scored within each run before the network average
           N        parcels unscaled; each network series z-scored within each run
                    after the average

Reads: the subject column of docs/analysis_table_864_fc.csv, the in_subset150 column of
docs/qc_fixed_lag_report_subjects.csv, the stored arrays per subject, the frozen mapping
CSV and docs/fourier_rho.json. Reads no outcome, covariate or FC column.

Modes:
  --mode subset   the 150 subjects of 15.18 (seed 20261030)
  --mode all      all 864 subjects
  --mode selftest synthetic tests, no real data
Run from the repository root as:  python pipeline\run_diag27.py --mode subset --plots --workers 6
Optional: --plots writes network-series plots for 10 subjects (seed 20261128).

Outputs (single use; the script stops if they exist):
  docs/diag27_<mode>_report.txt
  docs/diag27_<mode>_subjects.csv        (local, gitignored)
  docs/diag27_plots/*.png                (with --plots; local)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import glob
import hashlib
import json
import re
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

NET_NAMES = ["SN", "FPCN", "DMN"]
EXPECTED_COUNTS = {"SN": 39, "FPCN": 48, "DMN": 58}
TAU_MAX = 5
ALPHA_LAG = 1.0 - (1.0 - 0.01) ** (1.0 / 5.0)          # Sidak per-lag threshold, 0.00201
CROSS = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]  # same order as 15.18 / 15.25
CROSS_NAMES = ["SN->FPCN", "SN->DMN", "FPCN->SN", "FPCN->DMN", "DMN->SN", "DMN->FPCN"]
FC_PAIRS = [(0, 1), (0, 2), (1, 2)]
FC_NAMES = ["SN-FPCN", "SN-DMN", "FPCN-DMN"]
RUN_NAMES = ["REST1_LR", "REST1_RL", "REST2_LR", "REST2_RL"]
SIGNALS = ["raw", "wiener", "fourier"]
SCALINGS = ["U", "P", "N"]
ARMS = [f"{s}|{c}" for s in SIGNALS for c in SCALINGS]
NFFT = 2048
FROZEN_SCRIPTS = ["pipeline/run_pcmci.py", "pipeline/fourier_deconv.py"]
FROZEN_JSON = "docs/fourier_rho.json"

# Values already recorded in the spec; used as reproduction checks (Pearson r of the frozen
# selected coefficient, REST1 vs REST2, six cross paths in the order of CROSS).
REPRO = {
    "all": {
        "wiener|U": ([0.0259, -0.0340, -0.0699, 0.0381, 0.0050, 0.0067], "15.18"),
        "fourier|U": ([0.004, 0.019, 0.024, -0.013, 0.043, -0.015], "15.25 Stage 2"),
        "raw|P": ([0.288, 0.497, 0.085, 0.141, 0.370, 0.269], "15.19"),
    },
    "subset": {
        "wiener|U": ([0.062, -0.109, -0.012, 0.072, 0.088, 0.002], "15.25 Stage 1"),
        "fourier|U": ([-0.038, 0.117, 0.021, 0.034, 0.069, 0.076], "15.25 Stage 1"),
    },
}
REPRO_TOL = 0.0006


# ----------------------------------------------------------------------------------------
# Signal processing
# ----------------------------------------------------------------------------------------
def fourier_deconv_matrix(Y, H, rho, nfft=NFFT):
    """Fourier regularised inverse filter of Section 15.25, per parcel (column).
    Y: (N, P) parcellated BOLD of one run; H: (L, P) effective HRF per parcel (zero padded)."""
    Y = np.asarray(Y, float)
    H = np.asarray(H, float)
    if Y.ndim != 2 or H.ndim != 2 or Y.shape[1] != H.shape[1]:
        raise ValueError(f"shape mismatch: Y {Y.shape}, H {H.shape}")
    if not (np.all(np.isfinite(Y)) and np.all(np.isfinite(H))):
        raise ValueError("non-finite input to the Fourier filter")
    if not rho > 0:
        raise ValueError("rho must be positive")
    N = Y.shape[0]
    nz = np.flatnonzero(np.any(H != 0, axis=1))
    if nz.size == 0:
        raise ValueError("all-zero HRF")
    H = H[: nz[-1] + 1]
    if N + H.shape[0] - 1 > nfft:
        raise ValueError("FFT length too small for a linear convolution")
    peak = np.max(np.abs(H), axis=0)
    if np.any(peak == 0):
        raise ValueError("a parcel has a zero HRF")
    H = H / peak
    Yd = Y - Y.mean(axis=0)
    FY = np.fft.rfft(Yd, n=nfft, axis=0)
    FH = np.fft.rfft(H, n=nfft, axis=0)
    P2 = np.abs(FH) ** 2
    X = np.conj(FH) * FY / (P2 + rho * P2.max(axis=0))
    return np.fft.irfft(X, n=nfft, axis=0)[:N]


def zscore_cols(X):
    sd = X.std(axis=0)
    if np.any(sd == 0) or not np.all(np.isfinite(sd)):
        raise ValueError("zero or non-finite SD in a z-scoring step")
    return (X - X.mean(axis=0)) / sd


def scale_and_average(runs, scaling, idx):
    """runs: list of 4 arrays (1200, 300). idx: dict network -> column indices.
    Returns list of 4 network series (1200, 3)."""
    out = []
    for X in runs:
        X = np.asarray(X, float)
        if scaling == "P":
            X = zscore_cols(X)
        net = np.column_stack([X[:, idx[n]].mean(axis=1) for n in NET_NAMES])
        if scaling == "N":
            net = zscore_cols(net)
        out.append(net)
    return out


# ----------------------------------------------------------------------------------------
# PCMCI (frozen call: tau 1-5, ParCorr analytic, pc_alpha None) and the lag rule
# ----------------------------------------------------------------------------------------
def pcmci_session(x):
    from tigramite import data_processing as pp
    from tigramite.pcmci import PCMCI
    from tigramite.independence_tests.parcorr import ParCorr
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        df = pp.DataFrame(np.asarray(x, float), var_names=NET_NAMES)
        pc = PCMCI(dataframe=df, cond_ind_test=ParCorr(significance="analytic"), verbosity=0)
        res = pc.run_pcmci(tau_min=1, tau_max=TAU_MAX, pc_alpha=None)
    return (np.array(res["val_matrix"])[:, :, 1:TAU_MAX + 1],
            np.array(res["p_matrix"])[:, :, 1:TAU_MAX + 1])


def select_coef(val, p):
    """Frozen rule: the value at the lag with the smallest MCI p-value if p < Sidak alpha, else 0.
    val, p: (..., 3, 3, 5). Returns (..., 3, 3)."""
    k = np.argmin(p, axis=-1)
    v = np.take_along_axis(val, k[..., None], axis=-1)[..., 0]
    pm = np.take_along_axis(p, k[..., None], axis=-1)[..., 0]
    return np.where(pm < ALPHA_LAG, v, 0.0)


# ----------------------------------------------------------------------------------------
# Series diagnostics
# ----------------------------------------------------------------------------------------
def lag1_autocorr(x):
    x = x - x.mean(axis=0)
    return (x[1:] * x[:-1]).sum(axis=0) / (x * x).sum(axis=0)


def series_diag(nets):
    """nets: list of 4 arrays (1200, 3) in run order. Per-subject descriptive statistics."""
    run_sd = np.array([n.std(axis=0) for n in nets])                # (4, 3)
    ratio = run_sd.max(axis=0) / run_sd.min(axis=0)                  # (3,)
    kurt = np.zeros((2, 3)); top1 = np.zeros((2, 3)); ar1 = np.zeros((2, 3)); neff = np.zeros((2, 3))
    for s in range(2):
        runs = nets[2 * s: 2 * s + 2]
        S = np.vstack(runs)
        kurt[s] = stats.kurtosis(S, axis=0, fisher=True)
        sq = (S - S.mean(axis=0)) ** 2
        k = int(np.ceil(0.01 * S.shape[0]))
        top1[s] = np.sort(sq, axis=0)[-k:].sum(axis=0) / sq.sum(axis=0)
        a = np.mean([lag1_autocorr(r) for r in runs], axis=0)
        ar1[s] = a
        neff[s] = S.shape[0] * (1 - a ** 2) / (1 + a ** 2)
    edge = np.zeros((4, 3))
    for r, n in enumerate(nets):
        sq = n ** 2
        edge[r] = 0.5 * (sq[:20].mean(axis=0) + sq[-20:].mean(axis=0)) / sq.mean(axis=0)
    return {"ratio": ratio, "kurt": kurt, "top1": top1, "ar1": ar1, "neff": neff,
            "edge": np.median(edge, axis=0)}


def parcel_sd_diag(runs, idx):
    """Amplitude heterogeneity of the parcel series that enter the (unscaled) average."""
    pr = np.zeros((4, 3)); mm = np.zeros((4, 3))
    allsd = np.array([np.asarray(X, float).std(axis=0) for X in runs])   # (4, 300)
    for r in range(4):
        for k, n in enumerate(NET_NAMES):
            s = allsd[r, idx[n]]
            pr[r, k] = s.sum() ** 2 / (s ** 2).sum()                 # participation ratio
            mm[r, k] = s.max() / np.median(s)
    # per parcel: SD ratio between the largest and smallest run (relevant to concatenated
    # correlations, which weight runs by their amplitude even though they ignore parcel scale)
    runratio = allsd.max(axis=0) / allsd.min(axis=0)
    return {"psd_pr": pr, "psd_maxmed": mm,
            "psd_runratio_med": float(np.median(runratio)), "psd_runratio_p95": float(np.percentile(runratio, 95))}


def fc_session(nets, s):
    S = np.vstack(nets[2 * s: 2 * s + 2])
    C = np.corrcoef(S.T)
    return np.array([np.arctanh(np.clip(C[i, j], -0.999999, 0.999999)) for i, j in FC_PAIRS])


# ----------------------------------------------------------------------------------------
# Per-subject processing
# ----------------------------------------------------------------------------------------
def one_file(sd, pattern):
    hits = glob.glob(os.path.join(sd, "**", pattern), recursive=True)
    if len(hits) != 1:
        raise FileNotFoundError(f"{sd}: expected exactly one {pattern}, found {len(hits)}")
    return hits[0]


def load_subject(sd):
    """Returns dict with raw runs, stored wiener runs, hrf runs, stored network series."""
    bold = [np.load(one_file(sd, f"{r}_1200x300.npy")) for r in RUN_NAMES]
    hrf = [np.load(one_file(sd, f"{r}*effective_hrf.npy")) for r in RUN_NAMES]
    d1 = np.load(one_file(sd, "REST1_deconvolved_2400x300.npy"))
    d2 = np.load(one_file(sd, "REST2_deconvolved_2400x300.npy"))
    net = np.load(one_file(sd, "network_averaged_SN_FPCN_DMN.npy"))
    for b in bold:
        if b.shape != (1200, 300):
            raise ValueError(f"{sd}: bold shape {b.shape}")
    if d1.shape != (2400, 300) or d2.shape != (2400, 300) or net.shape != (4800, 3):
        raise ValueError(f"{sd}: stored matrix shapes {d1.shape} {d2.shape} {net.shape}")
    wiener = [d1[:1200], d1[1200:], d2[:1200], d2[1200:]]
    for arr in bold + wiener + [net] + hrf:
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"{sd}: non-finite values")
    return {"bold": bold, "wiener": wiener, "hrf": hrf, "net": net}


def signal_runs(signal, data, rho):
    if signal == "raw":
        return [b - b.mean(axis=0) for b in data["bold"]]
    if signal == "wiener":
        return data["wiener"]
    if signal == "fourier":
        return [fourier_deconv_matrix(b, h, rho) for b, h in zip(data["bold"], data["hrf"])]
    raise ValueError(signal)


def process_subject(args):
    subject, sd, idx, rho = args
    data = load_subject(sd)
    out = {"subject": subject}
    # mapping reproduction: unscaled average of the stored Wiener parcels = stored network series
    chk = np.vstack(scale_and_average(data["wiener"], "U", idx))
    out["map_maxdiff"] = float(np.max(np.abs(chk - data["net"])))
    for signal in SIGNALS:
        runs = signal_runs(signal, data, rho)
        if not all(np.all(np.isfinite(r)) for r in runs):
            raise ValueError(f"{subject}: non-finite {signal} series")
        out[f"{signal}|psd"] = parcel_sd_diag(runs, idx)
        for sc in SCALINGS:
            nets = scale_and_average(runs, sc, idx)
            rec = series_diag(nets)
            vals, ps, fcs = [], [], []
            for s in range(2):
                v, p = pcmci_session(np.vstack(nets[2 * s: 2 * s + 2]))
                vals.append(v); ps.append(p); fcs.append(fc_session(nets, s))
            rec["val"] = np.array(vals); rec["p"] = np.array(ps); rec["fc"] = np.array(fcs)
            out[f"{signal}|{sc}"] = rec
    return out


# ----------------------------------------------------------------------------------------
# Statistics for the report
# ----------------------------------------------------------------------------------------
def r_ci(a, b):
    n = len(a)
    if np.std(a) == 0 or np.std(b) == 0:
        return float("nan"), float("nan"), float("nan")      # no variance (e.g. no detections)
    r = float(np.corrcoef(a, b)[0, 1])
    z = np.arctanh(np.clip(r, -0.999999, 0.999999)); se = 1 / np.sqrt(n - 3)
    return r, float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))


def pct(x, q=(5, 50, 95)):
    x = np.asarray(x, float).ravel()
    return " / ".join(f"{np.percentile(x, k):.3g}" for k in q)


def arm_summary(arm, recs):
    n = len(recs)
    V = np.stack([r[arm]["val"] for r in recs])      # (n, 2, 3, 3, 5)
    P = np.stack([r[arm]["p"] for r in recs])
    FC = np.stack([r[arm]["fc"] for r in recs])      # (n, 2, 3)
    sel = select_coef(V, P)                           # (n, 2, 3, 3)
    L = []
    rel = []
    L.append("  Selected coefficient (frozen lag rule), REST1 vs REST2, Pearson r [95% CI]:")
    for (i, j), nm in zip(CROSS, CROSS_NAMES):
        r, lo, hi = r_ci(sel[:, 0, i, j], sel[:, 1, i, j]); rel.append(r)
        L.append(f"    {nm:10s} {r:+.3f} [{lo:+.3f}, {hi:+.3f}]")
    nvalid = int(np.sum(np.isfinite(rel)))
    M = float(np.nanmean(rel)) if nvalid else float("nan")
    L.append(f"    mean of six: {M:+.3f} (paths with variance in both sessions: {nvalid} of 6)")
    nz = float(np.mean(sel[:, :, [c[0] for c in CROSS], [c[1] for c in CROSS]] != 0))
    L.append(f"    share of selected coefficients that are nonzero: {nz:.3f}")
    L.append("  Raw MCI (partial correlation), six cross paths, both sessions:")
    for lag in (1, 2, 3):
        sds, rs = [], []
        for (i, j) in CROSS:
            a, b = V[:, 0, i, j, lag - 1], V[:, 1, i, j, lag - 1]
            sds.append(0.5 * (a.std(ddof=1) + b.std(ddof=1))); rs.append(np.corrcoef(a, b)[0, 1])
        big = np.mean(np.abs(np.stack([V[:, :, i, j, lag - 1] for (i, j) in CROSS])) > 0.5)
        L.append(f"    lag {lag}: between-subject SD mean {np.mean(sds):.3f} (paths {min(sds):.3f}-{max(sds):.3f}); "
                 f"REST1-REST2 r mean {np.mean(rs):+.3f} (paths {min(rs):+.3f} to {max(rs):+.3f}); "
                 f"share |value|>0.5: {big:.3f}")
    ar = np.stack([V[:, :, k, k, 0] for k in range(3)])  # (3, n, 2)
    L.append(f"  Autoregressive MCI lag 1 (pooled networks and sessions) p5/p50/p95: {pct(ar)}; "
             f"REST1-REST2 r: " + ", ".join(f"{NET_NAMES[k]} {np.corrcoef(ar[k, :, 0], ar[k, :, 1])[0, 1]:+.3f}" for k in range(3)))
    L.append("  FC (Fisher z of Pearson r per 2,400-frame session): between-subject SD / REST1-REST2 r:")
    for k, nm in enumerate(FC_NAMES):
        L.append(f"    {nm:9s} SD {0.5 * (FC[:, 0, k].std(ddof=1) + FC[:, 1, k].std(ddof=1)):.3f}   "
                 f"r {np.corrcoef(FC[:, 0, k], FC[:, 1, k])[0, 1]:+.3f}")
    fc_mean_r = float(np.mean([np.corrcoef(FC[:, 0, k], FC[:, 1, k])[0, 1] for k in range(3)]))
    return L, M, rel, fc_mean_r


def series_summary(arm, recs):
    g = lambda key: np.stack([r[arm][key] for r in recs])
    neff = g("neff")
    ar1 = g("ar1")
    L = [f"  run SD ratio (max/min over 4 runs, per network) p5/p50/p95: {pct(g('ratio'))}",
         f"  excess kurtosis per session series p5/p50/p95: {pct(g('kurt'))}",
         f"  variance share of the top 1% of frames per session series p5/p50/p95: {pct(g('top1'))}",
         f"  edge ratio (first+last 20 frames vs run mean square, median of runs) p5/p50/p95: {pct(g('edge'))}",
         f"  lag-1 autocorrelation (run mean) p5/p50/p95: {pct(ar1)}",
         f"  N_eff from AR(1), of 2,400 frames, p5/p50/p95: {pct(neff)}; "
         f"implied sampling SE 1/sqrt(N_eff) at the median: {1 / np.sqrt(np.median(neff)):.3f}"]
    return L


def classify(M):
    """Pre-specified labels of Section 15.27 (descriptive; M = mean of six selected-coefficient r)."""
    out = []
    for sig in ("wiener", "fourier"):
        mu, mp, mn = M[f"{sig}|U"], M[f"{sig}|P"], M[f"{sig}|N"]
        if not all(np.isfinite([mu, mp, mn])):
            lab = "undefined (an arm has no path with variance in the selected coefficient)"
        elif max(mp, mn) >= 0.15:
            lab = "S1 scaling-driven (a scaled arm reaches >= 0.15)"
        elif max(mu, mp, mn) < 0.05:
            lab = "S2 signal-driven (all three scalings < 0.05)"
        else:
            lab = "S3 partial (largest value between 0.05 and 0.15)"
        out.append(f"  {sig}: U {mu:+.3f}, P {mp:+.3f}, N {mn:+.3f} -> {lab}")
    if not (np.isfinite(M["raw|U"]) and np.isfinite(M["raw|P"])):
        out.append("  raw: undefined (an arm has no path with variance in the selected coefficient)")
    elif M["raw|U"] < 0.05 and M["raw|P"] >= 0.15:
        out.append(f"  raw: U {M['raw|U']:+.3f}, P {M['raw|P']:+.3f} -> B1 (raw reliability also depends on scaling)")
    else:
        out.append(f"  raw: U {M['raw|U']:+.3f}, P {M['raw|P']:+.3f}, N {M['raw|N']:+.3f} -> B1 not met")
    return out


# ----------------------------------------------------------------------------------------
# Inputs, checks
# ----------------------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_frozen(repo):
    text = ""
    for name in ("POST_REGISTRATION_CHECKSUMS.txt", "FROZEN_CHECKSUMS.txt"):
        fp = repo / "docs" / name
        if fp.exists():
            text += "\n" + fp.read_text(errors="replace")
    low = text.lower()
    problems = []
    for rel in FROZEN_SCRIPTS + [FROZEN_JSON]:
        path = repo / rel
        if not path.exists():
            problems.append(f"missing: {rel}"); continue
        digest = sha256(path)
        base = Path(rel).name.lower()
        ok = False
        for m in re.finditer(re.escape(base), low):
            window = low[max(0, m.start() - 250): m.end() + 250].replace(" ", "")
            if digest in window:
                ok = True; break
        if not ok:
            problems.append(f"hash of {rel} ({digest}) not found next to its name in docs/POST_REGISTRATION_CHECKSUMS.txt or docs/FROZEN_CHECKSUMS.txt")
    return problems


def read_mapping(repo):
    df = pd.read_csv(repo / "mapping" / "schaefer300_17network_mapping.csv")
    col = None
    for c in df.columns:
        vals = set(df[c].astype(str))
        if set(NET_NAMES) <= vals:
            col = c; break
    if col is None:
        raise ValueError(f"no mapping column contains {NET_NAMES}; columns: {list(df.columns)}")
    if len(df) != 300:
        raise ValueError(f"mapping has {len(df)} rows, expected 300")
    idx = {n: np.flatnonzero(df[col].astype(str).to_numpy() == n) for n in NET_NAMES}
    counts = {n: len(v) for n, v in idx.items()}
    if counts != EXPECTED_COUNTS:
        raise ValueError(f"network counts {counts} differ from {EXPECTED_COUNTS}")
    return idx


def read_rho(repo):
    d = json.loads((repo / FROZEN_JSON).read_text())
    if isinstance(d, dict) and "rho" in d:
        return float(d["rho"])
    if isinstance(d, (int, float)):
        return float(d)
    raise ValueError(f"cannot find rho in {FROZEN_JSON}: {d}")


def index_subjects(hcp_root, subjects):
    wanted = set(subjects)
    found = {}
    for p in glob.glob(os.path.join(hcp_root, "**", "network_averaged_SN_FPCN_DMN.npy"), recursive=True):
        parts = set(Path(p).parts)
        hit = parts & wanted
        if len(hit) == 1:
            s = next(iter(hit))
            if s in found:
                raise ValueError(f"subject {s} found in two places: {found[s]} and {os.path.dirname(p)}")
            found[s] = os.path.dirname(os.path.dirname(p))      # .../rsHRF_Schaefer300_TR072 (parent of 'combined')
    missing = sorted(wanted - set(found))
    if missing:
        raise FileNotFoundError(f"no network_averaged file under {hcp_root} for {len(missing)} subjects, e.g. {missing[:5]}")
    return found


# ----------------------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------------------
def make_plots(subjects, dirs, idx, rho, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.RandomState(20261128)
    pick = list(rng.choice(sorted(subjects), size=min(10, len(subjects)), replace=False))
    for s in pick:
        data = load_subject(dirs[s])
        fig, axes = plt.subplots(4, 1, figsize=(12, 10), constrained_layout=True)
        sds = {}
        for ax, sig in zip(axes[:3], SIGNALS):
            runs = signal_runs(sig, data, rho)
            nets = np.vstack(scale_and_average(runs, "U", idx))
            for k, n in enumerate(NET_NAMES):
                ax.plot(nets[:, k], lw=0.5, label=n)
            for b in (1200, 2400, 3600):
                ax.axvline(b, color="k", lw=0.8, ls="--")
            ax.set_title(f"{s}  {sig}, unscaled network series"); ax.legend(loc="upper right", ncol=3)
            sds[sig] = np.array([r.std() for r in scale_and_average(runs, "U", idx)])
        w = 0.25
        for m, sig in enumerate(SIGNALS):
            axes[3].bar(np.arange(4) + (m - 1) * w, [x.mean() for x in [sds[sig][i] for i in range(4)]], w, label=sig)
        axes[3].set_xticks(range(4)); axes[3].set_xticklabels(RUN_NAMES)
        axes[3].set_yscale("log"); axes[3].set_title("network series SD per run (mean of three networks), log scale")
        axes[3].legend()
        fig.savefig(outdir / f"diag27_{s}.png", dpi=110); plt.close(fig)
    return [str(x) for x in pick]


# ----------------------------------------------------------------------------------------
# Self-test (synthetic data only)
# ----------------------------------------------------------------------------------------
def selftest():
    rng = np.random.RandomState(1)
    ok = True

    def check(name, cond):
        nonlocal ok
        print(("PASS  " if cond else "FAIL  ") + name); ok &= bool(cond)

    # Fourier: exact recovery at negligible rho, amplitude invariance, trailing zeros, errors
    from scipy.stats import gamma as _g
    N0, P = 1170, 4
    x = rng.randn(N0, P); x -= x.mean(axis=0)
    t = np.arange(33) * 0.72
    h = _g.pdf(t, 6) - _g.pdf(t, 16) / 6.0           # SPM-form double gamma
    H = np.tile(h[:, None], (1, P))
    y = np.column_stack([np.convolve(x[:, k], H[:, k]) for k in range(P)])   # full convolution
    N = y.shape[0]
    rec = fourier_deconv_matrix(y, H, 1e-8)
    check("fourier: exact recovery at negligible rho (r > 0.999)",
          min(np.corrcoef(rec[:N0, k], x[:, k])[0, 1] for k in range(P)) > 0.999)
    r1 = fourier_deconv_matrix(y, H, 0.1)
    check("fourier: invariant to HRF amplitude", np.allclose(r1, fourier_deconv_matrix(y, 7.0 * H, 0.1)))
    Hpad = np.vstack([H, np.zeros((500, P))])
    check("fourier: invariant to trailing zeros of the HRF", np.allclose(r1, fourier_deconv_matrix(y, Hpad, 0.1)))
    for bad, nm in ((lambda: fourier_deconv_matrix(y, 0 * H, 0.1), "zero HRF"),
                    (lambda: fourier_deconv_matrix(y, H, 0.0), "rho = 0"),
                    (lambda: fourier_deconv_matrix(y[:, :2], H, 0.1), "shape mismatch")):
        try:
            bad(); check(f"fourier: raises on {nm}", False)
        except ValueError:
            check(f"fourier: raises on {nm}", True)

    # scalings
    idx = {"SN": np.arange(0, 3), "FPCN": np.arange(3, 6), "DMN": np.arange(6, 9)}
    runs = [rng.randn(1200, 9) * np.linspace(1, 30, 9) * (1 + r) for r in range(4)]
    nU = scale_and_average(runs, "U", idx)
    nP = scale_and_average(runs, "P", idx)
    nN = scale_and_average(runs, "N", idx)
    check("scaling N: unit SD per run and network", all(np.allclose(n.std(axis=0), 1) for n in nN))
    check("scaling U keeps run amplitude differences", nU[3].std() > 1.5 * nU[0].std())
    zs = [zscore_cols(r) for r in runs]
    check("scaling P equals the mean of z-scored parcels",
          np.allclose(nP[0][:, 0], zs[0][:, :3].mean(axis=1)))
    check("scaling U equals the unweighted parcel mean", np.allclose(nU[0][:, 1], runs[0][:, 3:6].mean(axis=1)))

    # PCMCI + lag rule: planted SN->FPCN effect at lag 2 (coefficient 0.5)
    T = 2400
    d = rng.randn(T, 3)
    for tt in range(2, T):
        d[tt, 1] += 0.5 * d[tt - 2, 0] + 0.3 * d[tt - 1, 1]
    v, p = pcmci_session(d)
    sel = select_coef(v[None], p[None])[0]
    check("lag rule: planted SN->FPCN (lag 2) recovered, coefficient 0.35-0.65", 0.35 < sel[0, 1] < 0.65)
    check("lag rule: unrelated path near zero", abs(sel[1, 2]) < 0.15)
    pn = pcmci_session(rng.randn(T, 3))
    check("pcmci output shapes", pn[0].shape == (3, 3, 5) and pn[1].shape == (3, 3, 5))

    # diagnostics
    heavy = [rng.randn(1200, 3) for _ in range(4)]
    heavy[2][100, :] = 50.0
    dg = series_diag(heavy)
    check("series_diag: a planted spike raises kurtosis and top-1% share",
          dg["kurt"][1].min() > 10 and dg["top1"][1].min() > 0.3)
    dg0 = series_diag([rng.randn(1200, 3) for _ in range(4)])
    check("series_diag: white noise has kurtosis near 0 and AR(1) near 0",
          np.all(np.abs(dg0["kurt"]) < 0.8) and np.all(np.abs(dg0["ar1"]) < 0.08))
    a = rng.randn(200); b = a * 0.5 + rng.randn(200)
    r, lo, hi = r_ci(a, b)
    check("r_ci: interval contains r", lo < r < hi)
    # report helpers on synthetic records, including an arm with no detections
    nrec = 40
    def fake_rec(null_arm=False):
        v = rng.randn(2, 3, 3, 5) * 0.05
        p = np.full((2, 3, 3, 5), 0.5) if null_arm else rng.uniform(0.0001, 0.02, (2, 3, 3, 5))
        return {"val": v, "p": p, "fc": rng.randn(2, 3), "ratio": np.ones(3), "kurt": np.zeros((2, 3)),
                "top1": np.full((2, 3), 0.05), "ar1": np.full((2, 3), 0.1), "neff": np.full((2, 3), 2000.0),
                "edge": np.ones(3)}
    recs = [{"a": fake_rec(), "z": fake_rec(True)} for _ in range(nrec)]
    La, Ma, _, _ = arm_summary("a", recs)
    Lz, Mz, _, _ = arm_summary("z", recs)
    check("arm_summary: finite mean r for a normal arm", np.isfinite(Ma))
    check("arm_summary: no-detection arm gives NaN without error", not np.isfinite(Mz))
    Mdict = {f"{s}|{c}": 0.2 for s in SIGNALS for c in SCALINGS}
    Mdict["raw|U"] = 0.0
    check("classify: S1 and B1 labels", "S1" in classify(Mdict)[0] and "B1" in classify(Mdict)[2])
    Mdict["wiener|U"] = float("nan")
    check("classify: NaN gives 'undefined'", "undefined" in classify(Mdict)[0])
    print("ALL PASSED" if ok else "SOME TESTS FAILED")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["subset", "all", "selftest"], required=True)
    ap.add_argument("--repo", default=None, help="repository root; default: the parent of the folder holding this script if that is 'pipeline', else the current folder")
    ap.add_argument("--hcp-root", default=r"E:\HCP")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--plots", action="store_true")
    ap.add_argument("--repro-informational", action="store_true", help="testing only: do not fail on the reproduction check")
    ap.add_argument("--skip-frozen-check", action="store_true", help="testing only")
    a = ap.parse_args()
    if a.mode == "selftest":
        sys.exit(selftest())

    here = Path(__file__).resolve().parent
    repo = Path(a.repo).resolve() if a.repo else (here.parent if here.name == "pipeline" else Path.cwd())
    rep_path = repo / "docs" / f"diag27_{a.mode}_report.txt"
    csv_path = repo / "docs" / f"diag27_{a.mode}_subjects.csv"
    if rep_path.exists() or csv_path.exists():
        sys.exit(f"output exists ({rep_path.name} or {csv_path.name}); single-use outputs. Nothing run.")
    if not a.skip_frozen_check:
        prob = check_frozen(repo)
        if prob:
            sys.exit("frozen-file check failed, nothing run:\n  " + "\n  ".join(prob))
    idx = read_mapping(repo)
    rho = read_rho(repo)
    tab = pd.read_csv(repo / "docs" / "analysis_table_864_fc.csv", usecols=["subject"], dtype={"subject": str})
    subjects = list(tab["subject"])
    if len(subjects) != 864 or len(set(subjects)) != 864:
        sys.exit("analysis table does not have 864 unique subjects")
    if a.mode == "subset":
        sub = pd.read_csv(repo / "docs" / "qc_fixed_lag_report_subjects.csv", usecols=["subject", "in_subset150"],
                          dtype={"subject": str})
        subjects = [s for s, f in zip(sub["subject"], sub["in_subset150"]) if str(f).lower() in ("true", "1")]
        if len(subjects) != 150:
            sys.exit(f"subset has {len(subjects)} subjects, expected 150")
        if not set(subjects) <= set(tab["subject"]):
            sys.exit("subset subjects not all in the analysis table")
    subjects = sorted(subjects)
    dirs = index_subjects(a.hcp_root, subjects)
    print(f"{len(subjects)} subjects, rho = {rho}, workers = {a.workers}", flush=True)

    jobs = [(s, dirs[s], idx, rho) for s in subjects]
    results = {}
    t0 = time.time()
    if a.workers == 1:
        for k, j in enumerate(jobs, 1):
            results[j[0]] = process_subject(j)
            if k % 10 == 0:
                print(f"  {k}/{len(jobs)}  {time.time() - t0:.0f}s", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            futs = {ex.submit(process_subject, j): j[0] for j in jobs}
            for k, f in enumerate(as_completed(futs), 1):
                results[futs[f]] = f.result()        # any failure aborts before anything is written
                if k % 10 == 0:
                    print(f"  {k}/{len(jobs)}  {time.time() - t0:.0f}s", flush=True)
    recs = [results[s] for s in subjects]

    L = [f"Section 15.27 diagnostic, mode {a.mode}, N = {len(subjects)}, rho = {rho}",
         f"Script SHA-256: {sha256(Path(__file__))}", "No outcome, covariate or FC column of the analysis table was read.", ""]
    md = max(r["map_maxdiff"] for r in recs)
    map_ok = md <= 1e-8
    L.append(f"Mapping check (unscaled network mean of the stored Wiener parcels vs stored network series): max abs diff {md:.2e} -> {'PASS' if map_ok else 'FAIL'}")

    summaries, M, rels, fcr = {}, {}, {}, {}
    for arm in ARMS:
        lines, m, rel, fm = arm_summary(arm, recs)
        summaries[arm] = lines; M[arm] = m; rels[arm] = rel; fcr[arm] = fm
    repro_ok = map_ok
    L.append("Reproduction of values already recorded in the spec (selected-coefficient r, tolerance 0.0006):")
    for arm, (target, src) in REPRO[a.mode].items():
        diffs = [abs(x - y) for x, y in zip(rels[arm], target)]
        ok = bool(np.all(np.isfinite(diffs))) and max(diffs) <= REPRO_TOL
        repro_ok &= ok
        L.append(f"  {arm:10s} vs {src}: max abs diff {max(diffs):.4f} -> {'PASS' if ok else 'FAIL'}")
    if not repro_ok and not a.repro_informational:
        L.insert(2, "*** REPRODUCTION CHECK FAILED. NOTHING BELOW IS TO BE INTERPRETED. ***")
    L.append("")

    L.append("=== A. Arms (identical averaging and frozen PCMCI in every arm) ===")
    for arm in ARMS:
        L.append(f"\n[{arm}]  mean selected-coefficient r {M[arm]:+.3f}; mean FC REST1-REST2 r {fcr[arm]:+.3f}")
        L += summaries[arm]
    L.append("\n=== B. Series diagnostics per arm ===")
    for arm in ARMS:
        L.append(f"\n[{arm}]")
        L += series_summary(arm, recs)
    L.append("\n=== C. Parcel amplitude heterogeneity (parcels entering the unscaled network mean) ===")
    for sig in SIGNALS:
        pr = np.stack([r[f"{sig}|psd"]["psd_pr"] for r in recs]); mm = np.stack([r[f"{sig}|psd"]["psd_maxmed"] for r in recs])
        L.append(f"[{sig}] participation ratio of parcel SD (SN has 39, FPCN 48, DMN 58 parcels) median per network: "
                 + ", ".join(f"{NET_NAMES[k]} {np.median(pr[:, :, k]):.1f}" for k in range(3))
                 + f"; max/median parcel SD p5/p50/p95: {pct(mm)}")
        rm = [r[f"{sig}|psd"]["psd_runratio_med"] for r in recs]; r95 = [r[f"{sig}|psd"]["psd_runratio_p95"] for r in recs]
        L.append(f"[{sig}] per-parcel SD ratio between the largest and smallest run: subject median p5/p50/p95 {pct(rm)}; "
                 f"subject 95th percentile p5/p50/p95 {pct(r95)}")
    L.append("\n=== D. Labels under the rules of Section 15.27 (descriptive) ===")
    L += classify(M)
    L.append("")
    rep_path.write_text("\n".join(L) + "\n")

    rows = []
    for r in recs:
        for arm in ARMS:
            sel = select_coef(r[arm]["val"], r[arm]["p"])
            row = {"subject": r["subject"], "arm": arm}
            for s in range(2):
                for (i, j), nm in zip(CROSS, CROSS_NAMES):
                    row[f"sel_S{s + 1}_{nm}"] = sel[s, i, j]
                    row[f"mci1_S{s + 1}_{nm}"] = r[arm]["val"][s, i, j, 0]
                for k, nm in enumerate(FC_NAMES):
                    row[f"fc_S{s + 1}_{nm}"] = r[arm]["fc"][s, k]
                for k, n in enumerate(NET_NAMES):
                    row[f"kurt_S{s + 1}_{n}"] = r[arm]["kurt"][s, k]
                    row[f"top1_S{s + 1}_{n}"] = r[arm]["top1"][s, k]
                    row[f"ar1_S{s + 1}_{n}"] = r[arm]["ar1"][s, k]
            for k, n in enumerate(NET_NAMES):
                row[f"runsd_ratio_{n}"] = r[arm]["ratio"][k]
                row[f"edge_{n}"] = r[arm]["edge"][k]
            rows.append(row)
    pd.DataFrame(rows).to_csv(csv_path, index=False)
    print(f"wrote {rep_path} and {csv_path}")
    if a.plots:
        pick = make_plots(subjects, dirs, idx, rho, repo / "docs" / "diag27_plots")
        print("plots for subjects:", pick)
    print("\n".join(L[:12]))


if __name__ == "__main__":
    main()
