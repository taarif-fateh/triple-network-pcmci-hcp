r"""
qc_testretest_network_fallback.py  (post-registration, outcome-blind, post hoc relative to the H2/H3 run; spec 15.14)

For every analysed subject (864):
  * Reuses the ORIGINAL frozen network_averaged_SN_FPCN_DMN.npy (4800x3), the
    input to the primary PCMCI analysis. First/last 2400 rows represent REST1/REST2.
    Frozen PCMCI settings/aggregation are imported from run_pcmci.py. Session
    assignment is checked independently against stored 2400x300 deconvolved arrays.
  * Uses ptseries parcel-name metadata for network-level HRF/event summaries only
    IF present. If absent, reports all-parcel HRF/event summaries and explicitly
    omits network-level comparisons; NEVER assumes atlas/order alignment.
Reported: session-to-session EC and FC reliability, reciprocal asymmetry and sum,
original-combined-vs-split coefficient consistency, and available HRF/event/motion QC.
The pre-specified subset of 150 subjects (seed 20261030) is reported alongside
all 864. This is descriptive and post-outcome; it changes no primary inputs,
exclusions or findings. Analysis table read: subject, mean_fd_all, EC and lag columns;
no behavioural outcomes or PMAT.

Usage (repo root, Windows):
  py pipeline\qc_testretest_network_fallback.py E:\HCP mapping\schaefer300_17network_mapping.csv docs\analysis_table_864_fc.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\qc_testretest_report.txt 8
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

import average_networks as an            # frozen
import run_pcmci as rp                   # frozen
from tigramite import data_processing as pp
from tigramite.independence_tests.parcorr import ParCorr
from tigramite.pcmci import PCMCI

warnings.filterwarnings("ignore", category=RuntimeWarning)
SEED_SUBSET = 20261030
N_SUBSET = 150
NET = rp.NETWORKS                                   # SN, FPCN, DMN
PATHS = [f"{a}_{b}" for a in NET for b in NET if a != b]
PAIRS = [("SN", "FPCN"), ("FPCN", "DMN"), ("SN", "DMN")]
RUNS = ["REST1_LR", "REST1_RL", "REST2_LR", "REST2_RL"]
OUTCOME_COLS = {"dccs", "flanker", "wm_2bk_acc", "pmat24"}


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
    for f in (HERE / "run_pcmci.py", HERE / "average_networks.py"):
        h = hashlib.sha256(f.read_bytes()).hexdigest()
        if rec.get(f.name.lower()) != h:
            bad.append(f.name)
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad)); sys.exit(1)


def sdir(root, sid):
    return Path(root) / sid / f"{sid}_Rest3TRecommended"


def pcmci_coefs(data):
    df = pp.DataFrame(np.asarray(data, float), var_names=NET)
    res = PCMCI(dataframe=df, cond_ind_test=ParCorr(significance="analytic"),
                verbosity=0).run_pcmci(tau_min=rp.TAU_MIN, tau_max=rp.TAU_MAX,
                                       pc_alpha=rp.PC_ALPHA, alpha_level=rp.ALPHA)
    out = {}
    for i, a in enumerate(NET):
        for j, b in enumerate(NET):
            if i != j:
                c, lag, p = rp.aggregate_pair(res["val_matrix"], res["p_matrix"], i, j)
                out[f"{a}_{b}"] = (c, lag)
    return out


def fc_edges(series):
    r = np.corrcoef(series, rowvar=False)
    return {"SN_FPCN": np.arctanh(r[0, 1]), "FPCN_DMN": np.arctanh(r[1, 2]), "SN_DMN": np.arctanh(r[0, 2])}


def event_counts(arr):
    """Per-parcel event counts from an event_bold array (object array of index lists, or a
    numeric (T,300)/(300,T) array whose non-zero entries are events)."""
    if arr.dtype == object:
        c = np.array([len(np.atleast_1d(x)) for x in arr], float)
    elif arr.ndim == 2 and 300 in arr.shape:
        ax = 0 if arr.shape[1] == 300 else 1      # sum over the time axis
        c = (np.asarray(arr) != 0).sum(axis=ax).astype(float)
    else:
        raise ValueError(f"unrecognised event_bold layout: shape {arr.shape}, dtype {arr.dtype}")
    if len(c) != 300:
        raise ValueError(f"expected 300 parcels in event_bold, got {len(c)}")
    return c


def process(args):
    sid, root, mapping_csv = args
    d = sdir(root, sid) / "rsHRF_Schaefer300_TR072"
    comb = d / "combined"
    out = {"subject": sid}

    # The original frozen network-average series (the exact input of the primary PCMCI
    # analysis) is already mapped by parcel *name*. Reuse it to avoid needing an
    # archived ptseries.nii, which may have been deleted during disk management.
    net_full = np.load(comb / "network_averaged_SN_FPCN_DMN.npy", mmap_mode="r")
    if net_full.shape != (4800, 3) or not np.all(np.isfinite(net_full)):
        raise ValueError(f"{sid}: invalid original network-averaged series: {net_full.shape}")

    # HRF/event *network-specific* summaries require a verified parcel-column map.
    # Never silently assume the atlas CSV order matches the original ptseries order.
    ptseries = (sdir(root, sid) / sid / "MNINonLinear" / "Results" /
                "rfMRI_REST1_LR" / "REST1_LR_Schaefer300.ptseries.nii")
    idx = None
    if ptseries.exists():
        names = an.get_subject_parcel_names(ptseries)
        idx = an.build_network_indices(names, an.load_mapping(Path(mapping_csv)))
    out["parcel_order_available"] = idx is not None

    hp = pd.read_csv(d / "hrf" / "hrf_parameters.csv")
    if set(hp["run"]) != set(RUNS) or hp.groupby("run")["roi"].nunique().min() != 300:
        raise ValueError(f"{sid}: hrf_parameters.csv: unexpected runs/ROIs")
    ev = {run: event_counts(np.load(d / "hrf" / f"{run}_event_bold.npy", allow_pickle=True))
          for run in RUNS}
    out["hrf_lag_all"] = float(hp["lag_seconds"].mean())
    out["events_all"] = float(np.mean([ev[r].mean() for r in RUNS]))
    for net in NET:
        if idx is None:
            out[f"hrf_lag_{net}"] = np.nan
            out[f"events_{net}"] = np.nan
        else:
            rois = np.array(idx[net]) + 1
            out[f"hrf_lag_{net}"] = float(np.mean([
                hp[(hp["run"] == r) & hp["roi"].isin(rois)]["lag_seconds"].mean()
                for r in RUNS]))
            out[f"events_{net}"] = float(np.mean([
                ev[r][np.array(idx[net])].mean() for r in RUNS]))

    # Independent proof that the session slices of the saved 4800-parcel matrix are
    # correctly assigned to REST1 and REST2. This needs no ptseries or parcel labels.
    prep = np.load(comb / "REST1_REST2_PCMCI_deconvolved_4800x300.npy", mmap_mode="r")
    if prep.shape != (4800, 300):
        raise ValueError(f"{sid}: prepared matrix has unexpected shape {prep.shape}")
    sl = {1: prep[:2400], 2: prep[2400:]}
    f = {1: np.load(comb / "REST1_deconvolved_2400x300.npy", mmap_mode="r"),
         2: np.load(comb / "REST2_deconvolved_2400x300.npy", mmap_mode="r")}
    if f[1].shape != (2400, 300) or f[2].shape != (2400, 300):
        raise ValueError(f"{sid}: incorrect session deconvolution shapes")
    col = lambda a, b: np.mean([
        np.corrcoef(a[:, k], b[:, k])[0, 1] for k in range(0, 300, 10)])
    c11, c22, c12, c21 = col(sl[1], f[1]), col(sl[2], f[2]), col(sl[1], f[2]), col(sl[2], f[1])
    out["order_corr_min"] = float(min(c11, c22))
    if not (c11 > 0.95 and c22 > 0.95 and c11 > c12 + 0.1 and c22 > c21 + 0.1):
        raise ValueError(f"{sid}: session order mismatch: {c11:.3f},{c22:.3f},{c12:.3f},{c21:.3f}")

    for sess, net in ((1, net_full[:2400]), (2, net_full[2400:])):
        co = pcmci_coefs(net)
        for p in PATHS:
            out[f"ec{sess}_{p}"], lag = co[p]
            out[f"lag{sess}_{p}"] = np.nan if lag is None else lag
        for key, val in fc_edges(net).items():
            out[f"fc{sess}_{key}"] = float(val)
    return out


# ---------------------------------------------------------------- statistics
def icc21(a, b):
    x = np.column_stack([a, b]); n, k = x.shape; gm = x.mean()
    msr = k * np.sum((x.mean(1) - gm) ** 2) / (n - 1)
    msc = n * np.sum((x.mean(0) - gm) ** 2) / (k - 1)
    sse = np.sum((x - x.mean(1, keepdims=True) - x.mean(0, keepdims=True) + gm) ** 2)
    mse = sse / ((n - 1) * (k - 1))
    return float((msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n))


def rel_row(label, a, b, signs=True):
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return f"{label:22} not computable: constant across subjects in one session (n nonzero: {int((a != 0).sum())} / {int((b != 0).sum())})"
    r = stats.pearsonr(a, b)[0]; rho = stats.spearmanr(a, b)[0]
    extra = ""
    if signs:
        nz = (a != 0) & (b != 0)
        extra = f"  both-nonzero {100*nz.mean():5.1f}%  sign-agree|both-nz {100*np.mean(np.sign(a[nz]) == np.sign(b[nz])):5.1f}%" if nz.sum() else ""
    return f"{label:22} r {r:6.3f}  rho {rho:6.3f}  ICC(2,1) {icc21(a, b):6.3f}  SB-projected r {2*r/(1+r) if r > -1 else np.nan:6.3f}{extra}"


def report_block(d, title):
    L = [f"-- {title} (n = {len(d)}) --", "EC coefficients, REST1 vs REST2 (0 = not significant in that session):"]
    for p in PATHS:
        L.append(rel_row(p, d[f"ec1_{p}"].to_numpy(), d[f"ec2_{p}"].to_numpy()))
    L.append("Reciprocal asymmetry (ec_AB - ec_BA) and sum (ec_AB + ec_BA):")
    for a, b in PAIRS:
        for nm, sg in (("asym", -1), ("sum", 1)):
            x1 = d[f"ec1_{a}_{b}"] + sg * d[f"ec1_{b}_{a}"]; x2 = d[f"ec2_{a}_{b}"] + sg * d[f"ec2_{b}_{a}"]
            L.append(rel_row(f"{nm} {a}-{b}", x1.to_numpy(), x2.to_numpy(), signs=False))
    L.append("FC edges (Fisher z), REST1 vs REST2 (benchmark):")
    for p in ("SN_FPCN", "FPCN_DMN", "SN_DMN"):
        L.append(rel_row(f"fc {p}", d[f"fc1_{p}"].to_numpy(), d[f"fc2_{p}"].to_numpy(), signs=False))
    return L


def run(root, mapping_csv, table, chk, out_txt, jobs):
    verify_frozen(chk)
    head = pd.read_csv(table, nrows=0).columns
    use = ["subject", "mean_fd_all"] + [c for c in head if c.startswith(("ec_", "lag_"))]
    assert not OUTCOME_COLS & set(use)
    tb = pd.read_csv(table, usecols=use, dtype={"subject": str})
    subs = sorted(tb["subject"], key=int)
    if len(subs) != 864 or len(set(subs)) != 864:
        raise ValueError("expected 864 unique subject IDs")
    args = [(s, root, mapping_csv) for s in subs]
    if jobs > 1:
        with Pool(jobs) as pool:
            rows = pool.map(process, args, chunksize=4)
    else:
        rows = [process(a) for a in args]
    d = pd.DataFrame(rows).merge(tb, on="subject", validate="one_to_one")
    mapped_n = int(d["parcel_order_available"].sum())
    rng = np.random.default_rng(SEED_SUBSET)
    sub = set(np.array(subs)[np.sort(rng.choice(len(subs), min(N_SUBSET, len(subs)), replace=False))])
    d["in_subset150"] = d["subject"].isin(sub)

    L = ["Test-retest and HRF QC (outcome-blind; run after the H2/H3 run; descriptive only).",
         f"Subjects: {len(d)}; pre-specified subset (seed {SEED_SUBSET}): {int(d.in_subset150.sum())}.",
         f"Session = 2400 frames (half of the 4800 used for the primary coefficients); SB-projected r = 2r/(1+r) is the\nreliability expected at 4800 frames. Slice/session-file agreement (min column corr over subjects): {d['order_corr_min'].min():.3f}.\n"]
    L += report_block(d, "all subjects") + [""] + report_block(d[d.in_subset150], "pre-specified subset") + [""]
    L.append(f"Verified ptseries parcel labels available for {mapped_n}/{len(d)} subjects."
             " Original network-level series used for REST1/REST2 regardless.")
    if mapped_n < len(d):
        L.append("Network-specific HRF lag/event-rate comparisons are omitted because the"
                 " source parcel column labels are missing for some subjects."
                 " Global (all-parcel) HRF/event summaries remain available.")
    L.append("")

    L.append("Full-data (4800-frame) coefficient vs mean of the two session coefficients, Pearson r:")
    for p in PATHS:
        L.append(f"  {p:10} {np.corrcoef(d[f'ec_{p}'], (d[f'ec1_{p}'] + d[f'ec2_{p}'])/2)[0,1]:6.3f}")

    flag = (d[[f"ec_{p}" for p in PATHS]].abs() > 0.6).any(axis=1)
    L.append(f"\nSubjects with any |ec| > 0.6 in the 4800-frame table: {int(flag.sum())} of {len(d)}.")
    L.append(f"{'variable':16} {'median flagged':>15} {'median others':>14} {'Mann-Whitney p':>15}")
    cols = ([f"hrf_lag_{n}" for n in NET] + [f"events_{n}" for n in NET] if mapped_n == len(d)
            else ["hrf_lag_all", "events_all"]) + ["mean_fd_all"]
    for c in cols:
        a, b = d.loc[flag, c], d.loc[~flag, c]
        pv = stats.mannwhitneyu(a, b).pvalue if len(a) > 2 else np.nan
        L.append(f"{c:16} {a.median():15.3f} {b.median():14.3f} {pv:15.3g}")

    if mapped_n == len(d):
        L.append("\nSpearman correlation across subjects of each coefficient with the HRF-lag difference between its networks")
        L.append("(source minus target, seconds), and with the event-count difference:")
        for a, b in [(x, y) for x in NET for y in NET if x != y]:
            dl = d[f"hrf_lag_{a}"] - d[f"hrf_lag_{b}"]; de = d[f"events_{a}"] - d[f"events_{b}"]
            if d[f"ec_{a}_{b}"].nunique() < 2:
                L.append(f"  ec_{a}_{b:5} constant across subjects; not computable"); continue
            r1 = stats.spearmanr(d[f"ec_{a}_{b}"], dl); r2 = stats.spearmanr(d[f"ec_{a}_{b}"], de)
            L.append(f"  ec_{a}_{b:5} vs lag diff rho {r1[0]:6.3f} (p {r1[1]:.2g});  vs event diff rho {r2[0]:6.3f} (p {r2[1]:.2g})")
        L.append("Reciprocal asymmetry (ec_AB - ec_BA) vs lag difference (A minus B):")
        for a, b in PAIRS:
            asy = d[f"ec_{a}_{b}"] - d[f"ec_{b}_{a}"]
            if asy.nunique() < 2:
                L.append(f"  {a}-{b}: asymmetry constant across subjects; not computable"); continue
            r1 = stats.spearmanr(asy, d[f"hrf_lag_{a}"] - d[f"hrf_lag_{b}"])
            L.append(f"  {a}-{b}: rho {r1[0]:6.3f} (p {r1[1]:.2g})")
        L.append("Network-mean HRF lag (s), median [IQR] across subjects: " + "; ".join(
            f"{n} {d[f'hrf_lag_{n}'].median():.2f} [{d[f'hrf_lag_{n}'].quantile(.25):.2f}-{d[f'hrf_lag_{n}'].quantile(.75):.2f}]" for n in NET))
    
    else:
        L.append("\nSource-target HRF lag/event difference analyses unavailable: parcel labels"
                 " needed to derive verified network-specific HRF/event summaries.")
        L.append("Global HRF lag (seconds), median [IQR]: "
                 f"{d['hrf_lag_all'].median():.2f} "
                 f"[{d['hrf_lag_all'].quantile(.25):.2f}-{d['hrf_lag_all'].quantile(.75):.2f}]")

    # reproduction check: recompute 4800-frame PCMCI on frozen network data for 3 subjects
    worst = 0.0
    for sid in subs[:3]:
        d_ = sdir(root, sid) / "rsHRF_Schaefer300_TR072" / "combined"
        net = np.load(d_ / "network_averaged_SN_FPCN_DMN.npy")
        co = pcmci_coefs(net)
        row = tb[tb.subject == sid].iloc[0]
        worst = max(worst, max(abs(co[p][0] - row[f"ec_{p}"]) for p in PATHS))
    L.append(f"\nReproduction check (first 3 subjects, 4800 frames recomputed vs analysis table): max |difference| = {worst:.2e}")
    if worst > 1e-6:
        L.append("WARNING: recomputed coefficients differ from the table.")

    txt = "\n".join(L) + "\n"
    if Path(out_txt).exists() or Path(out_txt).with_name(Path(out_txt).stem + "_subjects.csv").exists():
        raise FileExistsError("QC output already exists; use a new filename to preserve previous runs")
    Path(out_txt).write_text(txt, encoding="utf-8")
    d.to_csv(Path(out_txt).with_name(Path(out_txt).stem + "_subjects.csv"), index=False)
    print(txt)


def main():
    if len(sys.argv) != 7:
        print(__doc__); sys.exit(1)
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6]))


if __name__ == "__main__":
    main()
