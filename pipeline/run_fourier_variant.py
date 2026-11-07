r"""
run_fourier_variant.py  (post-registration, outcome-blind; spec Section 15.25, Stages 1 and 2 feature construction)

The Fourier arm of the registered Wiener-versus-Fourier comparison. Per subject, from files already on disk:
  1. loads the four stored parcellated BOLD runs (...\rsHRF_Schaefer300_TR072\bold\REST{1,2}_{LR,RL}_1200x300.npy) and the stored
     effective HRFs of the same runs (...\hrf\REST*_effective_hrf.npy, one zero-padded column per parcel);
  2. deconvolves every run and parcel with fourier_deconv.fourier_deconv_matrix at the frozen rho (docs\fourier_rho.json);
  3. concatenates REST1_LR, REST1_RL, REST2_LR, REST2_RL (4800 x 300) with no scaling, averages the parcels of each network (unweighted;
     frozen mapping CSV in row order, checked for every subject against the stored deconvolved matrix and network series, atol 1e-8);
  4. runs the frozen PCMCI call (run_pcmci.py) on REST1 (rows 1-2400), REST2 (rows 2401-4800) and all 4800 frames; the min-p selected
     coefficients of the 4800-frame run are the ec_* values; the three network FC edges (Fisher z over 4800 frames) are the fc_* values.
Modes: subset = the 150 subjects flagged in_subset150 (Stage 1, reliability); all = all 864 (Stage 2 features). Reads no outcome,
covariate or FC column of the analysis table. Outputs: a text report and a per-subject CSV (local, gitignored).
The report holds REST1-versus-REST2 reliability (qc_fixed_lag_diagnostic.report_block), the same block for the Wiener-deconvolved
values of the same subjects, group means by session, and the per-subject agreement of the Fourier network series with the stored
Wiener network series.

Usage (repo root, Windows):
  py pipeline\run_fourier_variant.py subset E:\HCP mapping\schaefer300_17network_mapping.csv docs\qc_fixed_lag_report_subjects.csv docs\fourier_rho.json docs\POST_REGISTRATION_CHECKSUMS.txt docs\fourier_subset_report.txt 8
Aborts, writing nothing, if a frozen script or fourier_rho.json differs from its recorded SHA-256, if an output exists, or on any missing
file, non-finite value, shape mismatch or mapping mismatch.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import hashlib
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import run_pcmci as rp
import qc_fixed_lag_diagnostic as dg
import qc_group_mean_sessions as gm
import run_nodeconv_variant as nv
import make_h6_features as mk
import fourier_deconv as fd

NET = rp.NETWORKS
RUNS = nv.RUNS
EXPECTED = {"subset": 150, "all": 864}
FROZEN = ["run_pcmci.py", "qc_fixed_lag_diagnostic.py", "qc_group_mean_sessions.py", "run_nodeconv_variant.py",
          "make_h6_features.py", "fourier_deconv.py"]


def verify_frozen(chk, rho_json, here=HERE):
    rec = dg.recorded_hashes(chk)
    files = [Path(here) / f for f in FROZEN] + [Path(rho_json)]
    bad = [f.name for f in files if rec.get(f.name.lower()) != hashlib.sha256(f.read_bytes()).hexdigest()]
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad)); sys.exit(1)


def load_rho(rho_json):
    rho = float(json.loads(Path(rho_json).read_text(encoding="utf-8"))["rho"])
    if not (np.isfinite(rho) and rho > 0):
        raise ValueError("bad rho")
    return rho


def fourier_series(base, rho):
    """4800 x 300 Fourier-deconvolved matrix of one subject (base = ...\rsHRF_Schaefer300_TR072)."""
    parts = []
    for r in RUNS:
        b = np.load(base / "bold" / f"{r}_1200x300.npy").astype(float)
        h = np.load(base / "hrf" / f"{r}_effective_hrf.npy").astype(float)
        if b.shape != (1200, 300) or h.ndim != 2 or h.shape[1] != 300 or not np.all(np.isfinite(b)) or not np.all(np.isfinite(h)):
            raise ValueError(f"bad BOLD or HRF for {r}: {b.shape}, {h.shape}")
        parts.append(fd.fourier_deconv_matrix(b, h, rho))
    x = np.vstack(parts)
    if x.shape != (4800, 300) or not np.all(np.isfinite(x)):
        raise ValueError(f"bad Fourier series {x.shape}")
    return x


def process(args):
    sid, root, idx, rho = args
    base = Path(root) / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072"
    comb = np.load(base / "combined" / "REST1_REST2_PCMCI_deconvolved_4800x300.npy")
    stored = np.load(base / "combined" / "network_averaged_SN_FPCN_DMN.npy")
    if comb.shape != (4800, 300) or stored.shape != (4800, 3):
        raise ValueError(f"{sid}: unexpected stored shapes {comb.shape}, {stored.shape}")
    if not np.allclose(nv.net_average(comb, idx), stored, atol=1e-8, rtol=0):
        raise ValueError(f"{sid}: mapping row order does not reproduce the stored network series")
    net = nv.net_average(fourier_series(base, rho), idx)
    if not np.all(np.isfinite(net)) or np.any(net.std(axis=0) == 0):
        raise ValueError(f"{sid}: bad Fourier network series")
    row = dg.subject_row(sid, net)
    full = dg.session_stats(net)
    for a in NET:
        for b in NET:
            if a != b:
                row[f"ec_{a}_{b}"] = full[f"sel_{a}_{b}"]
    for (a, b), v in mk.fisher_edges(net).items():
        row[f"fc_{a}_{b}"] = v
    for j, n in enumerate(NET):
        row[f"corr_wiener_{n}"] = float(np.corrcoef(net[:, j], stored[:, j])[0, 1])
    return row


def agreement_block(d):
    L = ["Agreement of the Fourier network series with the stored Wiener network series (per-subject Pearson r over 4800 frames):"]
    for n in NET:
        v = d[f"corr_wiener_{n}"].to_numpy(float)
        L.append(f"{n:5} mean {v.mean():6.3f}  SD {v.std(ddof=1):6.3f}  min {v.min():6.3f}  max {v.max():6.3f}")
    return L


def run(mode, root, mapping, subj_csv, rho_json, chk, out_txt, jobs, expected_n=None, here=None):
    out_txt = Path(out_txt); out_csv = out_txt.with_name(out_txt.stem + "_subjects.csv")
    if out_txt.exists() or out_csv.exists():
        print(f"ABORT: {out_txt} or {out_csv} exists."); sys.exit(1)
    if mode not in EXPECTED:
        print("ABORT: mode must be 'subset' or 'all'"); sys.exit(1)
    expected_n = EXPECTED[mode] if expected_n is None else expected_n
    verify_frozen(chk, rho_json, here or HERE)
    rho = load_rho(rho_json)
    sc = pd.read_csv(subj_csv, dtype={"subject": str})
    sel = sc if mode == "all" else sc[sc["in_subset150"].astype(bool)]
    subs = sorted(sel["subject"], key=int)
    if len(subs) != expected_n or len(set(subs)) != expected_n:
        raise ValueError(f"expected {expected_n} unique subjects, found {len(subs)}")
    idx = nv.load_mapping_indices(mapping)
    args = [(s, root, idx, rho) for s in subs]
    if jobs > 1:
        with Pool(jobs) as pool:
            rows = pool.map(process, args, chunksize=2)
    else:
        rows = [process(a) for a in args]
    d = pd.DataFrame(rows)
    L = [f"Fourier deconvolution arm ({mode}; n = {len(d)}; outcome-blind; spec 15.25). rho = {rho} (frozen, docs\\fourier_rho.json).",
         "Series: stored parcellated BOLD deconvolved per run and parcel with the stored effective HRF (peak-normalised), 4 runs concatenated,",
         "no scaling, unweighted network means, frozen PCMCI call. Mapping row order verified against the stored network series for every subject.", ""]
    L += dg.report_block(d, f"Fourier deconvolution, {mode}") + [""]
    L += dg.report_block(sc[sc["subject"].isin(subs)].reset_index(drop=True), f"Wiener deconvolution (primary), same {len(subs)} subjects") + [""]
    L += gm.build(d) + [""] + agreement_block(d)
    txt = "\n".join(L) + "\n"
    out_txt.write_text(txt, encoding="utf-8"); d.to_csv(out_csv, index=False); print(txt)


def main():
    if len(sys.argv) != 9:
        print(__doc__); sys.exit(1)
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6], sys.argv[7], int(sys.argv[8]))


if __name__ == "__main__":
    main()
