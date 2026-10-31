r"""
make_h6_features.py  (post-registration, outcome-blind; spec Section 15.21; features for H6(b) and H6(c))

From the stored DECONVOLVED series of each subject it builds
  * session FC for H6(c): the three network-level Fisher-z edges (SN-FPCN, FPCN-DMN, SN-DMN) over REST1
    (rows 1-2400 of the stored 4800 x 3 network series) and over REST2 (rows 2401-4800)
    -> docs\session_fc_864.csv (subject, fc_<edge>__s1, fc_<edge>__s2)
  * parcel FC for H6(b): Fisher-z Pearson correlation of the 145 triple-network parcels
    (SN 39, FPCN 48, DMN 58; mapping order within network) over all 4,800 frames, upper triangle
    (10,440 edges), float64 -> a .npy file, rows in the same subject order as the csv.

Checks before anything is written (any failure stops the script, nothing is written):
  - the FC function reproduces the table's fc_* columns on the stored 4,800-frame network series (atol 1e-9)
  - the unweighted mean of the 145 selected parcel columns reproduces the stored network series (atol 1e-8)
  - 145 parcels in total, finite values, |r| < 1, no zero-variance column
Reads from the analysis table ONLY `subject` and the three fc_* columns.

Usage (repo root, Windows):
  py pipeline\make_h6_features.py docs\analysis_table_864_fc.csv E:\HCP mapping\schaefer300_17network_mapping.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\session_fc_864.csv E:\HCP\h6b\parcel_fc_864.npy
The .npy goes OUTSIDE the repo (it is a per-subject feature matrix, not for commit or OSF).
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

EDGES = [("SN", "FPCN"), ("FPCN", "DMN"), ("SN", "DMN")]
FROZEN = ["run_nodeconv_variant.py", "qc_fixed_lag_diagnostic.py", "run_pcmci.py"]
N_PARCELS = 145


def verify_frozen(chk, here=HERE):
    rec = dg.recorded_hashes(chk)
    bad = [f for f in FROZEN if rec.get(f.lower()) != hashlib.sha256((Path(here) / f).read_bytes()).hexdigest()]
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad)); sys.exit(1)


def fisher_edges(x):
    """Three network edges from an (T x 3) series, column order SN, FPCN, DMN."""
    x = np.asarray(x, float)
    if x.ndim != 2 or x.shape[1] != 3 or not np.all(np.isfinite(x)) or np.any(x.std(axis=0) == 0):
        raise ValueError(f"bad series {x.shape}")
    r = np.corrcoef(x, rowvar=False)
    out = {}
    for a, b in EDGES:
        v = r[nv.NET.index(a), nv.NET.index(b)]
        if not abs(v) < 1:
            raise ValueError("|r| >= 1")
        out[(a, b)] = float(np.arctanh(v))
    return out


def parcel_fc(x):
    """Fisher-z upper triangle of the parcel correlation matrix (T x p)."""
    x = np.asarray(x, float)
    if x.ndim != 2 or not np.all(np.isfinite(x)) or np.any(x.std(axis=0) == 0):
        raise ValueError(f"bad parcel series {x.shape}")
    r = np.corrcoef(x, rowvar=False)
    v = r[np.triu_indices(x.shape[1], 1)]
    if not np.all(np.abs(v) < 1):
        raise ValueError("|r| >= 1 in parcel FC")
    return np.arctanh(v)


def run(table, root, mapping, chk, out_csv, out_npy, expected_n=864, skip_frozen=False):
    out_csv, out_npy = Path(out_csv), Path(out_npy)
    for o in (out_csv, out_npy):
        if o.exists():
            print(f"ABORT: {o} exists."); sys.exit(1)
    if not skip_frozen:
        verify_frozen(chk)
    cols = ["subject"] + [f"fc_{a}_{b}" for a, b in EDGES]
    t = pd.read_csv(table, usecols=cols, dtype={"subject": str})
    if len(t) != expected_n or t["subject"].duplicated().any():
        raise ValueError(f"need {expected_n} unique subjects in the table")
    t = t.sort_values("subject", key=lambda s: s.astype(int)).reset_index(drop=True)
    idx = nv.load_mapping_indices(mapping)
    pidx = idx["SN"] + idx["FPCN"] + idx["DMN"]
    if len(pidx) != N_PARCELS or len(set(pidx)) != N_PARCELS:
        raise ValueError(f"expected {N_PARCELS} distinct triple-network parcels, found {len(pidx)}")
    rows, mats = [], []
    for k, sid in enumerate(t["subject"]):
        base = Path(root) / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072" / "combined"
        stored = np.load(base / "network_averaged_SN_FPCN_DMN.npy")
        comb = np.load(base / "REST1_REST2_PCMCI_deconvolved_4800x300.npy")
        if stored.shape != (4800, 3) or comb.shape != (4800, 300):
            raise ValueError(f"{sid}: unexpected shapes {stored.shape}, {comb.shape}")
        if not np.allclose(nv.net_average(comb, idx), stored, atol=1e-8, rtol=0):
            raise ValueError(f"{sid}: mapping does not reproduce the stored network series")
        full = fisher_edges(stored)
        for a, b in EDGES:
            if not np.isclose(full[(a, b)], t.loc[k, f"fc_{a}_{b}"], atol=1e-9, rtol=0):
                raise ValueError(f"{sid}: FC definition does not reproduce the table value of fc_{a}_{b}")
        row = {"subject": sid}
        for s, sl in ((1, slice(0, 2400)), (2, slice(2400, 4800))):
            e = fisher_edges(stored[sl])
            for a, b in EDGES:
                row[f"fc_{a}_{b}__s{s}"] = e[(a, b)]
        rows.append(row)
        mats.append(parcel_fc(comb[:, pidx]))
    d = pd.DataFrame(rows)
    M = np.vstack(mats)
    if M.shape != (expected_n, N_PARCELS * (N_PARCELS - 1) // 2) or not np.all(np.isfinite(M)):
        raise ValueError(f"bad parcel FC matrix {M.shape}")
    d.to_csv(out_csv, index=False)
    out_npy.parent.mkdir(parents=True, exist_ok=True)
    np.save(out_npy, M)
    print(d.describe().T[["mean", "std", "min", "max"]])
    print("parcel FC matrix", M.shape, "mean", round(float(M.mean()), 4), "sd", round(float(M.std()), 4))
    print("Wrote", out_csv, "and", out_npy)


def main():
    if len(sys.argv) != 7:
        print(__doc__); sys.exit(1)
    run(*sys.argv[1:7])


if __name__ == "__main__":
    main()
