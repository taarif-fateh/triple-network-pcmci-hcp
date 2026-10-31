r"""
make_wholebrain_fc.py  (post-registration, outcome-blind; spec Section 15.23; features for the whole-connectome CPM replication check)

Builds, for every subject, the Fisher-z Pearson correlation of all 300 Schaefer parcels (mapping-file order, upper
triangle, 44,850 edges) over the 4,800 concatenated frames, in two arms:
  deconv    the stored deconvolved parcel series (REST1_REST2_PCMCI_deconvolved_4800x300.npy)
  nodeconv  the stored raw parcellated BOLD (bold\REST{1,2}_{LR,RL}_1200x300.npy), z-scored per run and per parcel, the four
            runs concatenated (the series of 15.19 and 15.20)
Each matrix is stored as float32, rows in numeric subject order of the analysis table.

Checks before anything is written (a failure stops the script and writes nothing):
  - deconv: the unweighted network means of the parcel columns reproduce the stored network series (atol 1e-8) and the
    network FC edges reproduce the table's fc_* columns (atol 1e-9)
  - nodeconv: the network FC edges of the same series reproduce docs\nodeconv_fc_864.csv (atol 1e-9), the file used by H6(a)
  - 300 parcels, finite values, |r| < 1, no zero-variance parcel
Reads from the analysis table ONLY `subject` and the three fc_* columns.

Usage (repo root, Windows):
  py pipeline\make_wholebrain_fc.py docs\analysis_table_864_fc.csv docs\nodeconv_fc_864.csv E:\HCP mapping\schaefer300_17network_mapping.csv docs\POST_REGISTRATION_CHECKSUMS.txt E:\HCP\h6b\wholebrain_fc_deconv.npy E:\HCP\h6b\wholebrain_fc_nodeconv.npy
The two .npy files go OUTSIDE the repository (per-subject feature matrices; not for commit or OSF).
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
import make_h6_features as mk

FROZEN = ["run_nodeconv_variant.py", "qc_fixed_lag_diagnostic.py", "run_pcmci.py", "make_h6_features.py"]
EDGES = mk.EDGES
N_EDGES = 300 * 299 // 2


def verify_frozen(chk, here=HERE):
    rec = dg.recorded_hashes(chk)
    bad = [f for f in FROZEN if rec.get(f.lower()) != hashlib.sha256((Path(here) / f).read_bytes()).hexdigest()]
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad)); sys.exit(1)


def nodeconv_series(base):
    parts = []
    for r in nv.RUNS:
        b = np.load(base / "bold" / f"{r}_1200x300.npy").astype(float)
        if b.shape != (1200, 300) or not np.all(np.isfinite(b)) or np.any(b.std(axis=0) == 0):
            raise ValueError(f"bad BOLD run {r}: {b.shape}")
        parts.append((b - b.mean(axis=0)) / b.std(axis=0))
    return np.vstack(parts)


def run(table, nd_fc_csv, root, mapping, chk, out_deconv, out_nodeconv, expected_n=864, skip_frozen=False):
    outs = [Path(out_deconv), Path(out_nodeconv)]
    for o in outs:
        if o.exists():
            print(f"ABORT: {o} exists."); sys.exit(1)
    if not skip_frozen:
        verify_frozen(chk)
    t = pd.read_csv(table, usecols=["subject"] + [f"fc_{a}_{b}" for a, b in EDGES], dtype={"subject": str})
    nd = pd.read_csv(nd_fc_csv, usecols=["subject"] + [f"fc_{a}_{b}" for a, b in EDGES], dtype={"subject": str}).set_index("subject")
    if len(t) != expected_n or t["subject"].duplicated().any() or set(t["subject"]) != set(nd.index):
        raise ValueError(f"need the same {expected_n} unique subjects in the table and the no-deconvolution FC file")
    t = t.sort_values("subject", key=lambda s: s.astype(int)).reset_index(drop=True)
    idx = nv.load_mapping_indices(mapping)
    A, B = [], []
    for k, sid in enumerate(t["subject"]):
        base = Path(root) / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072"
        stored = np.load(base / "combined" / "network_averaged_SN_FPCN_DMN.npy")
        comb = np.load(base / "combined" / "REST1_REST2_PCMCI_deconvolved_4800x300.npy")
        if stored.shape != (4800, 3) or comb.shape != (4800, 300):
            raise ValueError(f"{sid}: unexpected shapes {stored.shape}, {comb.shape}")
        if not np.allclose(nv.net_average(comb, idx), stored, atol=1e-8, rtol=0):
            raise ValueError(f"{sid}: mapping does not reproduce the stored network series")
        e = mk.fisher_edges(stored)
        z = nodeconv_series(base)
        en = mk.fisher_edges(nv.net_average(z, idx))
        for a, b in EDGES:
            if not np.isclose(e[(a, b)], t.loc[k, f"fc_{a}_{b}"], atol=1e-9, rtol=0):
                raise ValueError(f"{sid}: deconvolved network FC does not reproduce the table value of fc_{a}_{b}")
            if not np.isclose(en[(a, b)], nd.loc[sid, f"fc_{a}_{b}"], atol=1e-9, rtol=0):
                raise ValueError(f"{sid}: no-deconvolution network FC does not reproduce the H6(a) value of fc_{a}_{b}")
        A.append(mk.parcel_fc(comb).astype(np.float32)); B.append(mk.parcel_fc(z).astype(np.float32))
    MA, MB = np.vstack(A), np.vstack(B)
    for M in (MA, MB):
        if M.shape != (expected_n, N_EDGES) or not np.all(np.isfinite(M)):
            raise ValueError(f"bad matrix {M.shape}")
    outs[0].parent.mkdir(parents=True, exist_ok=True)
    np.save(outs[0], MA); np.save(outs[1], MB)
    print("deconv   ", MA.shape, "mean", round(float(MA.mean()), 4), "sd", round(float(MA.std()), 4))
    print("nodeconv ", MB.shape, "mean", round(float(MB.mean()), 4), "sd", round(float(MB.std()), 4))
    print("Wrote", outs[0], "and", outs[1])


def main():
    if len(sys.argv) != 8:
        print(__doc__); sys.exit(1)
    run(*sys.argv[1:8])


if __name__ == "__main__":
    main()
