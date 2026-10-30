r"""
make_nodeconv_fc.py  (post-registration, outcome-blind; spec Section 15.20; feature construction for H6(a))

Builds the three network-level FC edges (Fisher r-to-z of the Pearson correlation over the 4,800
concatenated frames) from the NO-DECONVOLUTION network series, with the series built exactly as in
run_nodeconv_variant.py. Writes docs\nodeconv_fc_864.csv (subject, fc_SN_FPCN, fc_FPCN_DMN, fc_SN_DMN).

Check before anything is written: the same FC function applied to the stored DECONVOLVED network series
(network_averaged_SN_FPCN_DMN.npy) must reproduce the fc_* columns of the analysis table
(atol 1e-9), which fixes the edge definition and column order. Reads from the analysis table ONLY
`subject` and the three fc_* columns (no outcome, covariate or EC column).

Usage (repo root, Windows):
  py pipeline\make_nodeconv_fc.py docs\analysis_table_864_fc.csv docs\nodeconv_all_report_subjects.csv E:\HCP mapping\schaefer300_17network_mapping.csv docs\POST_REGISTRATION_CHECKSUMS.txt docs\nodeconv_fc_864.csv
Stops if the output exists, if a frozen script differs from its recorded hash, or on any missing file,
non-finite value, zero-variance column, |r| >= 1 or mismatch with the table.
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
import qc_nodeconv_fc_relation as fr
import qc_fixed_lag_diagnostic as dg

EDGES = [("SN", "FPCN"), ("FPCN", "DMN"), ("SN", "DMN")]
FROZEN = ["run_nodeconv_variant.py", "qc_nodeconv_fc_relation.py", "qc_fixed_lag_diagnostic.py", "run_pcmci.py"]


def verify_frozen(chk):
    rec = dg.recorded_hashes(chk)
    bad = [f for f in FROZEN if rec.get(f.lower()) != hashlib.sha256((HERE / f).read_bytes()).hexdigest()]
    if bad:
        print("ABORT: frozen-file hash check failed for:", ", ".join(bad)); sys.exit(1)


def fisher_edges(x):
    x = np.asarray(x, float)
    if x.shape != (4800, 3) or not np.all(np.isfinite(x)) or np.any(x.std(axis=0) == 0):
        raise ValueError(f"bad series {x.shape}")
    r = np.corrcoef(x, rowvar=False)
    out = {}
    for a, b in EDGES:
        v = r[nv.NET.index(a), nv.NET.index(b)]
        if not abs(v) < 1:
            raise ValueError("|r| >= 1")
        out[f"fc_{a}_{b}"] = float(np.arctanh(v))
    return out


def run(table, subj_csv, root, mapping, chk, out_csv, expected_n=864):
    out_csv = Path(out_csv)
    if out_csv.exists():
        print(f"ABORT: {out_csv} exists."); sys.exit(1)
    verify_frozen(chk)
    cols = ["subject"] + [f"fc_{a}_{b}" for a, b in EDGES]
    t = pd.read_csv(table, usecols=cols, dtype={"subject": str}).set_index("subject")
    subs = pd.read_csv(subj_csv, usecols=["subject"], dtype={"subject": str})["subject"].tolist()
    if len(subs) != expected_n or len(set(subs)) != expected_n or set(subs) != set(t.index):
        raise ValueError("subject lists of the table and the no-deconvolution file differ or are not 864")
    idx = nv.load_mapping_indices(mapping)
    rows = []
    for sid in subs:
        base = Path(root) / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072" / "combined"
        stored = np.load(base / "network_averaged_SN_FPCN_DMN.npy")
        ref = fisher_edges(stored)
        for k, v in ref.items():
            if not np.isclose(v, t.loc[sid, k], atol=1e-9, rtol=0):
                raise ValueError(f"{sid}: FC definition does not reproduce the table value of {k}")
        row = {"subject": sid}; row.update(fisher_edges(fr.nd_series(sid, root, idx)))
        rows.append(row)
    d = pd.DataFrame(rows).sort_values("subject", key=lambda s: s.astype(int)).reset_index(drop=True)
    d.to_csv(out_csv, index=False)
    print(d.describe().T[["mean", "std", "min", "max"]]); print("Wrote", out_csv)


def main():
    if len(sys.argv) != 7:
        print(__doc__); sys.exit(1)
    run(*sys.argv[1:7])


if __name__ == "__main__":
    main()
