r"""
add_fc_edges.py  (post-registration, outcome-blind: no model is fitted here)

Adds the 3 registered network-level FC edges (Fisher r-to-z of the Pearson correlation)
to the analysis table built by aggregate_pcmci_outputs.py. Uses the same file PCMCI
consumed: network_averaged_SN_FPCN_DMN.npy (unweighted mean of deconvolved parcel time
series per network, 4 runs concatenated). Column order is assumed to be SN, FPCN, DMN
(the file name's order); verify against average_networks.py before trusting the edges.

Usage:
  py pipeline\add_fc_edges.py E:\HCP docs\analysis_table_864.csv docs\analysis_table_864_fc.csv

Fails loudly (exit 1, nothing written) on a missing file, a shape other than (T, 3) with
the same T for every subject, non-finite values, a zero-variance column, or |r| >= 1.
Adds: fc_SN_FPCN, fc_FPCN_DMN, fc_SN_DMN.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ORDER = ["SN", "FPCN", "DMN"]
EDGES = [("SN", "FPCN"), ("FPCN", "DMN"), ("SN", "DMN")]


def npy_path(root, sid):
    return (root / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072"
            / "combined" / "network_averaged_SN_FPCN_DMN.npy")


def main():
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)
    root, in_csv, out_csv = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    df = pd.read_csv(in_csv, dtype={"subject": str})
    errors, shapes, rows = [], {}, []
    for sid in df["subject"]:
        fp = npy_path(root, sid)
        try:
            x = np.load(fp)
            if x.ndim != 2 or x.shape[1] != 3:
                raise ValueError(f"shape {x.shape}, expected (T, 3)")
            if not np.all(np.isfinite(x)):
                raise ValueError("non-finite values")
            if np.any(x.std(axis=0) == 0):
                raise ValueError("zero-variance column")
            r = np.corrcoef(x, rowvar=False)
            row = {"subject": sid}
            for a, b in EDGES:
                rv = r[ORDER.index(a), ORDER.index(b)]
                if not abs(rv) < 1:
                    raise ValueError(f"|r| >= 1 for {a}-{b}")
                row[f"fc_{a}_{b}"] = float(np.arctanh(rv))
            shapes.setdefault(x.shape, []).append(sid)
            rows.append(row)
        except Exception as exc:
            errors.append(f"{sid}: {exc}")
    if len(shapes) > 1:
        errors.append("subjects differ in shape: " + str({k: len(v) for k, v in shapes.items()}))
    if errors:
        print(f"FAILED with {len(errors)} problem(s). Nothing written.")
        for e in errors[:50]:
            print("  -", e)
        sys.exit(1)
    out = df.merge(pd.DataFrame(rows), on="subject", validate="one_to_one")
    assert len(out) == len(df)
    out.to_csv(out_csv, index=False)
    print(f"Wrote {out_csv}: {len(out)} subjects, time series shape {next(iter(shapes))}")
    for a, b in EDGES:
        c = f"fc_{a}_{b}"
        print(f"  {c}: mean z {out[c].mean():.3f}  SD {out[c].std():.3f}  min {out[c].min():.3f}  max {out[c].max():.3f}")


if __name__ == "__main__":
    main()
