r"""
aggregate_pcmci_outputs.py  (post-registration, outcome-blind: no model is fitted here)

Builds one analysis table from per-subject PCMCI outputs, the motion table and the
candidate list. Does NOT relate connectivity to any outcome. It only joins columns.

Usage:
  py pipeline\aggregate_pcmci_outputs.py E:\HCP docs\motion_table_0p5.csv docs\final_candidate_subjects.csv docs\analysis_table_864.csv

Rows kept: motion_pass == True in the motion table (expected 864).
Fails loudly (exit 1, nothing written) on any of:
  - a kept subject missing from the candidate list, or not already_processed
  - a kept subject with no pcmci_path_coefficients.csv
  - a PCMCI file without exactly the 6 expected directed paths, or with NaN/inf values
  - missing/NaN covariates or outcomes
Wide output columns, per path (6): ec_<SRC>_<DST> (coefficient; 0 = not significant),
  lag_<SRC>_<DST> (blank if not significant), p_<SRC>_<DST> (min MCI p-value).
Also: subject, sex, age_band, qc_issue, structural_qc_flag, mean_fd_all, pmat24,
  dccs, flanker, wm_2bk_acc, mean_fd_REST1/REST2, max_pct_censored.
Raw outcome scores are in this file: keep it local (docs\ is gitignored for *.csv).
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

NODES = ["SN", "FPCN", "DMN"]
EXPECTED = {(a, b) for a in NODES for b in NODES if a != b}


def pcmci_path(root, sid):
    return (root / sid / f"{sid}_Rest3TRecommended" / "rsHRF_Schaefer300_TR072"
            / "combined" / "pcmci_path_coefficients.csv")


def parse_pair(text):
    parts = [p for p in re.split(r"→|->|_to_|\s*>\s*|\s+", str(text).strip()) if p]
    if len(parts) != 2:
        raise ValueError(f"cannot parse path name {text!r}")
    return parts[0].upper(), parts[1].upper()


def read_subject(root, sid):
    fp = pcmci_path(root, sid)
    if not fp.exists():
        raise FileNotFoundError(f"missing {fp}")
    df = pd.read_csv(fp)
    need = {"path", "coefficient", "lag", "min_p_value"}
    if not need.issubset(df.columns):
        raise ValueError(f"columns {list(df.columns)}, expected {sorted(need)}")
    out = {}
    pairs = []
    for _, r in df.iterrows():
        src, dst = parse_pair(r["path"])
        pairs.append((src, dst))
        coef, p = float(r["coefficient"]), float(r["min_p_value"])
        if not (np.isfinite(coef) and np.isfinite(p)):
            raise ValueError(f"non-finite coefficient/p for {src}->{dst}")
        lag = r["lag"]
        lag = np.nan if pd.isna(lag) else float(lag)
        out[f"ec_{src}_{dst}"] = coef
        out[f"lag_{src}_{dst}"] = lag
        out[f"p_{src}_{dst}"] = p
    if len(pairs) != 6 or set(pairs) != EXPECTED:
        raise ValueError(f"paths {sorted(pairs)}, expected the 6 directed pairs of {NODES}")
    return out


def main():
    if len(sys.argv) != 5:
        print(__doc__)
        sys.exit(1)
    root = Path(sys.argv[1])
    motion_csv, cand_csv, out_csv = map(Path, sys.argv[2:5])

    mot = pd.read_csv(motion_csv, dtype={"subject": str})
    cand = pd.read_csv(cand_csv, dtype={"Subject": str})
    keep = mot[mot["motion_pass"] == True].copy()  # noqa: E712
    print(f"Motion table: {len(mot)} subjects, {len(keep)} pass motion criteria")

    errors = []
    cand_idx = cand.set_index("Subject")
    if cand_idx.index.duplicated().any():
        errors.append("duplicate Subject IDs in candidate list")
    if keep["subject"].duplicated().any():
        errors.append("duplicate subject IDs in motion table")

    rows = []
    for _, m in keep.iterrows():
        sid = m["subject"]
        if sid not in cand_idx.index:
            errors.append(f"{sid}: not in candidate list")
            continue
        c = cand_idx.loc[sid]
        if str(c["already_processed"]) != "True":
            errors.append(f"{sid}: already_processed is {c['already_processed']}")
            continue
        try:
            ec = read_subject(root, sid)
        except Exception as exc:
            errors.append(f"{sid}: {exc}")
            continue
        row = {
            "subject": sid,
            "sex": c["Gender"], "age_band": c["Age"],
            "qc_issue": c["QC_Issue"], "structural_qc_flag": c["structural_qc_flag"],
            "mean_fd_all": m["mean_fd_all"], "mean_fd_REST1": m["mean_fd_REST1"],
            "mean_fd_REST2": m["mean_fd_REST2"], "max_pct_censored": m["max_pct_censored"],
            "pmat24": c["PMAT24_A_CR"], "dccs": c["CardSort_AgeAdj"],
            "flanker": c["Flanker_AgeAdj"], "wm_2bk_acc": c["WM_Task_2bk_Acc"],
        }
        row.update(ec)
        rows.append(row)

    df = pd.DataFrame(rows)
    if not df.empty:
        must = ["sex", "age_band", "mean_fd_all", "pmat24", "dccs", "flanker", "wm_2bk_acc"]
        must += [c for c in df.columns if c.startswith(("ec_", "p_"))]
        bad = df[must].isna().any(axis=1)
        for sid in df.loc[bad, "subject"]:
            errors.append(f"{sid}: NaN in a required column")

    if errors:
        print(f"\nFAILED with {len(errors)} problem(s). Nothing written.")
        for e in errors[:50]:
            print("  -", e)
        if len(errors) > 50:
            print(f"  ... and {len(errors) - 50} more")
        sys.exit(1)

    df = df.sort_values("subject").reset_index(drop=True)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)

    ec_cols = sorted(c for c in df.columns if c.startswith("ec_"))
    print(f"\nWrote {out_csv}: {len(df)} subjects, {df.shape[1]} columns")
    print(f"  A/B structural-flagged: {int((df['structural_qc_flag'].astype(str) == 'True').sum())}"
          f"   (H6(e) sample: {int((df['structural_qc_flag'].astype(str) != 'True').sum())})")
    print("  Fraction of subjects with a nonzero (significant) coefficient, per path:")
    for c in ec_cols:
        print(f"    {c[3:]:>10}: {(df[c] != 0).mean():.3f}")
    print(f"  mean_fd_all: median {df['mean_fd_all'].median():.3f}, max {df['mean_fd_all'].max():.3f} mm")


if __name__ == "__main__":
    main()
