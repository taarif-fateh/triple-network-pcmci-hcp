r"""
combine_batch_records.py  (post-registration housekeeping; changes no pipeline output)

Merges the per-batch records into two files and cross-checks them:
  docs/processing_log_all.csv   all pilot_log*.csv rows + a 'batch' column
  docs/final_subject_ids.txt    the processed-subject IDs, one per line, from
                                docs/final_candidate_subjects.csv (already_processed == True)

The originals are never modified or deleted.

Run from the repo root:  py pipeline\combine_batch_records.py
"""
from __future__ import annotations
import re, sys
from pathlib import Path
import pandas as pd

ROOT = Path(".")
PIPE, DOCS = ROOT / "pipeline", ROOT / "docs"
CAND = DOCS / "final_candidate_subjects.csv"
for p in (PIPE, CAND):
    if not p.exists():
        sys.exit(f"Missing {p}. Run this from the repo root (the folder that has pipeline\\ and docs\\).")

def batch_of(path: Path) -> int:
    m = re.search(r"pilot_log(\d*)\.csv$", path.name)
    return int(m.group(1)) if m and m.group(1) else 1      # pilot_log.csv = batch 1

def list_name(b: int) -> str:
    return "subjects_pilot.txt" if b == 1 else f"subjects_batch{b}.txt"

logs = sorted(PIPE.glob("pilot_log*.csv"), key=batch_of)
frames, warnings = [], []
for lp in logs:
    b = batch_of(lp)
    df = pd.read_csv(lp, dtype=str)
    df.insert(0, "batch", b)
    frames.append(df)
    lst = PIPE / list_name(b)
    if lst.exists():
        listed = set(lst.read_text().split())
        got = set(df["subject_id"])
        if listed != got:
            warnings.append(f"batch {b}: list/log mismatch. In list only: {sorted(listed-got)}; in log only: {sorted(got-listed)}")
    else:
        warnings.append(f"batch {b}: {lst.name} not found, list check skipped")

allog = pd.concat(frames, ignore_index=True)
print(f"Batches found: {len(logs)} (numbers {[batch_of(l) for l in logs]})")
print(f"Log rows: {len(allog)}   unique subjects: {allog['subject_id'].nunique()}")

dups = allog[allog.duplicated("subject_id", keep=False)]
if len(dups):
    warnings.append(f"duplicate subject_id rows: {sorted(set(dups['subject_id']))}")

ok_cols = ["stage1_rshrf_ok", "stage2_avgnet_ok", "stage3_pcmci_ok", "stage1_finite_ok"]
bad = allog[(allog["reached_stage"] != "3") | ~allog[ok_cols].eq("True").all(axis=1)
            | (allog["stage1_nan_count"].astype(int) != 0) | (allog["stage1_inf_count"].astype(int) != 0)]
print(f"Rows failing the standard checks (reached_stage=3, all ok flags, 0 NaN/Inf): {len(bad)}")
if len(bad):
    warnings.append(f"failing rows: {sorted(bad['subject_id'])}")

cand = pd.read_csv(CAND, dtype=str)
proc = set(cand.loc[cand["already_processed"] == "True", "Subject"])
logged = set(allog["subject_id"])
print(f"Processed in candidate list: {len(proc)}")
print(f"  in list but not in any log (expected: 100307 only, run manually): {sorted(proc-logged)}")
print(f"  in logs but not in list   (expected: 104012 only, outside the pool): {sorted(logged-proc)}")

(DOCS / "processing_log_all.csv").write_text(allog.to_csv(index=False))
(DOCS / "final_subject_ids.txt").write_text("\n".join(sorted(proc)) + "\n")
print(f"Wrote docs\\processing_log_all.csv ({len(allog)} rows) and docs\\final_subject_ids.txt ({len(proc)} IDs)")
if warnings:
    print("\nWARNINGS:")
    for w in warnings: print(" -", w)
else:
    print("\nNo warnings.")
