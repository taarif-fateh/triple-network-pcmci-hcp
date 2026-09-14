"""
finalize_candidate_list.py

Builds the final candidate subject list for the triple-network PCMCI study
from the raw HCP_YA behavioral/completeness export.

Inclusion at this stage (pre-imaging-download filters only -- motion-based
exclusion criteria (a)/(b) from the pre-registration require the per-run
Movement_*.txt files, which only exist after imaging data is downloaded,
so they are NOT applied here):
    - 3T_RS-fMRI_PctCompl == 100.0   (all 4 resting-state runs, fully complete)
    - CardSort_AgeAdj, Flanker_AgeAdj, WM_Task_2bk_Acc, PMAT24_A_CR all present

QC_Issue handling (per docs/PIPELINE_SPEC.md addendum, OSF update to
osf.io/fz42w):
    - No subject is excluded from the primary candidate pool based on
      QC_Issue alone.
    - Subjects flagged with QC_Issue code A and/or B (anatomical anomaly or
      FreeSurfer segmentation/surface issue) are marked with
      structural_qc_flag=True, for use ONLY in the H6 sensitivity re-run
      (exclude structural_qc_flag==True and repeat H3-H5).
    - Codes C/D/E alone do not set this flag: HCP's own QC_Issue
      documentation states FIX-cleaned rfMRI data for these subjects is
      valid to use, and this pipeline consumes FIX+MSMAll-cleaned CIFTI.

Usage:
    py finalize_candidate_list.py <HCP_YA_CSV> <OUTPUT_CSV>

Example:
    py finalize_candidate_list.py HCP_YA_subjects_2026_09_01_10_56_57.csv ^
        E:\\Projects\\hcp-rshrf-network-dynamics\\docs\\final_candidate_subjects.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

BEHAV_COLS = ["CardSort_AgeAdj", "Flanker_AgeAdj", "WM_Task_2bk_Acc", "PMAT24_A_CR"]

# Subjects already fully processed (rsHRF+Wiener -> network averaging -> PCMCI),
# confirmed from docs/FROZEN_CHECKSUMS.txt / POST_REGISTRATION_CHECKSUMS.txt
# validated code and pilot_log.csv / pilot_log2.csv (reached_stage==3 for all).
ALREADY_PROCESSED = {
    "100307", "100206", "100408", "100610", "101006", "101107", "101309",
    "101915", "102109", "102311", "102513", "102614", "102715", "102816",
    "103111", "103212", "103414", "103515", "103818", "104012", "104416",
    "104820", "105014", "105115", "105216", "105620", "105923", "106016",
    "106319", "106521", "106824", "107018", "107321", "107422", "107725",
    "108020", "108121",
}


def main() -> None:
    if len(sys.argv) != 3:
        print("Usage: py finalize_candidate_list.py <HCP_YA_CSV> <OUTPUT_CSV>")
        sys.exit(1)

    input_csv = Path(sys.argv[1])
    output_csv = Path(sys.argv[2])

    df = pd.read_csv(input_csv, low_memory=False)
    df["Subject"] = df["Subject"].astype(str)

    rs_complete = df["3T_RS-fMRI_PctCompl"] == 100.0
    behav_complete = df[BEHAV_COLS].notna().all(axis=1)
    candidate = df.loc[rs_complete & behav_complete].copy()

    codes = candidate["QC_Issue"].fillna("").apply(lambda s: set(s.split()))
    candidate["structural_qc_flag"] = codes.apply(lambda s: bool(s & {"A", "B"}))
    candidate["already_processed"] = candidate["Subject"].isin(ALREADY_PROCESSED)
    candidate["needs_download_and_processing"] = ~candidate["already_processed"]

    out_cols = [
        "Subject", "Gender", "Age", "QC_Issue", "structural_qc_flag",
        "already_processed", "needs_download_and_processing",
        "CardSort_AgeAdj", "Flanker_AgeAdj", "WM_Task_2bk_Acc", "PMAT24_A_CR",
    ]
    result = candidate[out_cols].sort_values("Subject").reset_index(drop=True)

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_csv, index=False)

    print(f"Input rows: {len(df)}")
    print(f"Candidate pool (RS-complete AND behavior-complete): {len(result)}")
    print(f"  Already processed (in pilot/batch2): {result['already_processed'].sum()}")
    print(f"  Remaining to download+process: {result['needs_download_and_processing'].sum()}")
    print(f"  Flagged structural_qc_flag=True (A and/or B): {result['structural_qc_flag'].sum()}")
    print(f"  Flagged, no structural risk (C/D/E only or unflagged): "
          f"{(~result['structural_qc_flag']).sum()}")
    print()
    print(f"Saved: {output_csv}")


if __name__ == "__main__":
    main()
