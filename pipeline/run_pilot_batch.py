"""
run_pilot_batch.py

Runs the full per-subject pipeline (run_rshrf_pipeline.py -> average_networks.py
-> run_pcmci.py) across a list of subjects, for the pilot phase. Records
per-subject/per-stage timing, success/failure, and non-finite-value checks --
the exact metrics the pilot plan calls for: processing time/participant,
failed subjects, HRF/deconvolution failures, number of usable participants,
PCMCI runtime.

Does NOT modify or import from the frozen pipeline scripts -- calls them
exactly as already run manually, via subprocess, so their frozen/checksummed
status is untouched by this wrapper.

reached_stage in the output log means: the highest stage that completed
successfully for that subject (0 = stage 1 itself failed, 1 = stage 1 ok but
stage 2 failed, 2 = stages 1-2 ok but stage 3 failed, 3 = fully completed).

Usage:
    py run_pilot_batch.py <SUBJECT_LIST_FILE> <HCP_ROOT> <MAPPING_CSV> <PIPELINE_DIR> <LOG_CSV>

<SUBJECT_LIST_FILE>: plain text file, one HCP subject ID per line.

Example:
    py run_pilot_batch.py subjects_pilot.txt E:\\HCP E:\\Projects\\hcp-rshrf-network-dynamics\\mapping\\schaefer300_17network_mapping.csv E:\\Projects\\hcp-rshrf-network-dynamics\\pipeline E:\\Projects\\hcp-rshrf-network-dynamics\\pilot_log.csv
"""

from __future__ import annotations

import csv
import subprocess
import sys
import time
from pathlib import Path

import numpy as np


def run_stage(cmd: list[str]) -> tuple[bool, float, str]:
    start = time.time()
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
        elapsed = time.time() - start
        if result.returncode != 0:
            err = (result.stderr or "")[-500:]
            return False, elapsed, err
        return True, elapsed, ""
    except subprocess.TimeoutExpired:
        return False, time.time() - start, "TIMEOUT (>3600s)"
    except Exception as exc:
        return False, time.time() - start, str(exc)


def check_finite(npy_path: Path) -> tuple[bool, int, int]:
    """Returns (all_finite, nan_count, inf_count). Missing file -> (False, -1, -1)."""
    if not npy_path.exists():
        return False, -1, -1
    arr = np.load(npy_path)
    nan_count = int(np.isnan(arr).sum())
    inf_count = int(np.isinf(arr).sum())
    return (nan_count == 0 and inf_count == 0), nan_count, inf_count


def main() -> None:
    if len(sys.argv) != 6:
        print(
            "Usage: py run_pilot_batch.py <SUBJECT_LIST_FILE> <HCP_ROOT> "
            "<MAPPING_CSV> <PIPELINE_DIR> <LOG_CSV>"
        )
        sys.exit(1)

    subject_list_file = Path(sys.argv[1])
    hcp_root = Path(sys.argv[2])
    mapping_csv = Path(sys.argv[3])
    pipeline_dir = Path(sys.argv[4])
    log_csv = Path(sys.argv[5])

    subject_ids = [
        line.strip()
        for line in subject_list_file.read_text().splitlines()
        if line.strip()
    ]
    print(f"Loaded {len(subject_ids)} subject(s) from {subject_list_file}")
    print()

    py_exe = sys.executable
    rows = []

    for idx, subject_id in enumerate(subject_ids, start=1):
        print("=" * 70)
        print(f"[{idx}/{len(subject_ids)}] Subject {subject_id}")
        print("=" * 70)

        row: dict = {"subject_id": subject_id, "reached_stage": 0}
        overall_start = time.time()

        # Stage 1: rsHRF pipeline
        ok, elapsed, err = run_stage(
            [py_exe, str(pipeline_dir / "run_rshrf_pipeline.py"), subject_id, str(hcp_root)]
        )
        row["stage1_rshrf_ok"] = ok
        row["stage1_rshrf_seconds"] = round(elapsed, 1)
        row["stage1_error"] = err
        print(f"  Stage 1 (rsHRF pipeline): {'OK' if ok else 'FAILED'} ({elapsed:.1f}s)")
        if not ok:
            print(f"    Error (truncated): {err[:200]}")
            row["total_seconds"] = round(time.time() - overall_start, 1)
            rows.append(row)
            continue
        row["reached_stage"] = 1

        combined_dir = (
            hcp_root / subject_id / f"{subject_id}_Rest3TRecommended"
            / "rsHRF_Schaefer300_TR072" / "combined"
        )
        deconv_npy = combined_dir / "REST1_REST2_PCMCI_deconvolved_4800x300.npy"
        finite_ok, nan_c, inf_c = check_finite(deconv_npy)
        row["stage1_finite_ok"] = finite_ok
        row["stage1_nan_count"] = nan_c
        row["stage1_inf_count"] = inf_c
        if not finite_ok:
            print(f"    WARNING: non-finite values (NaN={nan_c}, Inf={inf_c})")

        # Stage 2: network averaging
        ok, elapsed, err = run_stage(
            [py_exe, str(pipeline_dir / "average_networks.py"), subject_id, str(hcp_root), str(mapping_csv)]
        )
        row["stage2_avgnet_ok"] = ok
        row["stage2_avgnet_seconds"] = round(elapsed, 1)
        row["stage2_error"] = err
        print(f"  Stage 2 (network averaging): {'OK' if ok else 'FAILED'} ({elapsed:.1f}s)")
        if not ok:
            print(f"    Error (truncated): {err[:200]}")
            row["total_seconds"] = round(time.time() - overall_start, 1)
            rows.append(row)
            continue
        row["reached_stage"] = 2

        # Stage 3: PCMCI
        ok, elapsed, err = run_stage(
            [py_exe, str(pipeline_dir / "run_pcmci.py"), subject_id, str(hcp_root)]
        )
        row["stage3_pcmci_ok"] = ok
        row["stage3_pcmci_seconds"] = round(elapsed, 1)
        row["stage3_error"] = err
        print(f"  Stage 3 (PCMCI): {'OK' if ok else 'FAILED'} ({elapsed:.1f}s)")
        if ok:
            row["reached_stage"] = 3

        row["total_seconds"] = round(time.time() - overall_start, 1)
        rows.append(row)
        print(f"  Total: {row['total_seconds']:.1f}s")
        print()

    fieldnames = [
        "subject_id", "reached_stage", "total_seconds",
        "stage1_rshrf_ok", "stage1_rshrf_seconds", "stage1_finite_ok",
        "stage1_nan_count", "stage1_inf_count", "stage1_error",
        "stage2_avgnet_ok", "stage2_avgnet_seconds", "stage2_error",
        "stage3_pcmci_ok", "stage3_pcmci_seconds", "stage3_error",
    ]
    log_csv.parent.mkdir(parents=True, exist_ok=True)
    with log_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})

    n_complete = sum(1 for r in rows if r.get("reached_stage") == 3)
    print("=" * 70)
    print("PILOT BATCH SUMMARY")
    print("=" * 70)
    print(f"Subjects attempted: {len(rows)}")
    print(f"Fully completed (all 3 stages): {n_complete}")
    print(f"Failed/incomplete: {len(rows) - n_complete}")
    print(f"Log saved to: {log_csv}")


if __name__ == "__main__":
    main()
