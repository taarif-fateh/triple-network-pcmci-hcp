"""
parcellate_subject.py

Runs wb_command -cifti-parcellate for all 4 resting-state runs of a given
HCP subject, producing the *_Schaefer300.ptseries.nii files that
run_rshrf_pipeline.py expects as input.

GAP THIS CLOSES: this step existed only as manually-typed wb_command calls
for subject 100307 (see project history) -- it was never part of the
automated pipeline. Confirmed: run_rshrf_pipeline.py only ever loads
ptseries files, it never generates them; run_pilot_batch.py only
orchestrates run_rshrf_pipeline.py, average_networks.py, run_pcmci.py, none
of which call wb_command. Without this script, every newly-downloaded pilot
subject would fail at stage 1 of run_pilot_batch.py for a missing-input
reason unrelated to the pipeline's actual reliability.

MANDATORY BEFORE TRUSTING THIS ON NEW SUBJECTS: reproduce subject 100307's
already-existing ptseries files byte-for-byte (fc /b) and confirm exact
match -- this script's logic can be checked here, but it cannot be
validated against real wb_command/real HCP data in this environment.

Requires: Connectome Workbench (wb_command) installed; the Schaefer atlas
file already present (same one used for subject 100307).

Usage:
    py parcellate_subject.py <SUBJECT_ID> <HCP_ROOT> <WB_COMMAND_PATH> <ATLAS_PATH>

Example:
    py parcellate_subject.py 100307 E:\\HCP "C:\\Users\\fateh\\Downloads\\workbench-windows64-v2.1.0\\workbench\\bin_windows64\\wb_command.exe" E:\\HCP\\Atlas\\Schaefer2018_300Parcels_17Networks_order.dlabel.nii
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import nibabel as nib

RUNS = ["REST1_LR", "REST1_RL", "REST2_LR", "REST2_RL"]
EXPECTED_SHAPE = (1200, 300)


def parcellate_one_run(
    wb_command: Path, dtseries_path: Path, atlas_path: Path, out_ptseries: Path
) -> tuple[bool, str]:
    if not dtseries_path.exists():
        return False, f"Input dtseries not found: {dtseries_path}"
    if out_ptseries.exists():
        return True, "already exists, skipped (delete it first to force regeneration)"
    cmd = [
        str(wb_command),
        "-cifti-parcellate",
        str(dtseries_path),
        str(atlas_path),
        "COLUMN",
        str(out_ptseries),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        err = (result.stderr or result.stdout or "unknown wb_command error")[-500:]
        return False, err
    return True, "created"


def verify_ptseries(path: Path) -> tuple[bool, str]:
    if not path.exists():
        return False, "file missing after wb_command reported success"
    try:
        img = nib.load(str(path))
        shape = img.shape
    except Exception as exc:  # noqa: BLE001 - report any load failure, not just specific types
        return False, f"failed to load with nibabel: {exc}"
    if tuple(shape) != EXPECTED_SHAPE:
        return False, f"unexpected shape {shape}, expected {EXPECTED_SHAPE}"
    return True, f"shape {shape} OK"


def main() -> None:
    if len(sys.argv) != 5:
        print(
            "Usage: py parcellate_subject.py <SUBJECT_ID> <HCP_ROOT> "
            "<WB_COMMAND_PATH> <ATLAS_PATH>"
        )
        sys.exit(1)

    subject_id = sys.argv[1]
    hcp_root = Path(sys.argv[2])
    wb_command = Path(sys.argv[3])
    atlas_path = Path(sys.argv[4])

    if not wb_command.exists():
        raise FileNotFoundError(f"wb_command not found: {wb_command}")
    if not atlas_path.exists():
        raise FileNotFoundError(f"Atlas not found: {atlas_path}")

    results_dir = (
        hcp_root
        / subject_id
        / f"{subject_id}_Rest3TRecommended"
        / subject_id
        / "MNINonLinear"
        / "Results"
    )

    print(f"Subject: {subject_id}")
    print(f"Results directory: {results_dir}")
    print()

    all_ok = True
    for run in RUNS:
        run_dir = results_dir / f"rfMRI_{run}"
        dtseries = run_dir / f"rfMRI_{run}_Atlas_MSMAll_hp2000_clean_rclean_tclean.dtseries.nii"
        out_ptseries = run_dir / f"{run}_Schaefer300.ptseries.nii"

        print(f"Run {run}:")
        print(f"  Input:  {dtseries}")
        print(f"  Output: {out_ptseries}")

        ok, msg = parcellate_one_run(wb_command, dtseries, atlas_path, out_ptseries)
        if not ok:
            print(f"  FAILED: {msg}")
            all_ok = False
            print()
            continue
        print(f"  wb_command: {msg}")

        v_ok, v_msg = verify_ptseries(out_ptseries)
        if not v_ok:
            print(f"  VERIFICATION FAILED: {v_msg}")
            all_ok = False
        else:
            print(f"  Verified: {v_msg}")
        print()

    if all_ok:
        print(f"All 4 runs parcellated and verified for subject {subject_id}.")
    else:
        print(f"One or more runs FAILED for subject {subject_id} -- see above.")
        sys.exit(1)


if __name__ == "__main__":
    main()
