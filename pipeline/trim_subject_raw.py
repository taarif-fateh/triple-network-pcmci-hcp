"""
trim_subject_raw.py

Deletes only the specific files within a downloaded HCP subject's raw
Rest3TRecommended package that are NOT used anywhere in this project's
pipeline or pre-registered analysis -- keeping everything the pipeline
reads (the 4 per-run dtseries.nii files) and everything the pre-registered
covariates need later (motion/FD files), and nothing else.

WHY THIS EXISTS: parcellate_subject.py and run_rshrf_pipeline.py only ever
read rfMRI_{run}_Atlas_MSMAll_hp2000_clean_rclean_tclean.dtseries.nii for
each of the 4 runs (~438MB x 4 = ~1.75GB/subject). The rest of a full
Rest3TRecommended download (~12.3GB/subject observed) -- volumetric NIfTI
versions, HCP's own pre-concatenated rfMRI_REST folder, distortion
correction intermediates, fsaverage_LR32k surface files -- is never
touched by this pipeline. Deleting it does not affect any pipeline stage.

SAFETY DESIGN -- explicit delete-list, not a wildcard or a keep-list:
Only files/folders named EXACTLY as below are ever deleted. Anything else
found in a run folder is left untouched and reported as UNRECOGNIZED, so a
file this script doesn't know about is never silently deleted OR silently
assumed safe -- it's flagged for a human to look at.

NEVER DELETED (needed for the pre-registration's covariates/exclusion
criteria -- mean framewise displacement -- even though the connectivity
pipeline itself doesn't read them):
    Movement_AbsoluteRMS.txt, Movement_AbsoluteRMS_mean.txt,
    Movement_Regressors.txt, Movement_RelativeRMS.txt,
    Movement_RelativeRMS_mean.txt
    brainmask_fs.2.nii.gz (tiny, kept out of caution, negligible either way)

NEVER DELETED (the actual pipeline input):
    rfMRI_{run}_Atlas_MSMAll_hp2000_clean_rclean_tclean.dtseries.nii

DELETED (verified unused by any script in this pipeline):
    Per run: rfMRI_{run}_Atlas_MSMAll_mean.dscalar.nii,
             rfMRI_{run}_dropouts.nii.gz,
             rfMRI_{run}_hp2000_clean_rclean_tclean.nii.gz (volumetric),
             rfMRI_{run}_Jacobian.nii.gz,
             rfMRI_{run}_mean.nii.gz,
             rfMRI_{run}_PhaseOne_gdc_dc.nii.gz,
             rfMRI_{run}_PhaseTwo_gdc_dc.nii.gz,
             rfMRI_{run}_real_bias.nii.gz,
             rfMRI_{run}_real_reference.nii.gz,
             rfMRI_{run}_SBRef.nii.gz
    Whole folders: MNINonLinear/fsaverage_LR32k/
                   MNINonLinear/Results/rfMRI_REST/  (HCP's own pre-
                   concatenated 4-run folder -- NOT the same as, and does
                   NOT overlap with, rfMRI_REST1_LR / REST1_RL / REST2_LR /
                   REST2_RL, which are matched by exact folder name only)

DEFAULT IS DRY RUN. Nothing is deleted unless --execute is passed. Always
run without --execute first and read the output before adding --execute.

Usage:
    py trim_subject_raw.py <SUBJECT_ID> <HCP_ROOT> [--execute]

Example:
    py trim_subject_raw.py 100206 E:\\HCP            (dry run, reports only)
    py trim_subject_raw.py 100206 E:\\HCP --execute   (actually deletes)
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

RUNS = ["REST1_LR", "REST1_RL", "REST2_LR", "REST2_RL"]

KEEP_EXACT = {
    "Movement_AbsoluteRMS.txt",
    "Movement_AbsoluteRMS_mean.txt",
    "Movement_Regressors.txt",
    "Movement_RelativeRMS.txt",
    "Movement_RelativeRMS_mean.txt",
    "brainmask_fs.2.nii.gz",
}

DELETE_SUFFIXES = [
    "_Atlas_MSMAll_mean.dscalar.nii",
    "_dropouts.nii.gz",
    "_hp2000_clean_rclean_tclean.nii.gz",
    "_Jacobian.nii.gz",
    "_mean.nii.gz",
    "_PhaseOne_gdc_dc.nii.gz",
    "_PhaseTwo_gdc_dc.nii.gz",
    "_real_bias.nii.gz",
    "_real_reference.nii.gz",
    "_SBRef.nii.gz",
]


def dtseries_name(run: str) -> str:
    return f"rfMRI_{run}_Atlas_MSMAll_hp2000_clean_rclean_tclean.dtseries.nii"


def delete_names_for_run(run: str) -> set[str]:
    return {f"rfMRI_{run}{suffix}" for suffix in DELETE_SUFFIXES}


def plan_run_folder(run_dir: Path, run: str) -> tuple[list[Path], int, list[str]]:
    """Returns (files_to_delete, bytes_to_reclaim, unrecognized_filenames)."""
    if not run_dir.exists():
        return [], 0, []

    keep_name = dtseries_name(run)
    delete_names = delete_names_for_run(run)

    to_delete: list[Path] = []
    bytes_total = 0
    unrecognized: list[str] = []

    for item in run_dir.iterdir():
        if not item.is_file():
            continue
        name = item.name
        if name == keep_name or name in KEEP_EXACT:
            continue
        if name in delete_names:
            to_delete.append(item)
            bytes_total += item.stat().st_size
            continue
        unrecognized.append(name)

    return to_delete, bytes_total, unrecognized


def plan_whole_folder(path: Path) -> int:
    if not path.exists():
        return 0
    return sum(f.stat().st_size for f in path.rglob("*") if f.is_file())


def human(n: int) -> str:
    return f"{n / (1024**3):.3f} GB" if n >= 1024**3 else f"{n / (1024**2):.1f} MB"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("subject_id")
    parser.add_argument("hcp_root")
    parser.add_argument("--execute", action="store_true", help="actually delete (default: dry run)")
    args = parser.parse_args()

    hcp_root = Path(args.hcp_root)
    subject_id = args.subject_id
    mni_dir = (
        hcp_root / subject_id / f"{subject_id}_Rest3TRecommended" / subject_id / "MNINonLinear"
    )

    if not mni_dir.exists():
        print(f"FATAL: {mni_dir} does not exist. Nothing done.")
        sys.exit(1)

    mode = "EXECUTE (files will be deleted)" if args.execute else "DRY RUN (nothing will be deleted)"
    print(f"Subject: {subject_id}")
    print(f"MNINonLinear dir: {mni_dir}")
    print(f"Mode: {mode}")
    print()

    total_bytes = 0
    any_unrecognized = False

    for run in RUNS:
        run_dir = mni_dir / "Results" / f"rfMRI_{run}"
        to_delete, run_bytes, unrecognized = plan_run_folder(run_dir, run)
        print(f"[{run}] {run_dir}")
        if not run_dir.exists():
            print("  (folder not found, skipping)")
            print()
            continue
        for f in to_delete:
            print(f"  DELETE  {f.name}  ({human(f.stat().st_size)})")
        if unrecognized:
            any_unrecognized = True
            for name in unrecognized:
                print(f"  UNRECOGNIZED, LEAVING ALONE: {name}  <-- please check this manually")
        print(f"  Subtotal: {human(run_bytes)}")
        print()
        total_bytes += run_bytes

        if args.execute:
            for f in to_delete:
                f.unlink()

    # Whole-folder deletions
    for rel in ["fsaverage_LR32k", str(Path("Results") / "rfMRI_REST")]:
        folder = mni_dir / rel
        folder_bytes = plan_whole_folder(folder)
        print(f"[whole folder] {folder}")
        if not folder.exists():
            print("  (not found, skipping)")
        else:
            print(f"  DELETE ENTIRE FOLDER  ({human(folder_bytes)})")
            if args.execute:
                shutil.rmtree(folder)
        print()
        total_bytes += folder_bytes

    print("=" * 70)
    print(f"Total {'reclaimed' if args.execute else 'reclaimable'}: {human(total_bytes)}")
    if any_unrecognized:
        print()
        print("WARNING: one or more unrecognized files were found and left untouched.")
        print("Review them manually -- this script will not guess whether they're needed.")
    if not args.execute:
        print()
        print("This was a DRY RUN. Nothing was deleted. Re-run with --execute to actually delete.")
    print("=" * 70)


if __name__ == "__main__":
    main()
