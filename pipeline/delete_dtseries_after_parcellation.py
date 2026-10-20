"""
delete_dtseries_after_parcellation.py

Deletes ONLY the 4 raw dtseries.nii files for a subject, once each has a
verified, correctly-shaped ptseries.nii sitting next to it. Nothing else is
touched -- ptseries.nii, Movement_*.txt, and everything in the derived
rsHRF_Schaefer300_TR072/ tree are left exactly as they are.

WHY DTSERIES ONLY, NOT PTSERIES TOO:
dtseries.nii's only purpose in this pipeline is being the input to
parcellation (wb_command -cifti-parcellate). Nothing downstream of that --
run_rshrf_pipeline.py, average_networks.py, run_pcmci.py -- ever reads
dtseries.nii again, and re-parcellating with a different atlas isn't part
of any planned analysis (Schaefer-300 17-network is locked in the
pre-registration). So dtseries is safely dead weight the moment its
ptseries.nii exists and is shape-verified -- no need to wait for later
pipeline stages to succeed.

ptseries.nii is NOT deleted here, on purpose: average_networks.py re-derives
each subject's parcel names at runtime from the ptseries CIFTI header
(img.header.get_axis(1)) as its own robustness check against position-based
mismatches across subjects. run_rshrf_pipeline.py's bold/*.npy is a bare
NumPy array with no such metadata -- it reproduces the ptseries NUMBERS but
not the file itself, so it can't substitute for ptseries.nii if
average_networks.py ever needs to be re-run for this subject. ptseries.nii
is also tiny (~1.83MB x 4 = ~7MB/subject, ~7GB at N=950) so there's no real
space pressure to delete it anyway -- dtseries was the actual problem
(~1.75GB/subject, ~1.4-1.7TB at full cohort).

SAFETY GATE: for each run, refuses to delete that run's dtseries.nii unless
its ptseries.nii exists AND loads with shape (1200, 300). If any run fails
this check, that run's dtseries.nii is left alone and reported -- deletion
proceeds independently per run, not all-or-nothing per subject.

Usage:
    py delete_dtseries_after_parcellation.py <SUBJECT_ID> <HCP_ROOT> [--execute]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import nibabel as nib

RUNS = ["REST1_LR", "REST1_RL", "REST2_LR", "REST2_RL"]
EXPECTED_SHAPE = (1200, 300)


def human(n: int) -> str:
    return f"{n / (1024**2):.1f} MB"


def verify_ptseries(path: Path) -> tuple[bool, str]:
    if not path.exists():
        return False, "ptseries.nii not found"
    try:
        shape = nib.load(str(path)).shape
    except Exception as exc:  # noqa: BLE001
        return False, f"failed to load: {exc}"
    if tuple(shape) != EXPECTED_SHAPE:
        return False, f"unexpected shape {shape}"
    return True, f"shape {shape} OK"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("subject_id")
    parser.add_argument("hcp_root")
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()

    hcp_root = Path(args.hcp_root)
    subject_id = args.subject_id
    results_dir = (
        hcp_root / subject_id / f"{subject_id}_Rest3TRecommended"
        / subject_id / "MNINonLinear" / "Results"
    )

    mode = "EXECUTE" if args.execute else "DRY RUN"
    print(f"Subject: {subject_id}")
    print(f"Results dir: {results_dir}")
    print(f"Mode: {mode}")
    print()

    total_bytes = 0
    for run in RUNS:
        run_dir = results_dir / f"rfMRI_{run}"
        dtseries = run_dir / f"rfMRI_{run}_Atlas_MSMAll_hp2000_clean_rclean_tclean.dtseries.nii"
        ptseries = run_dir / f"{run}_Schaefer300.ptseries.nii"

        print(f"[{run}]")
        ok, msg = verify_ptseries(ptseries)
        print(f"  ptseries check: {msg}")

        if not ok:
            print(f"  SKIPPING dtseries deletion for {run} -- ptseries not verified.")
            print()
            continue

        if not dtseries.exists():
            print(f"  dtseries already gone, nothing to do.")
            print()
            continue

        size = dtseries.stat().st_size
        total_bytes += size
        print(f"  {'DELETE' if args.execute else 'WOULD DELETE'} {dtseries.name}  ({human(size)})")
        if args.execute:
            dtseries.unlink()
        print()

    print("=" * 70)
    print(f"Total {'reclaimed' if args.execute else 'reclaimable'}: {human(total_bytes)}")
    if not args.execute:
        print("This was a DRY RUN. Re-run with --execute to actually delete.")
    print("=" * 70)


if __name__ == "__main__":
    main()
