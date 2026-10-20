r"""
compute_motion_exclusions.py  (post-registration, outcome-blind)

Computes the motion quantities the registration needs (osf.io/fz42w, Unit of analysis,
criteria (a)-(c)) from each subject's HCP Movement_Regressors.txt, and flags subjects who
fail them. Reads NO behavioral or connectivity data.

Definitions (these are the choices the registration left open; they are recorded here and
in the OSF update, and must be fixed BEFORE running this on the real data):
  FD (framewise displacement), Power et al. 2012:
      FD_t = |dx|+|dy|+|dz| + R*(|d_rotx|+|d_roty|+|d_rotz|)   (rotations in radians)
  with R = 50 mm. Uses columns 1-6 of Movement_Regressors.txt (3 translations in mm,
  3 rotations in degrees). The 12-column file's derivative columns are only used as a
  sanity check that columns 1-6 are what we think they are.
  Each run has 1200 frames and so 1199 FD values (the first frame has no predecessor and
  is not counted).
  A frame is "motion-censored" if FD > CENSOR_MM (the required 4th argument).

Exclusion rules (registered):
  (a) mean FD > 0.25 mm in either session (REST1 = LR+RL, REST2 = LR+RL)
  (b) > 15% of frames censored in any of the 4 runs
  (c) any of the 4 runs' Movement_Regressors.txt missing or unreadable

Usage (run from the repo root):
  py pipeline\compute_motion_exclusions.py <HCP_ROOT> <SUBJECT_ID_LIST> <OUT_CSV> <CENSOR_MM>
Example:
  py pipeline\compute_motion_exclusions.py E:\HCP docs\final_subject_ids.txt docs\motion_table.csv 0.25
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd

RADIUS_MM = 50.0
MEANFD_CUTOFF = 0.25      # registered, mm, per session
PCT_CENSORED_CUTOFF = 15  # registered, percent of frames, per run
RUNS = ["REST1_LR", "REST1_RL", "REST2_LR", "REST2_RL"]
N_FRAMES = 1200


def run_path(root: Path, sid: str, run: str) -> Path:
    return (root / sid / f"{sid}_Rest3TRecommended" / sid / "MNINonLinear" / "Results"
            / f"rfMRI_{run}" / "Movement_Regressors.txt")


def fd_from_regressors(mat: np.ndarray) -> tuple[np.ndarray, float]:
    """Return (FD, deriv_check) for a (T,12) Movement_Regressors matrix.
    deriv_check = max abs difference between columns 7-12 and the backward difference of
    columns 1-6 (should be ~0 if the column layout is as assumed)."""
    p = mat[:, :6].copy()
    d = np.diff(p, axis=0)
    chk = float(np.max(np.abs(mat[1:, 6:12] - d))) if mat.shape[1] >= 12 else float("nan")
    rot = np.deg2rad(d[:, 3:6]) * RADIUS_MM
    fd = np.abs(d[:, 0:3]).sum(axis=1) + np.abs(rot).sum(axis=1)
    return fd, chk


def main() -> None:
    if len(sys.argv) != 5:
        print(__doc__)
        sys.exit(1)
    root, id_file, out_csv = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    censor_mm = float(sys.argv[4])
    ids = [s.strip() for s in id_file.read_text().split() if s.strip()]
    print(f"Subjects: {len(ids)}   frame-censoring threshold: FD > {censor_mm} mm   "
          f"mean-FD cutoff: {MEANFD_CUTOFF} mm   censored-frames cutoff: {PCT_CENSORED_CUTOFF}%")

    rows, max_rot, max_chk = [], [], 0.0
    for sid in ids:
        row = {"subject": sid}
        problems, fds = [], {}
        for run in RUNS:
            fp = run_path(root, sid, run)
            try:
                mat = np.loadtxt(fp)
                if mat.ndim != 2 or mat.shape[0] != N_FRAMES or mat.shape[1] < 6:
                    raise ValueError(f"shape {mat.shape}, expected ({N_FRAMES}, >=6)")
                if not np.all(np.isfinite(mat)):
                    raise ValueError("non-finite values")
            except Exception as exc:  # missing/unreadable/odd shape -> fails (c)
                problems.append(f"{run}: {exc}")
                continue
            fd, chk = fd_from_regressors(mat)
            fds[run] = fd
            max_chk = max(max_chk, chk)
            max_rot.append(float(np.max(np.abs(mat[:, 3:6]))))
            row[f"mean_fd_{run}"] = float(fd.mean())
            row[f"pct_censored_{run}"] = float(100.0 * np.mean(fd > censor_mm))
        row["files_ok"] = len(fds) == 4
        row["file_problems"] = "; ".join(problems)
        if row["files_ok"]:
            row["mean_fd_REST1"] = (row["mean_fd_REST1_LR"] + row["mean_fd_REST1_RL"]) / 2
            row["mean_fd_REST2"] = (row["mean_fd_REST2_LR"] + row["mean_fd_REST2_RL"]) / 2
            row["mean_fd_all"] = float(np.mean([row[f"mean_fd_{r}"] for r in RUNS]))
            row["max_pct_censored"] = max(row[f"pct_censored_{r}"] for r in RUNS)
            row["fail_mean_fd"] = bool(max(row["mean_fd_REST1"], row["mean_fd_REST2"]) > MEANFD_CUTOFF)
            row["fail_censored"] = bool(row["max_pct_censored"] > PCT_CENSORED_CUTOFF)
        else:
            row["fail_mean_fd"] = row["fail_censored"] = None
        row["motion_pass"] = bool(row["files_ok"] and not row["fail_mean_fd"] and not row["fail_censored"])
        rows.append(row)

    df = pd.DataFrame(rows)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)

    n = len(df)
    print(f"\nWrote {out_csv}")
    print(f"  files complete (c):        {int(df.files_ok.sum())} / {n}   (fail: {n - int(df.files_ok.sum())})")
    print(f"  fail mean FD > {MEANFD_CUTOFF} (a):    {int((df.fail_mean_fd == True).sum())}")
    print(f"  fail > {PCT_CENSORED_CUTOFF}% censored (b):  {int((df.fail_censored == True).sum())}")
    print(f"  PASS all motion criteria:  {int(df.motion_pass.sum())} / {n}")
    if df.files_ok.any():
        print(f"  mean_fd_all: median {df.mean_fd_all.median():.3f}  max {df.mean_fd_all.max():.3f} mm")
    print("\nSanity checks:")
    print(f"  max |derivative column - diff(columns 1-6)| over all runs: {max_chk:.2e}  (should be ~0)")
    if max_rot:
        med = float(np.median(max_rot))
        print(f"  median over runs of max |rotation| in the file: {med:.3f}  "
              f"(degrees expected: ~0.1-2; if ~0.001-0.03 the file is in radians and FD is wrong)")
        if med < 0.05:
            print("  WARNING: rotations look like radians. Do not use this table; tell me.")
    if (~df.files_ok).any():
        print("\nSubjects failing (c):")
        for _, r in df[~df.files_ok].iterrows():
            print(f"  {r.subject}: {r.file_problems}")


if __name__ == "__main__":
    main()
