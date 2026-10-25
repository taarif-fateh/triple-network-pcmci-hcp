r"""
make_split.py  (post-registration, outcome-blind)

Writes the fixed Split-Half A/B assignment for the 864 analysed subjects.
Reads ONLY the columns subject, sex and age_band from the analysis table. No outcome,
connectivity or motion column is read. Random split within each sex (no family data).

Usage:
  py pipeline\make_split.py docs\analysis_table_864_fc.csv docs\split_halves.txt

Rule (spec Section 15.5): seed 20261027, numpy PCG64 (default_rng); subject IDs sorted
numerically; within each sex (F first, then M) the IDs are shuffled with rng.permutation;
the first sex group gives ceil(n/2) to half A, the second group fills A up to N//2.
Fails (exit 1, nothing written) if N != 864, the halves are not 432/432, or the output
file already exists (the split is made once).
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261027
EXPECTED_N = 864


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    in_csv, out_txt = Path(sys.argv[1]), Path(sys.argv[2])
    if out_txt.exists():
        print(f"FAILED: {out_txt} exists. The split is made once; nothing written.")
        sys.exit(1)
    df = pd.read_csv(in_csv, usecols=["subject", "sex", "age_band"], dtype=str)
    if len(df) != EXPECTED_N or df["subject"].duplicated().any():
        print(f"FAILED: expected {EXPECTED_N} unique subjects, found {len(df)}. Nothing written.")
        sys.exit(1)
    if df[["sex", "age_band"]].isna().any().any() or set(df["sex"]) != {"F", "M"}:
        print("FAILED: sex must be F/M with no missing values or age_band missing. Nothing written.")
        sys.exit(1)
    df["sid"] = df["subject"].astype(int)
    df = df.sort_values("sid").reset_index(drop=True)

    rng = np.random.default_rng(SEED)
    half = {}
    a_total, target_a = 0, EXPECTED_N // 2
    for k, sex in enumerate(["F", "M"]):
        ids = df.loc[df["sex"] == sex, "subject"].tolist()
        order = rng.permutation(len(ids))
        n_a = -(-len(ids) // 2) if k == 0 else target_a - a_total
        a_total += n_a
        for j, idx in enumerate(order):
            half[ids[idx]] = "A" if j < n_a else "B"
    df["half"] = df["subject"].map(half)
    counts = df["half"].value_counts().to_dict()
    if counts.get("A") != target_a or counts.get("B") != EXPECTED_N - target_a:
        print(f"FAILED: halves are {counts}, expected {target_a}/{EXPECTED_N - target_a}. Nothing written.")
        sys.exit(1)

    out_txt.parent.mkdir(parents=True, exist_ok=True)
    with open(out_txt, "w", newline="") as fh:
        fh.write("subject half\n")
        for _, r in df.iterrows():
            fh.write(f"{r['subject']} {r['half']}\n")
    sha = hashlib.sha256(out_txt.read_bytes()).hexdigest()

    print(f"Wrote {out_txt}: {len(df)} subjects, seed {SEED}")
    print("Counts (sex x half):")
    print(pd.crosstab(df["sex"], df["half"]).to_string())
    print("Counts (age band x half):")
    print(pd.crosstab(df["age_band"], df["half"]).to_string())
    print(f"SHA-256 of {out_txt.name}: {sha}")


if __name__ == "__main__":
    main()
