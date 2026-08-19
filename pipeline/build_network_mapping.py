"""
build_network_mapping.py

Generates the canonical Schaefer-300 (17-Network) parcel -> SN/FPCN/DMN
mapping table.

WHY READ IT FROM THE PTSERIES INSTEAD OF DOWNLOADING A LOOKUP TABLE:
The parcel names are read directly from the same *_Schaefer300.ptseries.nii
file the pipeline consumes. This guarantees the mapping's row order exactly
matches the column order rsHRF/PCMCI actually operate on -- there is no risk
of an externally-sourced CSV being in a different parcel order than your data.

MAPPING RULE (Yeo-17 -> triple network, as specified in the proposal):
    SalVentAttn  -> SN    (Salience / Ventral Attention)
    Cont         -> FPCN  (Frontoparietal Control)
    Default      -> DMN   (Default Mode)
    everything else -> Other

Usage:
    py build_network_mapping.py <path_to_any_Schaefer300_ptseries.nii> <output_csv_path>

Example:
    py build_network_mapping.py ^
        E:\\HCP\\100307\\100307_Rest3TRecommended\\100307\\MNINonLinear\\Results\\rfMRI_REST1_LR\\REST1_LR_Schaefer300.ptseries.nii ^
        E:\\Projects\\hcp-rshrf-network-dynamics\\mapping\\schaefer300_17network_mapping.csv
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import nibabel as nib

EXPECTED_ROI = 300


def classify_network(parcel_name: str) -> str:
    if "SalVentAttn" in parcel_name:
        return "SN"
    if "Cont" in parcel_name:
        return "FPCN"
    if "Default" in parcel_name:
        return "DMN"
    return "Other"


def hemisphere_of(parcel_name: str) -> str:
    if "_LH_" in parcel_name:
        return "LH"
    if "_RH_" in parcel_name:
        return "RH"
    return "Unknown"


def main() -> None:
    if len(sys.argv) != 3:
        print("Usage: py build_network_mapping.py <ptseries.nii> <output_csv>")
        sys.exit(1)

    ptseries_path = Path(sys.argv[1])
    output_csv = Path(sys.argv[2])

    if not ptseries_path.exists():
        raise FileNotFoundError(ptseries_path)

    img = nib.load(str(ptseries_path))
    header = img.header

    # For a ptseries: axis 0 = time (SeriesAxis), axis 1 = parcels (ParcelsAxis)
    parcel_axis = header.get_axis(1)
    parcel_names = [str(n) for n in parcel_axis.name]

    if len(parcel_names) != EXPECTED_ROI:
        raise ValueError(
            f"Expected {EXPECTED_ROI} parcels, got {len(parcel_names)}. "
            f"Check that this is the Schaefer-300 ptseries file."
        )

    rows = []
    for index, name in enumerate(parcel_names):
        rows.append(
            {
                "parcel_index": index,
                "parcel_name": name,
                "hemisphere": hemisphere_of(name),
                "network_group": classify_network(name),
            }
        )

    output_csv.parent.mkdir(parents=True, exist_ok=True)

    with output_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["parcel_index", "parcel_name", "hemisphere", "network_group"],
        )
        writer.writeheader()
        writer.writerows(rows)

    counts: dict[str, int] = {}
    for row in rows:
        counts[row["network_group"]] = counts.get(row["network_group"], 0) + 1

    print("Source file:")
    print(ptseries_path)
    print()
    print("Total parcels:", len(rows))
    print()
    print("Network group counts:")
    for group in ["SN", "FPCN", "DMN", "Other"]:
        print(f"  {group}: {counts.get(group, 0)}")
    print()
    print("Saved mapping to:")
    print(output_csv)


if __name__ == "__main__":
    main()
