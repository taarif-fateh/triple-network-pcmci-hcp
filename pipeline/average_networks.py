"""
average_networks.py

Averages per-parcel HRF-deconvolved time series into 3 network-level time
series (SN, FPCN, DMN), per the frozen network mapping.

ORDER OF OPERATIONS (locked, per docs/PIPELINE_SPEC.md and the pre-registration
at osf.io/fz42w, Measured Variables): this script operates on the ALREADY-
DECONVOLVED, already-concatenated 4-run combined matrix produced by
run_rshrf_pipeline.py. Averaging happens after per-parcel deconvolution, never
before -- averaging raw BOLD first would blur the regional HRF variability
that per-parcel blind deconvolution exists to correct for.

ROBUSTNESS: rather than assuming every subject's parcel column order matches
the order recorded in mapping/schaefer300_17network_mapping.csv (which was
derived from subject 100307 only -- see PIPELINE_SPEC.md Section 6, "Known
Limitations"), this script re-reads each subject's OWN parcel names from
their own ptseries file and looks up network membership by NAME, not
position. If order is identical across subjects (expected, since the same
atlas and wb_command call apply to everyone), output is unchanged either way.
If it is ever not identical, this still produces correct output instead of
silently mis-averaging.

Usage:
    py average_networks.py <SUBJECT_ID> <HCP_ROOT> <MAPPING_CSV>

Example:
    py average_networks.py 100307 E:\\HCP E:\\Projects\\hcp-rshrf-network-dynamics\\mapping\\schaefer300_17network_mapping.csv
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import nibabel as nib
import numpy as np

EXPECTED_ROI = 300
EXPECTED_TIME = 4800
NETWORKS = ["SN", "FPCN", "DMN"]


def load_mapping(mapping_csv: Path) -> dict[str, str]:
    """parcel_name -> network_group, from the frozen mapping CSV."""
    mapping: dict[str, str] = {}
    with mapping_csv.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            mapping[row["parcel_name"]] = row["network_group"]
    if len(mapping) != EXPECTED_ROI:
        raise ValueError(
            f"Expected {EXPECTED_ROI} parcels in mapping CSV, got {len(mapping)}."
        )
    return mapping


def get_subject_parcel_names(ptseries_path: Path) -> list[str]:
    """Read this subject's own parcel name order directly from their ptseries file."""
    if not ptseries_path.exists():
        raise FileNotFoundError(ptseries_path)
    img = nib.load(str(ptseries_path))
    parcel_axis = img.header.get_axis(1)
    names = [str(n) for n in parcel_axis.name]
    if len(names) != EXPECTED_ROI:
        raise ValueError(
            f"Expected {EXPECTED_ROI} parcels, got {len(names)} in {ptseries_path}."
        )
    return names


def build_network_indices(
    parcel_names: list[str], mapping: dict[str, str]
) -> dict[str, list[int]]:
    """For this subject's actual column order, which indices belong to each network."""
    indices: dict[str, list[int]] = {net: [] for net in NETWORKS}
    unmapped = []
    for idx, name in enumerate(parcel_names):
        if name not in mapping:
            unmapped.append(name)
            continue
        group = mapping[name]
        if group in NETWORKS:
            indices[group].append(idx)
    if unmapped:
        raise ValueError(
            f"{len(unmapped)} parcel name(s) in this subject's ptseries were not "
            f"found in the mapping CSV (first few: {unmapped[:5]}). This subject's "
            f"atlas application may differ from the reference subject (100307)."
        )
    return indices


def average_networks(
    deconvolved: np.ndarray, indices: dict[str, list[int]]
) -> np.ndarray:
    """deconvolved: (T, 300) -> returns (T, 3), columns ordered SN, FPCN, DMN."""
    n_time, n_roi = deconvolved.shape
    if n_roi != EXPECTED_ROI:
        raise ValueError(f"Expected {EXPECTED_ROI} columns, got {n_roi}.")
    out = np.zeros((n_time, len(NETWORKS)), dtype=np.float64)
    for col, net in enumerate(NETWORKS):
        cols = indices[net]
        if len(cols) == 0:
            raise ValueError(f"No parcels found for network {net}.")
        out[:, col] = deconvolved[:, cols].mean(axis=1)
    return out


def main() -> None:
    if len(sys.argv) != 4:
        print("Usage: py average_networks.py <SUBJECT_ID> <HCP_ROOT> <MAPPING_CSV>")
        sys.exit(1)

    subject_id = sys.argv[1]
    hcp_root = Path(sys.argv[2])
    mapping_csv = Path(sys.argv[3])

    subject_results = (
        hcp_root
        / subject_id
        / f"{subject_id}_Rest3TRecommended"
        / subject_id
        / "MNINonLinear"
        / "Results"
    )
    reference_ptseries = (
        subject_results / "rfMRI_REST1_LR" / "REST1_LR_Schaefer300.ptseries.nii"
    )

    combined_dir = (
        hcp_root
        / subject_id
        / f"{subject_id}_Rest3TRecommended"
        / "rsHRF_Schaefer300_TR072"
        / "combined"
    )
    deconvolved_npy = combined_dir / "REST1_REST2_PCMCI_deconvolved_4800x300.npy"

    print("Subject:", subject_id)
    print("Reference ptseries (for this subject's parcel order):", reference_ptseries)
    print("Deconvolved input:", deconvolved_npy)
    print("Mapping CSV:", mapping_csv)
    print()

    mapping = load_mapping(mapping_csv)
    parcel_names = get_subject_parcel_names(reference_ptseries)
    indices = build_network_indices(parcel_names, mapping)

    print("Network parcel counts (this subject, name-verified against mapping):")
    for net in NETWORKS:
        print(f"  {net}: {len(indices[net])}")
    print()

    if not deconvolved_npy.exists():
        raise FileNotFoundError(deconvolved_npy)
    deconvolved = np.load(deconvolved_npy)
    print("Deconvolved input shape:", deconvolved.shape)

    if deconvolved.shape[0] != EXPECTED_TIME:
        print(f"WARNING: expected {EXPECTED_TIME} timepoints, got {deconvolved.shape[0]}.")

    network_series = average_networks(deconvolved, indices)
    print("Network-averaged output shape:", network_series.shape, "(columns: SN, FPCN, DMN)")

    if not np.all(np.isfinite(network_series)):
        raise ValueError("Non-finite values in network-averaged output.")

    out_npy = combined_dir / "network_averaged_SN_FPCN_DMN.npy"
    out_csv = combined_dir / "network_averaged_SN_FPCN_DMN.csv"

    np.save(out_npy, network_series)
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(NETWORKS)
        writer.writerows(network_series.tolist())

    print()
    print("Saved:")
    print(" ", out_npy)
    print(" ", out_csv)


if __name__ == "__main__":
    main()
