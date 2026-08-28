"""
run_pcmci.py

Runs PCMCI on the network-averaged (SN, FPCN, DMN) time series and produces
the 6 directed path coefficients (SN<->FPCN, FPCN<->DMN, SN<->DMN) that feed
H1, H3, and H4 of the pre-registration (osf.io/fz42w).

LOCKED PARAMETERS (pre-registration, Measured Variables / Analyses):
    tau_min = 1, tau_max = 5, test = ParCorr
    Target pair-level false-positive rate = 0.01 (as stated in the
    registration's "alpha (MCI significance) = 0.01")

LAG-AGGREGATION RULE (docs/PIPELINE_SPEC.md, Section 7, dated 2026-08-25,
post-registration addendum): for each directed pair, take the coefficient
at whichever lag (1-5) has the smallest MCI-test p-value; record 0 if not
significant.

PER-LAG THRESHOLD CORRECTION (docs/PIPELINE_SPEC.md, Section 9, dated
2026-08-27, post-registration addendum): applying the registration's
alpha=0.01 directly as the per-lag threshold inside a "pick the best of 5
lags" rule does not achieve a 0.01 false-positive rate at the PAIR level --
it inflates it. A null simulation (AR(1) + contemporaneous-correlation
processes with zero true directed effect, matching run_pcmci.py's exact
call signature) found an empirical false-positive rate of ~5-6% against
this nominal 1%, consistent with the theoretical expectation for an
uncorrected minimum-of-5 selection (1-(1-0.01)^5 = 4.9%). A Sidak-corrected
per-lag threshold of alpha_per_lag = 1-(1-0.01)^(1/5) ~= 0.002 was verified
(independently re-simulated, n=900 pair-tests across 2 null regimes) to
restore the pair-level rate to ~1.4% (95% CI includes the 1% target), while
recovering a known ground-truth signal identically to the uncorrected
threshold (no meaningful power loss for a real effect).

TAU_MIN/TAU_MAX/test remain exactly as registered. Only the per-lag
selection threshold changes, and only because the registration's own
stated 0.01 target requires it at the pair level once the (unregistered,
addendum-specified) multi-lag selection rule is taken into account.

pc_alpha (PC1 condition-selection step) = None, i.e. tigramite's own
automatic selection via its built-in model-selection criterion -- also
undocumented in the original registration, also logged in Section 7.

This script has been validated against a synthetic ground-truth case
(known simulated X0->X1 link at a known lag) before being run on any real
data -- see project chat history / commit log for that validation.

Usage:
    py run_pcmci.py <SUBJECT_ID> <HCP_ROOT>

Example:
    py run_pcmci.py 100307 E:\\HCP
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from tigramite import data_processing as pp
from tigramite.independence_tests.parcorr import ParCorr
from tigramite.pcmci import PCMCI

TAU_MIN = 1
TAU_MAX = 5
TARGET_PAIR_ALPHA = 0.01  # the registration's stated target, at the PAIR level
N_LAGS = TAU_MAX - TAU_MIN + 1
ALPHA = 1 - (1 - TARGET_PAIR_ALPHA) ** (1 / N_LAGS)  # Sidak-corrected per-lag threshold (~0.002)
PC_ALPHA = None  # tigramite automatic selection -- see Section 7 addendum
NETWORKS = ["SN", "FPCN", "DMN"]


def aggregate_pair(
    val_matrix: np.ndarray, p_matrix: np.ndarray, i: int, j: int
) -> tuple[float, int | None, float]:
    """Locked lag-aggregation rule: min-p-value lag, 0 if not significant
    at the Sidak-corrected per-lag threshold (see Section 9 addendum)."""
    p_slice = p_matrix[i, j, TAU_MIN : TAU_MAX + 1]
    val_slice = val_matrix[i, j, TAU_MIN : TAU_MAX + 1]
    best_idx = int(np.argmin(p_slice))
    best_lag = TAU_MIN + best_idx
    best_p = float(p_slice[best_idx])
    if best_p < ALPHA:
        return float(val_slice[best_idx]), best_lag, best_p
    return 0.0, None, best_p


def main() -> None:
    if len(sys.argv) != 3:
        print("Usage: py run_pcmci.py <SUBJECT_ID> <HCP_ROOT>")
        sys.exit(1)

    subject_id = sys.argv[1]
    hcp_root = Path(sys.argv[2])

    combined_dir = (
        hcp_root
        / subject_id
        / f"{subject_id}_Rest3TRecommended"
        / "rsHRF_Schaefer300_TR072"
        / "combined"
    )
    input_npy = combined_dir / "network_averaged_SN_FPCN_DMN.npy"

    print("Subject:", subject_id)
    print("Input:", input_npy)
    print("Parameters: tau_min=%d, tau_max=%d, pc_alpha=%s (ParCorr)"
          % (TAU_MIN, TAU_MAX, PC_ALPHA))
    print("Target pair-level alpha (registration): %.3f" % TARGET_PAIR_ALPHA)
    print("Sidak-corrected per-lag threshold (Section 9 addendum): %.5f" % ALPHA)
    print()

    if not input_npy.exists():
        raise FileNotFoundError(input_npy)
    data = np.load(input_npy)
    print("Input shape:", data.shape)
    if data.shape[1] != 3:
        raise ValueError(f"Expected 3 columns (SN, FPCN, DMN), got {data.shape[1]}.")
    if not np.all(np.isfinite(data)):
        raise ValueError("Non-finite values in input.")

    dataframe = pp.DataFrame(data, var_names=NETWORKS)
    parcorr = ParCorr(significance="analytic")
    pcmci = PCMCI(dataframe=dataframe, cond_ind_test=parcorr, verbosity=0)

    print("Running PCMCI...")
    results = pcmci.run_pcmci(
        tau_min=TAU_MIN, tau_max=TAU_MAX, pc_alpha=PC_ALPHA, alpha_level=ALPHA
    )
    val_matrix = results["val_matrix"]
    p_matrix = results["p_matrix"]
    print("Done. val_matrix shape:", val_matrix.shape)
    print()

    # Save full matrices for audit/transparency -- not just the reduced summary
    np.save(combined_dir / "pcmci_val_matrix.npy", val_matrix)
    np.save(combined_dir / "pcmci_p_matrix.npy", p_matrix)

    pairs = [(i, j) for i in range(3) for j in range(3) if i != j]
    summary = {}
    print("Directed path coefficients (locked aggregation rule):")
    for i, j in pairs:
        coef, lag, p = aggregate_pair(val_matrix, p_matrix, i, j)
        key = f"{NETWORKS[i]}->{NETWORKS[j]}"
        summary[key] = {"coefficient": coef, "lag": lag, "min_p_value": p}
        lag_str = f"tau={lag}" if lag is not None else "not significant"
        print(f"  {key}: coef={coef:.4f}  ({lag_str}, min p={p:.4g})")

    out_json = combined_dir / "pcmci_path_coefficients.json"
    with out_json.open("w", encoding="utf-8") as handle:
        json.dump(
            {
                "subject_id": subject_id,
                "parameters": {
                    "tau_min": TAU_MIN,
                    "tau_max": TAU_MAX,
                    "target_pair_alpha": TARGET_PAIR_ALPHA,
                    "sidak_corrected_per_lag_alpha": ALPHA,
                    "pc_alpha": PC_ALPHA,
                    "test": "ParCorr",
                },
                "paths": summary,
            },
            handle,
            indent=2,
        )

    out_csv = combined_dir / "pcmci_path_coefficients.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["path", "coefficient", "lag", "min_p_value"])
        for key, v in summary.items():
            writer.writerow([key, v["coefficient"], v["lag"], v["min_p_value"]])

    print()
    print("Saved:")
    print(" ", combined_dir / "pcmci_val_matrix.npy")
    print(" ", combined_dir / "pcmci_p_matrix.npy")
    print(" ", out_json)
    print(" ", out_csv)


if __name__ == "__main__":
    main()
