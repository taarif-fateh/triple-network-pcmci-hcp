"""
audit_lag_aggregation_calibration.py

DIAGNOSTIC / AUDIT TOOL -- not part of the main pipeline. Does not modify,
import, or touch run_pcmci.py or any checksummed file. Reimplements the
same lag-aggregation logic independently, from the specification in
docs/PIPELINE_SPEC.md, for auditing purposes.

Checks whether run_pcmci.py's lag-aggregation rule (pick the coefficient at
whichever lag, tau=1..5, has the smallest MCI-test p-value; record 0 if not
significant) achieves its intended pair-level false-positive rate under a
true null (zero directed effect at any lag).

BACKGROUND: selecting the minimum of several correlated p-values and
comparing it to an uncorrected single-test threshold inflates the true
false-positive rate -- this is what the simulation below quantifies, and
what motivated the Sidak-corrected per-lag threshold documented in
docs/PIPELINE_SPEC.md, Section 9 (dated 2026-08-27).

Simulates 3-node (SN, FPCN, DMN) time series under a NULL generative model:
VAR(1) with only diagonal (self-autocorrelation) coefficients -- zero true
cross-node directed effect at any lag -- plus contemporaneously correlated
innovations, matching the autocorrelation and resting-state cross-network
correlation structure real HRF-deconvolved BOLD has, without any of it
being causal or lagged.

For each simulated null dataset, runs the EXACT same PCMCI call as
run_pcmci.py (tau_min=1, tau_max=5, ParCorr, pc_alpha=None) and reports the
empirical false-positive rate under both the corrected (Sidak) and
uncorrected (flat 0.01) per-lag threshold, for direct comparison.

Usage:
    py audit_lag_aggregation_calibration.py [--n-sims 150] [--n-time 4800] [--seed 0]
"""

from __future__ import annotations

import argparse

import numpy as np
from tigramite import data_processing as pp
from tigramite.independence_tests.parcorr import ParCorr
from tigramite.pcmci import PCMCI

TAU_MIN = 1
TAU_MAX = 5
TARGET_PAIR_ALPHA = 0.01
N_LAGS = TAU_MAX - TAU_MIN + 1
CORRECTED_ALPHA = 1 - (1 - TARGET_PAIR_ALPHA) ** (1 / N_LAGS)
NETWORKS = ["SN", "FPCN", "DMN"]
PAIRS = [(i, j) for i in range(3) for j in range(3) if i != j]

NULL_SCENARIOS = [
    ("white_noise", (0.0, 0.0, 0.0), 0.0),
    ("moderate_AR_moderate_contemp", (0.3, 0.3, 0.3), 0.3),
    ("realistic_AR_realistic_contemp", (0.4, 0.35, 0.4), 0.4),
]


def simulate_null(n_time: int, ar_diag, contemp_corr: float, rng: np.random.Generator) -> np.ndarray:
    """VAR(1), diagonal-only (zero true cross-node effect), correlated innovations."""
    n = 3
    a = np.diag(ar_diag)
    c = np.full((n, n), contemp_corr, dtype=float)
    np.fill_diagonal(c, 1.0)
    chol = np.linalg.cholesky(c)
    x = np.zeros((n_time, n))
    x[0] = rng.normal(size=n)
    for t in range(1, n_time):
        x[t] = a @ x[t - 1] + chol @ rng.normal(size=n)
    return x


def aggregate(val_matrix, p_matrix, i, j, alpha):
    p_slice = p_matrix[i, j, TAU_MIN : TAU_MAX + 1]
    val_slice = val_matrix[i, j, TAU_MIN : TAU_MAX + 1]
    idx = int(np.argmin(p_slice))
    if p_slice[idx] < alpha:
        return val_slice[idx]
    return 0.0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-sims", type=int, default=150)
    parser.add_argument("--n-time", type=int, default=4800)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)

    print(f"Target pair-level alpha: {TARGET_PAIR_ALPHA}")
    print(f"Uncorrected per-lag threshold (original Section 7 rule): {TARGET_PAIR_ALPHA}")
    print(f"Sidak-corrected per-lag threshold (Section 9 fix): {CORRECTED_ALPHA:.5f}")
    print()

    for name, ar_diag, contemp_corr in NULL_SCENARIOS:
        flags_uncorrected = []
        flags_corrected = []
        for _ in range(args.n_sims):
            data = simulate_null(args.n_time, ar_diag, contemp_corr, rng)
            dataframe = pp.DataFrame(data, var_names=NETWORKS)
            pcmci = PCMCI(dataframe=dataframe, cond_ind_test=ParCorr(significance="analytic"), verbosity=0)
            results = pcmci.run_pcmci(tau_min=TAU_MIN, tau_max=TAU_MAX, pc_alpha=None, alpha_level=0.05)
            val_matrix, p_matrix = results["val_matrix"], results["p_matrix"]
            for i, j in PAIRS:
                flags_uncorrected.append(int(aggregate(val_matrix, p_matrix, i, j, TARGET_PAIR_ALPHA) != 0.0))
                flags_corrected.append(int(aggregate(val_matrix, p_matrix, i, j, CORRECTED_ALPHA) != 0.0))

        n = len(flags_uncorrected)
        rate_unc = float(np.mean(flags_uncorrected))
        rate_cor = float(np.mean(flags_corrected))
        se_unc = (rate_unc * (1 - rate_unc) / n) ** 0.5
        se_cor = (rate_cor * (1 - rate_cor) / n) ** 0.5
        print(
            f"{name:32s} uncorrected={rate_unc:.4f} (+/-{1.96*se_unc:.4f})  "
            f"corrected={rate_cor:.4f} (+/-{1.96*se_cor:.4f})  n={n} pair-tests"
        )


if __name__ == "__main__":
    main()
