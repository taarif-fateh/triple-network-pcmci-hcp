
from __future__ import annotations

import hashlib
import math
import json
import platform
import sys
from pathlib import Path

import nibabel as nib
import numpy as np


# =============================================================================
# INDEPENDENT HRF RECONSTRUCTION
# =============================================================================

SCRIPT_PATH = Path(__file__).resolve()
INDEPENDENT_ROOT = SCRIPT_PATH.parents[1]
HCP_INPUT = (
    Path(r"E:\HCP\100307\100307_Rest3TRecommended")
    / "100307"
    / "MNINonLinear"
    / "Results"
    / "rfMRI_REST1_LR"
    / "REST1_LR_Schaefer300.ptseries.nii"
)

TR_SECONDS = 0.72
MICROTIME_DT = 0.24
MICROTIME_COUNT = 101

N_ROI = 300
N_TIME = 1200

EVENT_THRESHOLD_Z = 1.0
MIN_EVENT_SEPARATION = 8

LAG_MIN = 16
LAG_MAX = 33

RIDGE_ALPHA = 1e-2
WIENER_ALPHA = 1e-2

OUTPUT_DIR = INDEPENDENT_ROOT / "reconstruct"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def finite_check(name: str, array: np.ndarray) -> None:
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} contains NaN or Inf values.")


def zscore(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    mean = np.mean(x)
    std = np.std(x)

    if not np.isfinite(std) or std <= np.finfo(float).eps:
        return np.zeros_like(x)

    return (x - mean) / std


def normalize_columns(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    mean = np.mean(x, axis=0, keepdims=True)
    std = np.std(x, axis=0, keepdims=True)
    std[std <= np.finfo(float).eps] = 1.0
    return (x - mean) / std


def load_hcp_cifti(path: Path) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(f"HCP input not found: {path}")

    image = nib.load(str(path))
    data = np.asarray(image.get_fdata(dtype=np.float64))

    if data.ndim != 2:
        raise ValueError(f"Expected 2-D CIFTI data, got shape {data.shape}.")

    if data.shape == (N_TIME, N_ROI):
        bold = data
    elif data.shape == (N_ROI, N_TIME):
        bold = data.T
    else:
        raise ValueError(
            f"Expected ({N_TIME}, {N_ROI}) or ({N_ROI}, {N_TIME}), "
            f"got {data.shape}."
        )

    finite_check("BOLD", bold)
    return bold


def canonical_hrf(microtime: np.ndarray) -> np.ndarray:
    t = np.asarray(microtime, dtype=np.float64)

    def gamma_pdf(time: np.ndarray, shape: float, scale: float) -> np.ndarray:
        result = np.zeros_like(time)
        positive = time > 0

        log_pdf = (
            (shape - 1.0) * np.log(np.maximum(time[positive], 1e-12))
            - time[positive] / scale
            - math.lgamma(shape)
            - shape * np.log(scale)
        )

        result[positive] = np.exp(log_pdf)
        return result

    main = gamma_pdf(t, 6.0, 0.9)
    undershoot = gamma_pdf(t, 12.0, 0.9)

    hrf = main - undershoot / 6.0

    area = np.sum(np.abs(hrf))
    if area > 0:
        hrf = hrf / area

    return hrf


def canonical_basis(microtime: np.ndarray) -> np.ndarray:
    t = np.asarray(microtime, dtype=np.float64)

    hrf = canonical_hrf(t)

    dt = float(t[1] - t[0])
    derivative = np.gradient(hrf, dt)
    dispersion = np.gradient(derivative, dt)

    def normalize(x: np.ndarray) -> np.ndarray:
        norm = np.linalg.norm(x)
        if norm <= np.finfo(float).eps:
            return x.copy()
        return x / norm

    basis = np.column_stack(
        [
            normalize(hrf),
            normalize(derivative),
            normalize(dispersion),
        ]
    )

    return basis


def detect_events(signal: np.ndarray) -> np.ndarray:
    z = zscore(signal)
    candidates = np.flatnonzero(z > EVENT_THRESHOLD_Z)

    if candidates.size == 0:
        return np.array([], dtype=np.int64)

    selected: list[int] = []

    for index in candidates:
        if not selected:
            selected.append(int(index))
            continue

        if index - selected[-1] >= MIN_EVENT_SEPARATION:
            selected.append(int(index))

    return np.asarray(selected, dtype=np.int64)


def event_vector(events: np.ndarray, n_time: int) -> np.ndarray:
    vector = np.zeros(n_time, dtype=np.float64)

    valid = events[(events >= 0) & (events < n_time)]
    vector[valid] = 1.0

    return vector


def shifted_event_design(
    events: np.ndarray,
    n_time: int,
    lag: int,
) -> np.ndarray:
    design = np.zeros(n_time, dtype=np.float64)

    shifted = events + int(lag)
    valid = shifted[(shifted >= 0) & (shifted < n_time)]
    design[valid] = 1.0

    return design


def convolve_events(
    events: np.ndarray,
    kernel: np.ndarray,
    n_time: int,
) -> np.ndarray:
    result = np.convolve(events, kernel, mode="full")
    return result[:n_time]


def fit_basis_model(
    signal: np.ndarray,
    events: np.ndarray,
    basis: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    designs = []

    for column in range(basis.shape[1]):
        designs.append(
            convolve_events(
                events,
                basis[:, column],
                signal.size,
            )
        )

    design = np.column_stack(designs)

    gram = design.T @ design
    penalty = RIDGE_ALPHA * np.eye(design.shape[1])

    rhs = design.T @ signal

    beta = np.linalg.solve(gram + penalty, rhs)
    fitted = design @ beta

    return beta, fitted


def fitted_signal(
    events: np.ndarray,
    basis: np.ndarray,
    beta: np.ndarray,
    n_time: int,
) -> np.ndarray:
    signal = np.zeros(n_time, dtype=np.float64)

    for column in range(basis.shape[1]):
        component = convolve_events(
            events,
            basis[:, column],
            n_time,
        )
        signal += beta[column] * component

    return signal


def select_lag(
    signal: np.ndarray,
    events: np.ndarray,
    basis: np.ndarray,
) -> int:
    best_lag = LAG_MIN
    best_score = -np.inf

    for lag in range(LAG_MIN, LAG_MAX + 1):
        shifted = shifted_event_design(
            events,
            signal.size,
            lag,
        )

        if np.count_nonzero(shifted) < 2:
            continue

        beta, fitted = fit_basis_model(
            signal,
            shifted,
            basis,
        )

        residual = signal - fitted

        total = np.sum((signal - np.mean(signal)) ** 2)
        error = np.sum(residual ** 2)

        if total <= np.finfo(float).eps:
            score = -error
        else:
            score = 1.0 - error / total

        if score > best_score:
            best_score = score
            best_lag = lag

    return int(best_lag)


def reconstruct_hrf(
    signal: np.ndarray,
    events: np.ndarray,
    basis: np.ndarray,
    lag: int,
) -> tuple[np.ndarray, np.ndarray]:
    shifted = shifted_event_design(
        events,
        signal.size,
        lag,
    )

    beta, _ = fit_basis_model(
        signal,
        shifted,
        basis,
    )

    waveform = basis @ beta
    return beta, waveform


def regularized_wiener_deconvolution(
    signal: np.ndarray,
    events: np.ndarray,
    alpha: float,
) -> np.ndarray:
    signal = np.asarray(signal, dtype=np.float64)
    events = np.asarray(events, dtype=np.float64)

    n = signal.size

    event_fft = np.fft.rfft(events, n=n)
    signal_fft = np.fft.rfft(signal, n=n)

    denominator = np.abs(event_fft) ** 2 + alpha
    response_fft = signal_fft * np.conj(event_fft) / denominator

    response = np.fft.irfft(response_fft, n=n)

    return response


def save_array(path: Path, array: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, np.asarray(array))


def save_metadata(
    path: Path,
    bold_sha256: str,
    total_events: int,
    lags: np.ndarray,
) -> None:
    metadata = {
        "script": str(SCRIPT_PATH),
        "python": sys.version,
        "platform": platform.platform(),
        "input": str(HCP_INPUT),
        "input_sha256": bold_sha256,
        "bold_shape": [N_TIME, N_ROI],
        "tr_seconds": TR_SECONDS,
        "microtime_dt_seconds": MICROTIME_DT,
        "microtime_count": MICROTIME_COUNT,
        "basis_shape": [MICROTIME_COUNT, 3],
        "roi_count": N_ROI,
        "timepoints": N_TIME,
        "event_threshold_z": EVENT_THRESHOLD_Z,
        "minimum_event_separation": MIN_EVENT_SEPARATION,
        "lag_min_microtime": LAG_MIN,
        "lag_max_microtime": LAG_MAX,
        "ridge_alpha": RIDGE_ALPHA,
        "wiener_alpha": WIENER_ALPHA,
        "total_events": int(total_events),
        "mean_events_per_roi": float(total_events / N_ROI),
        "lag_distribution": {
            str(int(value)): int(np.sum(lags == value))
            for value in np.unique(lags)
        },
    }

    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2)


def main() -> None:
    print("=" * 80)
    print("INDEPENDENT HRF RECONSTRUCTION")
    print("=" * 80)
    print()
    print("Python:")
    print(sys.version)
    print()
    print("Platform:")
    print(platform.platform())
    print()
    print("Script:")
    print(SCRIPT_PATH)
    print()
    print("Independent output root:")
    print(INDEPENDENT_ROOT)
    print()
    print("Original HCP input:")
    print(HCP_INPUT)
    print()
    print("Independence guard:")
    print("This reconstruction reads only the original HCP input.")
    print("No external implementation is imported.")
    print("No previously generated reconstruction outputs are loaded.")
    print()

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    bold = load_hcp_cifti(HCP_INPUT)

    print("BOLD shape:")
    print(bold.shape)
    print("NaN count:")
    print(int(np.isnan(bold).sum()))
    print("Inf count:")
    print(int(np.isinf(bold).sum()))
    print()

    microtime = np.arange(
        MICROTIME_COUNT,
        dtype=np.float64,
    ) * MICROTIME_DT

    basis = canonical_basis(microtime)

    finite_check("Microtime", microtime)
    finite_check("Basis", basis)

    print("Microtime vector:")
    print(microtime.shape)
    print("Basis shape:")
    print(basis.shape)
    print()

    normalized_bold = normalize_columns(bold)

    all_beta = np.zeros((5, N_ROI), dtype=np.float64)
    all_hrf = np.zeros(
        (MICROTIME_COUNT, N_ROI),
        dtype=np.float64,
    )
    all_lags = np.zeros(N_ROI, dtype=np.int64)
    all_event_counts = np.zeros(N_ROI, dtype=np.int64)

    event_matrix = np.zeros(
        (N_TIME, N_ROI),
        dtype=np.float64,
    )

    representative_indices = np.array(
        [0, 49, 99, 149, 199, 299],
        dtype=np.int64,
    )

    wiener = np.zeros(
        (N_TIME, representative_indices.size),
        dtype=np.float64,
    )

    for roi in range(N_ROI):
        signal = normalized_bold[:, roi]

        events = detect_events(signal)
        events_unshifted = event_vector(events, N_TIME)

        lag = select_lag(
            signal,
            events,
            basis,
        )

        beta3, waveform = reconstruct_hrf(
            signal,
            events,
            basis,
            lag,
        )

        beta5 = np.zeros(5, dtype=np.float64)
        beta5[:3] = beta3

        all_beta[:, roi] = beta5
        all_hrf[:, roi] = waveform
        all_lags[roi] = lag
        all_event_counts[roi] = events.size
        event_matrix[:, roi] = events_unshifted

        if roi in representative_indices:
            column = int(
                np.flatnonzero(
                    representative_indices == roi
                )[0]
            )

            wiener[:, column] = regularized_wiener_deconvolution(
                signal,
                events_unshifted,
                WIENER_ALPHA,
            )

        if roi == 0 or (roi + 1) % 25 == 0:
            print(
                f"ROI {roi + 1:3d}/{N_ROI}: "
                f"events={events.size:3d}, "
                f"lag={lag:2d}, "
                f"lag_seconds={lag * MICROTIME_DT:5.2f}"
            )

    finite_check("Independent beta", all_beta)
    finite_check("Independent HRF", all_hrf)
    finite_check("Independent lags", all_lags)
    finite_check("Independent event matrix", event_matrix)
    finite_check("Independent Wiener", wiener)

    print()
    print("Canonical basis:")
    print(basis.shape)
    print("Independent beta:")
    print(all_beta.shape)
    print("Independent HRF:")
    print(all_hrf.shape)
    print("Independent lags:")
    print(all_lags.shape)
    print("Independent event vectors:")
    print(all_event_counts.shape)
    print("Independent Wiener:")
    print(wiener.shape)
    print()

    total_events = int(np.sum(all_event_counts))

    print("Total events:")
    print(total_events)
    print("Mean events per ROI:")
    print(float(np.mean(all_event_counts)))
    print()

    print("Lag distribution:")

    for lag in range(LAG_MIN, LAG_MAX + 1):
        count = int(np.sum(all_lags == lag))

        if count:
            print(
                f"lag {lag:2d} "
                f"({lag * MICROTIME_DT:5.2f} s): "
                f"{count:3d} ROIs"
            )

    print()

    save_array(
        OUTPUT_DIR / "canonical_basis.npy",
        basis,
    )

    save_array(
        OUTPUT_DIR / "independent_beta.npy",
        all_beta,
    )

    save_array(
        OUTPUT_DIR / "independent_hrf.npy",
        all_hrf,
    )

    save_array(
        OUTPUT_DIR / "independent_lags_microtime.npy",
        all_lags,
    )

    save_array(
        OUTPUT_DIR / "independent_lags_seconds.npy",
        all_lags.astype(np.float64) * MICROTIME_DT,
    )

    save_array(
        OUTPUT_DIR / "independent_event_counts.npy",
        all_event_counts,
    )

    save_array(
        OUTPUT_DIR / "independent_event_vectors.npy",
        event_matrix,
    )

    save_array(
        OUTPUT_DIR / "independent_wiener_representative.npy",
        wiener,
    )

    input_hash = sha256_file(HCP_INPUT)

    save_metadata(
        OUTPUT_DIR / "independent_metadata.json",
        input_hash,
        total_events,
        all_lags,
    )

    print("Output directory:")
    print(OUTPUT_DIR)
    print()
    print("This directory contains only independently generated reconstruction outputs.")
    print()
    print("=" * 80)
    print("INDEPENDENT RECONSTRUCTION COMPLETE")
    print("=" * 80)


if __name__ == "__main__":
    main()

