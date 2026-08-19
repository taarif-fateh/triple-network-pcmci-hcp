
"""
rsHRF + Schaefer-300 HCP REST pipeline
======================================

INPUT
-----
Four HCP CIFTI-2 Schaefer-300 ptseries files:

    REST1_LR
    REST1_RL
    REST2_LR
    REST2_RL

Expected each:
    1200 time points x 300 ROIs

ANALYSIS
--------
TR = 0.72 s (explicitly forced by user)

rsHRF:
    estimation       = canon2dd
    T                = 3
    T0               = 1
    TD_DD            = 2
    AR_lag           = 1
    threshold        = 1
    localK           = 1
    HRF length       = 24 s
    onset search     = 4-8 s
    Wiener            = rsHRF_iterative_wiener_deconv

PIPELINE
--------
ptseries.nii
    |
    v
1200 x 300 BOLD
    |
    +--> input QC
    |
    v
rsHRF compute_hrf()
    |
    v
canon2dd coefficients + estimated onset lag
    |
    v
reconstruct effective HRF
    |
    v
installed rsHRF iterative Wiener deconvolution
    |
    v
1200 x 300 deconvolved data
    |
    +--> run QC
    |
    v
REST1 = REST1_LR + REST1_RL       2400 x 300
REST2 = REST2_LR + REST2_RL       2400 x 300
    |
    v
REST1 + REST2                     4800 x 300
    |
    v
PCMCI-ready matrix

OUTPUT
------
E:\HCP\<SUBJECT_ID>\<SUBJECT_ID>_Rest3TRecommended\rsHRF_Schaefer300_TR072\

    bold/
    hrf/
    deconvolved/
    qc/
    combined/
    metadata/

IMPORTANT
---------
This script uses the installed rsHRF source/API you supplied.

In particular:

    compute_hrf(bold, para, temporal_mask, p_jobs)

and:

    rsHRF_iterative_wiener_deconv(
        y, h, TR=None, MaxIter=None, Tol=1e-4,
        Mode="rest", Smooth=None, LowPass=None,
        Iterations=None
    )

No generic scipy/numpy deconvolution is substituted.
"""


# ============================================================
# IMPORTS
# ============================================================

from pathlib import Path
import inspect
import json
import platform
import sys
import traceback

import numpy as np
import pandas as pd
import nibabel as nib

from joblib import Parallel, delayed


# ============================================================
# CONFIGURATION
# ============================================================

TR = 0.72

T = 3
T0 = 1
TD_DD = 2
AR_LAG = 1

THR = 1
LOCAL_K = 1

HRF_LEN = 24

MIN_ONSET_SEARCH = 4
MAX_ONSET_SEARCH = 8

TEMPORAL_MASK = []

ORDER = 3

# HRF estimation parallelism.
# -1 = all available CPU cores.
HRF_N_JOBS = -1

# Wiener parallelism.
# -1 = all available CPU cores.
WIENER_N_JOBS = -1

# Installed Wiener parameters.
WIENER_MAX_ITER = 50
WIENER_TOL = 1e-4
WIENER_MODE = "rest"

# Leave these as None so the installed rsHRF implementation
# selects its own rest-mode recommendations.
WIENER_SMOOTH = None
WIENER_LOWPASS = None

EXPECTED_N = 1200
EXPECTED_ROI = 300


# ============================================================
# SUBJECT CONFIGURATION
# ============================================================
#
# This is the ONLY block that should change between subjects.
# Everything below derives from SUBJECT_ID and HCP_ROOT.
#
# Can be overridden from the command line, e.g.:
#     py run_rshrf_pipeline.py 100307
#     py run_rshrf_pipeline.py 100307 E:\HCP
#
# If no arguments are given, defaults to the validated subject
# (100307) so the script reproduces the original run unchanged.

SUBJECT_ID = sys.argv[1] if len(sys.argv) > 1 else "100307"
HCP_ROOT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(r"E:\HCP")

SUBJECT_RESULTS = (
    HCP_ROOT
    / SUBJECT_ID
    / f"{SUBJECT_ID}_Rest3TRecommended"
    / SUBJECT_ID
    / "MNINonLinear"
    / "Results"
)


# ============================================================
# EXACT INPUT FILES
# ============================================================

INPUTS = {
    "REST1_LR": SUBJECT_RESULTS
    / "rfMRI_REST1_LR"
    / "REST1_LR_Schaefer300.ptseries.nii",

    "REST1_RL": SUBJECT_RESULTS
    / "rfMRI_REST1_RL"
    / "REST1_RL_Schaefer300.ptseries.nii",

    "REST2_LR": SUBJECT_RESULTS
    / "rfMRI_REST2_LR"
    / "REST2_LR_Schaefer300.ptseries.nii",

    "REST2_RL": SUBJECT_RESULTS
    / "rfMRI_REST2_RL"
    / "REST2_RL_Schaefer300.ptseries.nii",
}


# ============================================================
# OUTPUT DIRECTORY
# ============================================================

OUT = (
    HCP_ROOT
    / SUBJECT_ID
    / f"{SUBJECT_ID}_Rest3TRecommended"
    / "rsHRF_Schaefer300_TR072"
)


for subdir in [
    "bold",
    "deconvolved",
    "hrf",
    "qc",
    "combined",
    "metadata",
]:
    (OUT / subdir).mkdir(parents=True, exist_ok=True)


# ============================================================
# IMPORT rsHRF
# ============================================================

import rsHRF

from rsHRF.utils.hrf_estimation import compute_hrf
from rsHRF.utils.default_parameters import default_parameters

from rsHRF.canon.canon_hrf2dd import (
    wgr_spm_get_canonhrf,
)

from rsHRF.iterative_wiener_deconv import (
    rsHRF_iterative_wiener_deconv,
)


# ============================================================
# VERSION INFORMATION
# ============================================================

def package_version(package):
    return getattr(package, "__version__", "unknown")


print("=" * 78)
print("rsHRF + SCHAEFER-300 HCP REST PIPELINE")
print("=" * 78)

print("Subject ID:", SUBJECT_ID)
print("HCP root:", HCP_ROOT)
print("Python:", sys.version)
print("Platform:", platform.platform())
print("rsHRF:", package_version(rsHRF))
print("numpy:", np.__version__)
print("pandas:", pd.__version__)
print("nibabel:", nib.__version__)

print()
print("Installed compute_hrf:")
print(inspect.signature(compute_hrf))

print()
print("Installed Wiener:")
print(inspect.signature(rsHRF_iterative_wiener_deconv))


# ============================================================
# ANALYSIS PARAMETERS
# ============================================================

DT = TR / T

LAGS = np.arange(
    np.trunc(MIN_ONSET_SEARCH / DT),
    np.trunc(MAX_ONSET_SEARCH / DT) + 1,
    dtype=int,
)

LAG_SECONDS = LAGS * DT


print()
print("=" * 78)
print("ANALYSIS PARAMETERS")
print("=" * 78)

print("TR:", TR)
print("T:", T)
print("T0:", T0)
print("dt:", DT)
print("TD_DD:", TD_DD)
print("AR_lag:", AR_LAG)
print("threshold:", THR)
print("localK:", LOCAL_K)
print("HRF length:", HRF_LEN)
print("onset search:", MIN_ONSET_SEARCH, "-", MAX_ONSET_SEARCH, "seconds")

print()
print("Candidate microtime lags:")
print(LAGS)

print()
print("Candidate lag seconds:")
print(LAG_SECONDS)


# ============================================================
# PARAMETER DICTIONARY
# ============================================================

PARA = dict(default_parameters)

PARA.update(
    {
        "estimation": "canon2dd",
        "passband": [0.01, 0.08],
        "passband_deconvolve": [
            0.0,
            np.finfo(float).max,
        ],
        "TR": TR,
        "T": T,
        "T0": T0,
        "TD_DD": TD_DD,
        "AR_lag": AR_LAG,
        "thr": THR,
        "order": ORDER,
        "len": HRF_LEN,
        "temporal_mask": TEMPORAL_MASK,
        "min_onset_search": MIN_ONSET_SEARCH,
        "max_onset_search": MAX_ONSET_SEARCH,
        "localK": LOCAL_K,
        "wiener": True,
        "dt": DT,
        "lag": LAGS,
    }
)


# ============================================================
# SAVE COMPLETE PARAMETER RECORD
# ============================================================

metadata = {
    "pipeline": "rsHRF + Schaefer-300 HCP REST",

    "subject_id": SUBJECT_ID,
    "hcp_root": str(HCP_ROOT),

    "analysis_TR": TR,
    "T": T,
    "T0": T0,
    "dt": DT,

    "estimation": PARA["estimation"],
    "passband": PARA["passband"],
    "passband_deconvolve": PARA["passband_deconvolve"],

    "TD_DD": TD_DD,
    "AR_lag": AR_LAG,
    "thr": THR,
    "localK": LOCAL_K,

    "HRF_len": HRF_LEN,

    "min_onset_search": MIN_ONSET_SEARCH,
    "max_onset_search": MAX_ONSET_SEARCH,

    "candidate_lags_microtime": LAGS.tolist(),
    "candidate_lags_seconds": LAG_SECONDS.tolist(),

    "expected_shape": [
        EXPECTED_N,
        EXPECTED_ROI,
    ],

    "HRF_n_jobs": HRF_N_JOBS,
    "Wiener_n_jobs": WIENER_N_JOBS,

    "Wiener_MaxIter": WIENER_MAX_ITER,
    "Wiener_Tol": WIENER_TOL,
    "Wiener_Mode": WIENER_MODE,
    "Wiener_Smooth": WIENER_SMOOTH,
    "Wiener_LowPass": WIENER_LOWPASS,

    "rsHRF_version": package_version(rsHRF),
    "python_version": sys.version,
    "platform": platform.platform(),

    "inputs": {
        name: str(path)
        for name, path in INPUTS.items()
    },
}


with open(
    OUT / "metadata" / "pipeline_parameters.json",
    "w",
    encoding="utf-8",
) as f:
    json.dump(
        metadata,
        f,
        indent=2,
    )


# ============================================================
# CIFTI LOADING
# ============================================================

def load_ptseries(path):
    """
    Load CIFTI-2 ptseries.

    Accept:
        1200 x 300
    or:
        300 x 1200

    Return:
        img
        bold = 1200 x 300
    """

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(
            f"Input file does not exist:\n{path}"
        )

    img = nib.load(str(path))

    data = np.asarray(
        img.get_fdata(
            dtype=np.float64
        )
    )

    print()
    print("-" * 78)
    print("INPUT:", path)
    print("Original CIFTI data shape:", data.shape)

    if data.ndim != 2:
        raise ValueError(
            f"{path}\n"
            f"Expected 2-D CIFTI data, got {data.shape}"
        )

    if data.shape == (
        EXPECTED_N,
        EXPECTED_ROI,
    ):
        bold = data

    elif data.shape == (
        EXPECTED_ROI,
        EXPECTED_N,
    ):
        bold = data.T

    else:
        raise ValueError(
            f"{path}\n"
            f"Expected {EXPECTED_N}x{EXPECTED_ROI} "
            f"or {EXPECTED_ROI}x{EXPECTED_N}, "
            f"got {data.shape}"
        )

    if not np.all(np.isfinite(bold)):
        print(
            "WARNING: non-finite values detected."
        )

    print(
        "Standardized shape:",
        bold.shape,
    )

    return img, bold


# ============================================================
# BASIC QC
# ============================================================

def qc_matrix(name, x):

    finite = np.isfinite(x)

    roi_std = np.nanstd(
        x,
        axis=0,
    )

    roi_mean = np.nanmean(
        x,
        axis=0,
    )

    return {
        "run": name,
        "n_time": x.shape[0],
        "n_roi": x.shape[1],

        "finite_fraction": float(
            finite.mean()
        ),

        "nan_count": int(
            np.isnan(x).sum()
        ),

        "inf_count": int(
            np.isinf(x).sum()
        ),

        "global_mean": float(
            np.nanmean(x)
        ),

        "global_std": float(
            np.nanstd(x)
        ),

        "global_min": float(
            np.nanmin(x)
        ),

        "global_max": float(
            np.nanmax(x)
        ),

        "zero_variance_rois": int(
            np.sum(roi_std == 0)
        ),

        "mean_abs_roi_mean": float(
            np.mean(
                np.abs(roi_mean)
            )
        ),

        "mean_roi_std": float(
            np.mean(roi_std)
        ),
    }


# ============================================================
# LOAD ALL FOUR RUNS
# ============================================================

bold_runs = {}
images = {}

input_qc = []


print()
print("=" * 78)
print("LOADING FOUR CIFTI INPUTS")
print("=" * 78)


for name, path in INPUTS.items():

    img, bold = load_ptseries(path)

    images[name] = img
    bold_runs[name] = bold

    np.save(
        OUT
        / "bold"
        / f"{name}_1200x300.npy",
        bold,
    )

    input_qc.append(
        qc_matrix(
            name,
            bold,
        )
    )


pd.DataFrame(
    input_qc
).to_csv(
    OUT / "qc" / "input_qc.csv",
    index=False,
)


# ============================================================
# CANONICAL HRF BASIS
# ============================================================

"""
The installed rsHRF canon2dd code does:

    bf = spm.spm_hrf(dt, p, fMRI_T)

with:

    p = [6, 16, 1, 1, 6, 0, HRF_len]

and, because TD_DD=2, produces:

    column 0 = canonical HRF
    column 1 = temporal derivative
    column 2 = dispersion derivative

The rsHRF estimate returns coefficients for those three
basis functions, plus:

    coefficient 3 = GLM intercept
    coefficient 4 = selected microtime lag

The effective HRF used for deconvolution therefore needs
to be reconstructed from columns 0:3 and shifted by the
estimated microtime lag.
"""


BF = wgr_spm_get_canonhrf(
    PARA
)

print()
print("=" * 78)
print("CANONICAL BASIS")
print("=" * 78)

print("Basis shape:", BF.shape)

if BF.ndim != 2 or BF.shape[1] != 3:
    raise RuntimeError(
        "Expected canon2dd basis with 3 columns "
        "(canonical + temporal derivative + dispersion derivative). "
        f"Got {BF.shape}"
    )


# ============================================================
# HRF RECONSTRUCTION
# ============================================================

def reconstruct_effective_hrf(
    beta,
    bf,
    T,
    T0,
):
    """
    Reconstruct the effective HRF for one ROI.

    beta:
        [canonical coefficient,
         temporal derivative coefficient,
         dispersion derivative coefficient,
         intercept,
         lag_microtime]

    bf:
        microtime canonical basis.

    The lag is applied in microtime units before
    resampling to acquisition time.

    Return:
        HRF sampled at TR resolution.
    """

    beta = np.asarray(
        beta,
        dtype=float,
    ).ravel()

    if beta.size < 5:
        raise ValueError(
            f"Expected at least 5 beta values, got {beta.size}"
        )

    h_micro = (
        bf[:, 0] * beta[0]
        + bf[:, 1] * beta[1]
        + bf[:, 2] * beta[2]
    )

    lag_micro = int(
        np.rint(beta[4])
    )

    if lag_micro < 0:
        raise ValueError(
            f"Unexpected negative HRF lag: {lag_micro}"
        )

    if lag_micro > 0:

        h_shifted = np.concatenate(
            [
                np.zeros(
                    lag_micro,
                    dtype=float,
                ),
                h_micro,
            ]
        )

    else:
        h_shifted = h_micro

    # Acquisition-time samples corresponding to:
    #
    #   (scan_index * T) + (T0 - 1)
    #
    # exactly matching rsHRF's wgr_onset_design().
    acquisition_indices = (
        np.arange(
            0,
            int(np.ceil(len(h_shifted) / T)),
        )
        * T
        + (T0 - 1)
    )

    acquisition_indices = acquisition_indices[
        acquisition_indices < len(h_shifted)
    ]

    h = h_shifted[
        acquisition_indices
    ]

    return h


# ============================================================
# HRF ESTIMATION
# ============================================================

def estimate_one_run(
    bold,
    run_name,
):

    print()
    print("=" * 78)
    print("HRF ESTIMATION:", run_name)
    print("=" * 78)

    print(
        "Input:",
        bold.shape,
    )

    # IMPORTANT:
    #
    # Your installed source is:
    #
    # compute_hrf(
    #     bold_sig,
    #     para,
    #     temporal_mask,
    #     p_jobs,
    #     bf=None
    # )
    #
    # Therefore the old:
    #
    #     compute_hrf(bold, PARA)
    #
    # was incorrect.

    beta_hrf, event_bold = compute_hrf(
        bold,
        PARA,
        TEMPORAL_MASK,
        HRF_N_JOBS,
        BF,
    )

    beta_hrf = np.asarray(
        beta_hrf,
        dtype=float,
    )

    if beta_hrf.shape != (
        5,
        EXPECTED_ROI,
    ):
        raise RuntimeError(
            f"Unexpected rsHRF beta shape for {run_name}: "
            f"{beta_hrf.shape}. "
            f"Expected (5, {EXPECTED_ROI})."
        )

    return (
        beta_hrf,
        event_bold,
    )


# ============================================================
# RUN HRF ESTIMATION
# ============================================================

hrf_results = {}

for name in INPUTS:

    beta_hrf, event_bold = estimate_one_run(
        bold_runs[name],
        name,
    )

    hrf_results[name] = {
        "beta": beta_hrf,
        "events": event_bold,
    }

    # Save raw rsHRF coefficient output.
    np.save(
        OUT
        / "hrf"
        / f"{name}_canon2dd_beta_5x300.npy",
        beta_hrf,
    )

    # Save event vectors.
    #
    # event_bold is object-array because each ROI can have
    # its own event vector.
    np.save(
        OUT
        / "hrf"
        / f"{name}_event_bold.npy",
        np.asarray(
            event_bold,
            dtype=object,
        ),
        allow_pickle=True,
    )


# ============================================================
# RECONSTRUCT EFFECTIVE HRFs
# ============================================================

"""
Save:

    HRF microtime basis coefficients
    selected lag
    lag seconds
    reconstructed HRF sampled at TR

The reconstructed HRF matrix is:

    n_hrf_samples x 300

The HRF is different for every ROI.
"""


hrf_waveforms = {}
hrf_summary_rows = []


for name in INPUTS:

    beta = hrf_results[name]["beta"]

    reconstructed = []

    for roi in range(
        EXPECTED_ROI
    ):

        beta_roi = beta[:, roi]

        h = reconstruct_effective_hrf(
            beta_roi,
            BF,
            T,
            T0,
        )

        reconstructed.append(h)

        hrf_summary_rows.append(
            {
                "run": name,
                "roi": roi + 1,
                "canonical_beta": beta_roi[0],
                "temporal_derivative_beta": beta_roi[1],
                "dispersion_derivative_beta": beta_roi[2],
                "intercept": beta_roi[3],
                "lag_microtime": beta_roi[4],
                "lag_seconds": beta_roi[4] * DT,
                "hrf_max": float(
                    np.nanmax(h)
                ),
                "hrf_min": float(
                    np.nanmin(h)
                ),
                "hrf_peak_abs": float(
                    np.nanmax(
                        np.abs(h)
                    )
                ),
            }
        )

    # HRFs can all have the same sampled length because BF
    # and the maximum lag are bounded by the configured model.
    max_len = max(
        len(h)
        for h in reconstructed
    )

    hrf_matrix = np.zeros(
        (
            max_len,
            EXPECTED_ROI,
        ),
        dtype=float,
    )

    for roi, h in enumerate(
        reconstructed
    ):
        hrf_matrix[
            : len(h),
            roi
        ] = h

    hrf_waveforms[name] = hrf_matrix

    np.save(
        OUT
        / "hrf"
        / f"{name}_effective_hrf.npy",
        hrf_matrix,
    )


pd.DataFrame(
    hrf_summary_rows
).to_csv(
    OUT
    / "hrf"
    / "hrf_parameters.csv",
    index=False,
)


# ============================================================
# WIENER DECONVOLUTION
# ============================================================

def deconvolve_roi(
    y,
    h,
    roi_index,
):

    y = np.asarray(
        y,
        dtype=float,
    ).ravel()

    h = np.asarray(
        h,
        dtype=float,
    ).ravel()

    if y.size != EXPECTED_N:
        raise ValueError(
            f"ROI {roi_index + 1}: "
            f"expected {EXPECTED_N} BOLD points, "
            f"got {y.size}"
        )

    if h.size == 0:
        raise ValueError(
            f"ROI {roi_index + 1}: empty HRF"
        )

    if not np.all(
        np.isfinite(y)
    ):
        raise ValueError(
            f"ROI {roi_index + 1}: "
            "BOLD contains NaN/Inf."
        )

    if not np.all(
        np.isfinite(h)
    ):
        raise ValueError(
            f"ROI {roi_index + 1}: "
            "HRF contains NaN/Inf."
        )

    return rsHRF_iterative_wiener_deconv(
        y,
        h,
        TR=TR,
        MaxIter=WIENER_MAX_ITER,
        Tol=WIENER_TOL,
        Mode=WIENER_MODE,
        Smooth=WIENER_SMOOTH,
        LowPass=WIENER_LOWPASS,
    )


def deconvolve_run(
    bold,
    hrf_matrix,
    run_name,
):

    print()
    print("=" * 78)
    print("WIENER DECONVOLUTION:", run_name)
    print("=" * 78)

    print(
        "BOLD shape:",
        bold.shape,
    )

    print(
        "HRF shape:",
        hrf_matrix.shape,
    )

    if hrf_matrix.shape[1] != EXPECTED_ROI:
        raise RuntimeError(
            "HRF ROI dimension does not match BOLD."
        )

    # The installed Wiener routine is scalar/vector based,
    # so each ROI is deconvolved independently.
    #
    # Parallelization is outside the installed Wiener function;
    # the deconvolution itself is still exactly the installed
    # rsHRF implementation.

    results = Parallel(
        n_jobs=WIENER_N_JOBS
    )(
        delayed(deconvolve_roi)(
            bold[:, roi],
            hrf_matrix[:, roi],
            roi,
        )
        for roi in range(
            EXPECTED_ROI
        )
    )

    deconv = np.column_stack(
        results
    )

    if deconv.shape != (
        EXPECTED_N,
        EXPECTED_ROI,
    ):
        raise RuntimeError(
            f"Unexpected deconvolved shape: "
            f"{deconv.shape}"
        )

    return deconv


# ============================================================
# RUN WIENER
# ============================================================

deconvolved_runs = {}

deconv_qc_rows = []


for name in INPUTS:

    deconv = deconvolve_run(
        bold_runs[name],
        hrf_waveforms[name],
        name,
    )

    deconvolved_runs[name] = deconv

    np.save(
        OUT
        / "deconvolved"
        / f"{name}_Wiener_1200x300.npy",
        deconv,
    )

    deconv_qc_rows.append(
        qc_matrix(
            name,
            deconv,
        )
    )


pd.DataFrame(
    deconv_qc_rows
).to_csv(
    OUT
    / "qc"
    / "deconvolved_qc.csv",
    index=False,
)


# ============================================================
# COMBINE REST1
# ============================================================

rest1 = np.vstack(
    [
        deconvolved_runs[
            "REST1_LR"
        ],
        deconvolved_runs[
            "REST1_RL"
        ],
    ]
)


# ============================================================
# COMBINE REST2
# ============================================================

rest2 = np.vstack(
    [
        deconvolved_runs[
            "REST2_LR"
        ],
        deconvolved_runs[
            "REST2_RL"
        ],
    ]
)


# ============================================================
# COMBINE REST1 + REST2
# ============================================================

combined = np.vstack(
    [
        rest1,
        rest2,
    ]
)


# ============================================================
# SHAPE ASSERTIONS
# ============================================================

assert rest1.shape == (
    2400,
    300,
)

assert rest2.shape == (
    2400,
    300,
)

assert combined.shape == (
    4800,
    300,
)


# ============================================================
# SAVE COMBINED MATRICES
# ============================================================

np.save(
    OUT
    / "combined"
    / "REST1_deconvolved_2400x300.npy",
    rest1,
)

np.save(
    OUT
    / "combined"
    / "REST2_deconvolved_2400x300.npy",
    rest2,
)

np.save(
    OUT
    / "combined"
    / "REST1_REST2_deconvolved_4800x300.npy",
    combined,
)


# ============================================================
# PCMCI DATASET
# ============================================================

roi_names = [
    f"Schaefer300_{i + 1:03d}"
    for i in range(
        EXPECTED_ROI
    )
]


pcmci_df = pd.DataFrame(
    combined,
    columns=roi_names,
)


pcmci_csv = (
    OUT
    / "combined"
    / "REST1_REST2_PCMCI_deconvolved_4800x300.csv"
)


pcmci_npy = (
    OUT
    / "combined"
    / "REST1_REST2_PCMCI_deconvolved_4800x300.npy"
)


pcmci_df.to_csv(
    pcmci_csv,
    index=False,
)


np.save(
    pcmci_npy,
    combined,
)


# ============================================================
# FINAL QC
# ============================================================

final_qc = pd.DataFrame(
    [
        qc_matrix(
            "REST1_deconvolved",
            rest1,
        ),
        qc_matrix(
            "REST2_deconvolved",
            rest2,
        ),
        qc_matrix(
            "REST1_REST2_deconvolved",
            combined,
        ),
    ]
)


final_qc.to_csv(
    OUT
    / "qc"
    / "combined_deconvolved_qc.csv",
    index=False,
)


# ============================================================
# FINAL VALIDATION
# ============================================================

print()
print("=" * 78)
print("FINAL VALIDATION")
print("=" * 78)

for name in INPUTS:

    print(
        f"{name:12s} "
        f"BOLD={bold_runs[name].shape} "
        f"DECONV={deconvolved_runs[name].shape}"
    )


print()
print("REST1:", rest1.shape)
print("REST2:", rest2.shape)
print("Combined:", combined.shape)

print()
print("NaN count in combined:",
      int(np.isnan(combined).sum()))

print("Inf count in combined:",
      int(np.isinf(combined).sum()))

print()
print("Output directory:")
print(OUT)

print()
print("PCMCI CSV:")
print(pcmci_csv)

print()
print("PCMCI NPY:")
print(pcmci_npy)


# ============================================================
# FINAL METADATA
# ============================================================

metadata["outputs"] = {
    "pcmci_csv": str(
        pcmci_csv
    ),
    "pcmci_npy": str(
        pcmci_npy
    ),

    "REST1_shape": list(
        rest1.shape
    ),

    "REST2_shape": list(
        rest2.shape
    ),

    "combined_shape": list(
        combined.shape
    ),
}


with open(
    OUT
    / "metadata"
    / "pipeline_parameters.json",
    "w",
    encoding="utf-8",
) as f:

    json.dump(
        metadata,
        f,
        indent=2,
    )


# ============================================================
# DONE
# ============================================================

print()
print("=" * 78)
print("PIPELINE COMPLETE")
print("=" * 78)

print()
print(
    "The PCMCI input is the "
    "rsHRF-Wiener-deconvolved "
    "4800 x 300 matrix."
)

print()
print("Finished.")

