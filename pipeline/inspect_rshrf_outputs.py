"""
inspect_rshrf_outputs.py

Inspect the ACTUAL installed rsHRF outputs at the correct level.

This script:
1. Imports the installed rsHRF package.
2. Reconstructs the canonical 101 x 3 HRF basis.
3. Passes that basis explicitly to the installed compute_hrf().
4. Saves the ACTUAL installed compute_hrf beta output.
5. Saves the ACTUAL event vectors returned by rsHRF.
6. Prints the exact output structure and dimensions.
7. Runs the installed Wiener deconvolution on representative ROIs
   using the actual HRF reconstructed from the installed beta output.
8. Saves everything needed for the later independent-vs-installed
   validation.

IMPORTANT:
- This does NOT use the independent reconstruction.
- This does NOT compare anything yet.
- Its purpose is to capture the genuine installed rsHRF reference.
"""

from pathlib import Path
import sys
import platform
import inspect
import json
import traceback

import numpy as np
import nibabel as nib
import matplotlib.pyplot as plt


# ============================================================
# CONFIGURATION
# ============================================================

TR = 0.72

T = 3
T0 = 1
DT = TR / T

TD_DD = 2
AR_LAG = 1
THR = 1
LOCAL_K = 1

HRF_LEN = 24

MIN_ONSET_SEARCH = 4
MAX_ONSET_SEARCH = 8

ORDER = 3

EXPECTED_N = 1200
EXPECTED_ROI = 300

WIENER_MAX_ITER = 50
WIENER_TOL = 1e-4
WIENER_MODE = "rest"
WIENER_SMOOTH = None
WIENER_LOWPASS = None

N_REPRESENTATIVE_ROIS = 6


# ============================================================
# PATHS
# ============================================================

BASE = Path(
    r"E:\HCP\100307\100307_Rest3TRecommended"
)

INPUT = (
    BASE
    / "100307"
    / "MNINonLinear"
    / "Results"
    / "rfMRI_REST1_LR"
    / "REST1_LR_Schaefer300.ptseries.nii"
)

OUT = (
    BASE
    / "rsHRF_Schaefer300_TR072"
)

INSPECT_OUT = (
    BASE
    / "validate_and_prepare"
    / "actual_installed_rshrf"
)

INSPECT_OUT.mkdir(
    parents=True,
    exist_ok=True,
)


# ============================================================
# IMPORT INSTALLED rsHRF
# ============================================================

print("=" * 80)
print("IMPORTING INSTALLED rsHRF")
print("=" * 80)

import rsHRF

from rsHRF.utils.hrf_estimation import (
    compute_hrf,
)

from rsHRF.iterative_wiener_deconv import (
    rsHRF_iterative_wiener_deconv,
)

from rsHRF.utils.default_parameters import (
    default_parameters,
)


print()
print("rsHRF module:")
print(rsHRF)

print()
print("rsHRF version:")
print(
    getattr(
        rsHRF,
        "__version__",
        "unknown",
    )
)

print()
print("Python:")
print(sys.version)

print()
print("Platform:")
print(platform.platform())

print()
print("NumPy:")
print(np.__version__)

print()
print("NiBabel:")
print(nib.__version__)


# ============================================================
# INSTALLED FUNCTION SIGNATURES
# ============================================================

print()
print("=" * 80)
print("INSTALLED FUNCTION SIGNATURES")
print("=" * 80)

print()
print("compute_hrf:")
print(
    inspect.signature(
        compute_hrf
    )
)

print()
print("installed Wiener:")
print(
    inspect.signature(
        rsHRF_iterative_wiener_deconv
    )
)


# ============================================================
# PARAMETERS
# ============================================================

PARA = dict(
    default_parameters
)

PARA.update({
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
    "temporal_mask": [],
    "min_onset_search": MIN_ONSET_SEARCH,
    "max_onset_search": MAX_ONSET_SEARCH,
    "localK": LOCAL_K,
    "wiener": True,
    "dt": DT,
})


LAGS = np.arange(
    np.trunc(
        MIN_ONSET_SEARCH / DT
    ),
    np.trunc(
        MAX_ONSET_SEARCH / DT
    ) + 1,
    dtype=int,
)

PARA["lag"] = LAGS


print()
print("=" * 80)
print("PARAMETERS")
print("=" * 80)

print()
print("TR:", TR)
print("T:", T)
print("T0:", T0)
print("dt:", DT)
print("TD_DD:", TD_DD)
print("AR_lag:", AR_LAG)
print("threshold:", THR)
print("localK:", LOCAL_K)
print("HRF length:", HRF_LEN)

print()
print("Candidate microtime lags:")
print(LAGS)

print()
print("Candidate lag seconds:")
print(LAGS * DT)


# ============================================================
# RECONSTRUCT THE CANONICAL BASIS
# ============================================================

def reconstructed_canon_hrf(xBF):
    """
    Reproduce the canonical HRF basis used by the installed
    rsHRF canon2dd path.

    Expected:
        (101, 3)

    Columns:
        0 = canonical HRF
        1 = time derivative
        2 = dispersion derivative
    """

    from rsHRF.spm_dep import spm

    dt = xBF["dt"]
    fMRI_T = xBF["T"]

    p = np.array(
        [6, 16, 1, 1, 6, 0, 32],
        dtype=float,
    )

    p[len(p) - 1] = xBF["len"]

    bf = spm.spm_hrf(
        dt,
        p,
        fMRI_T,
    )

    bf = bf[:, np.newaxis]

    if xBF["TD_DD"]:

        dp = 1

        p[5] = p[5] + dp

        D = (
            bf[:, 0]
            - spm.spm_hrf(
                dt,
                p,
                fMRI_T,
            )
        ) / dp

        D = D[:, np.newaxis]

        bf = np.append(
            bf,
            D,
            axis=1,
        )

        p[5] = p[5] - dp

        if xBF["TD_DD"] == 2:

            dp = 0.01

            p[2] = p[2] + dp

            D = (
                bf[:, 0]
                - spm.spm_hrf(
                    dt,
                    p,
                    fMRI_T,
                )
            ) / dp

            D = D[:, np.newaxis]

            bf = np.append(
                bf,
                D,
                axis=1,
            )

    return bf


print()
print("=" * 80)
print("BUILDING CANONICAL HRF BASIS")
print("=" * 80)

BF = reconstructed_canon_hrf(
    PARA
)

print()
print("Basis shape:")
print(BF.shape)

if BF.shape != (101, 3):
    raise RuntimeError(
        "Unexpected canonical basis shape: "
        f"{BF.shape}; expected (101, 3)"
    )

np.save(
    INSPECT_OUT / "canonical_hrf_basis_101x3.npy",
    BF,
)

print()
print(
    "Saved:",
    INSPECT_OUT
    / "canonical_hrf_basis_101x3.npy",
)


# ============================================================
# LOAD CIFTI
# ============================================================

print()
print("=" * 80)
print("LOADING HCP CIFTI")
print("=" * 80)

print()
print("Input:")
print(INPUT)

if not INPUT.exists():
    raise FileNotFoundError(
        f"Input file does not exist:\n{INPUT}"
    )

img = nib.load(
    str(INPUT)
)

bold = np.asarray(
    img.get_fdata(
        dtype=np.float64
    )
)

print()
print("Original CIFTI shape:")
print(bold.shape)

if bold.shape == (
    EXPECTED_ROI,
    EXPECTED_N,
):
    bold = bold.T

elif bold.shape != (
    EXPECTED_N,
    EXPECTED_ROI,
):
    raise ValueError(
        "Unexpected CIFTI shape: "
        f"{bold.shape}"
    )

print()
print("Standardized shape:")
print(bold.shape)

print()
print("NaN count:")
print(
    int(
        np.isnan(bold).sum()
    )
)

print()
print("Inf count:")
print(
    int(
        np.isinf(bold).sum()
    )
)


# ============================================================
# RUN THE ACTUAL INSTALLED compute_hrf
# ============================================================

print()
print("=" * 80)
print("RUNNING ACTUAL INSTALLED compute_hrf()")
print("=" * 80)

print()
print("IMPORTANT:")
print(
    "Passing explicit canonical basis BF "
    "with shape",
    BF.shape,
)

print()
print("Input:")
print(bold.shape)

print()
print(
    "This is the genuine installed rsHRF "
    "calculation."
)

result = compute_hrf(
    bold,
    PARA,
    PARA["temporal_mask"],
    p_jobs=1,
    bf=BF,
)


# ============================================================
# INSPECT RETURN STRUCTURE
# ============================================================

print()
print("=" * 80)
print("ACTUAL compute_hrf RETURN STRUCTURE")
print("=" * 80)

print()
print("Python type:")
print(type(result))

if not isinstance(
    result,
    (tuple, list),
):
    raise RuntimeError(
        "Unexpected compute_hrf return type: "
        f"{type(result)}"
    )

print()
print("Number of returned objects:")
print(len(result))


beta = np.asarray(
    result[0],
    dtype=np.float64,
)

event_bold = result[1]


print()
print("BETA OUTPUT")
print("-" * 80)

print("Type:")
print(type(beta))

print("Shape:")
print(beta.shape)

print("dtype:")
print(beta.dtype)

print("NaN:")
print(
    int(
        np.isnan(beta).sum()
    )
)

print("Inf:")
print(
    int(
        np.isinf(beta).sum()
    )
)


print()
print("EVENT OUTPUT")
print("-" * 80)

print("Type:")
print(type(event_bold))

print("Shape:")
print(
    np.asarray(
        event_bold,
        dtype=object,
    ).shape
)


# ============================================================
# SAVE ACTUAL INSTALLED OUTPUTS
# ============================================================

print()
print("=" * 80)
print("SAVING ACTUAL INSTALLED OUTPUTS")
print("=" * 80)

beta_path = (
    INSPECT_OUT
    / "installed_compute_hrf_beta.npy"
)

events_path = (
    INSPECT_OUT
    / "installed_compute_hrf_event_bold.npy"
)

np.save(
    beta_path,
    beta,
)

np.save(
    events_path,
    np.asarray(
        event_bold,
        dtype=object,
    ),
    allow_pickle=True,
)

print()
print("Saved beta:")
print(beta_path)

print()
print("Saved event vectors:")
print(events_path)


# ============================================================
# PRINT BETA STRUCTURE
# ============================================================

print()
print("=" * 80)
print("BETA STRUCTURE")
print("=" * 80)

print()
print(
    "beta shape:",
    beta.shape,
)

print()
print(
    "Rows:",
    beta.shape[0],
)

print(
    "ROIs:",
    beta.shape[1],
)

print()
print(
    "First 10 rows of ROI 1:"
)

print(
    beta[:10, 0]
)

print()
print(
    "Last 10 rows of ROI 1:"
)

print(
    beta[-10:, 0]
)


# ============================================================
# EVENT VECTOR INSPECTION
# ============================================================

print()
print("=" * 80)
print("EVENT VECTOR INSPECTION")
print("=" * 80)

event_lengths = []
event_counts = []

for roi in range(
    EXPECTED_ROI
):

    e = np.asarray(
        event_bold[roi]
    ).squeeze()

    event_lengths.append(
        len(e)
    )

    event_counts.append(
        int(
            np.count_nonzero(e)
        )
    )

print()
print(
    "Unique event-vector lengths:"
)
print(
    np.unique(
        event_lengths
    )
)

print()
print(
    "Total detected events:"
)
print(
    int(
        np.sum(
            event_counts
        )
    )
)

print()
print(
    "Mean events per ROI:"
)
print(
    float(
        np.mean(
            event_counts
        )
    )
)

np.save(
    INSPECT_OUT
    / "installed_event_counts_300.npy",
    np.asarray(
        event_counts,
        dtype=np.int64,
    ),
)


# ============================================================
# RECONSTRUCT HRF WAVEFORMS FROM ACTUAL INSTALLED BETA
# ============================================================

print()
print("=" * 80)
print("RECONSTRUCTING HRF WAVEFORMS FROM INSTALLED BETA")
print("=" * 80)


def hrf_waveform_from_installed_beta(
    beta_column,
    bf,
):
    """
    Convert the first three installed beta coefficients
    into the canonical HRF waveform.

    This is deliberately separated from the independent
    reconstruction.
    """

    beta_column = np.asarray(
        beta_column,
        dtype=np.float64,
    ).ravel()

    if beta_column.size < 3:
        raise ValueError(
            "Installed beta column contains "
            "fewer than three coefficients."
        )

    coefficients = (
        beta_column[:3]
    )

    return (
        bf[:, :3]
        @ coefficients
    )


installed_hrfs = np.zeros(
    (
        BF.shape[0],
        EXPECTED_ROI,
    ),
    dtype=np.float64,
)

for roi in range(
    EXPECTED_ROI
):

    installed_hrfs[
        :,
        roi
    ] = hrf_waveform_from_installed_beta(
        beta[:, roi],
        BF,
    )


installed_hrf_path = (
    INSPECT_OUT
    / "installed_hrf_waveforms_101x300.npy"
)

np.save(
    installed_hrf_path,
    installed_hrfs,
)

print()
print(
    "Installed HRF waveform shape:"
)
print(
    installed_hrfs.shape
)

print()
print(
    "Saved:"
)
print(
    installed_hrf_path
)


# ============================================================
# DETERMINE STORED LAG INFORMATION
# ============================================================

print()
print("=" * 80)
print("INSPECTING STORED LAG INFORMATION")
print("=" * 80)

print()
print(
    "Beta row count:",
    beta.shape[0],
)

print()
print(
    "Last beta row, first 20 ROIs:"
)

print(
    beta[-1, :20]
)

print()
print(
    "Unique values in final beta row "
    "(first 300 ROIs):"
)

unique_last = np.unique(
    beta[-1, :]
)

print(
    unique_last
)

lag_candidate_set = set(
    LAGS.tolist()
)

last_row_is_lag = all(
    int(round(x))
    in lag_candidate_set
    for x in beta[-1, :]
    if np.isfinite(x)
)

print()
print(
    "Does final beta row contain "
    "candidate lag values?"
)

print(
    last_row_is_lag
)

if last_row_is_lag:

    installed_lags = (
        beta[-1, :].astype(int)
    )

    np.save(
        INSPECT_OUT
        / "installed_selected_lags_microtime_300.npy",
        installed_lags,
    )

    np.save(
        INSPECT_OUT
        / "installed_selected_lags_seconds_300.npy",
        installed_lags * DT,
    )

    print()
    print(
        "Saved installed selected lags:"
    )

    print(
        INSPECT_OUT
        / "installed_selected_lags_microtime_300.npy"
    )

    print(
        INSPECT_OUT
        / "installed_selected_lags_seconds_300.npy"
    )

else:

    installed_lags = None

    print()
    print(
        "Final beta row does NOT appear to be "
        "the selected lag row."
    )

    print(
        "No lag file was created."
    )


# ============================================================
# INSTALLED WIENER DECONVOLUTION
# ============================================================

print()
print("=" * 80)
print("RUNNING INSTALLED rsHRF WIENER")
print("=" * 80)

print()
print(
    "This is ACTUAL installed "
    "rsHRF_iterative_wiener_deconv."
)

representative_rois = np.array([
    1,
    50,
    100,
    150,
    200,
    300,
])

installed_deconv = np.zeros(
    (
        EXPECTED_N,
        len(representative_rois),
    ),
    dtype=np.float64,
)

deconv_metadata = []


for j, roi_number in enumerate(
    representative_rois
):

    roi = roi_number - 1

    print()
    print(
        f"ROI {roi_number}: "
        "running installed Wiener..."
    )

    y = bold[:, roi]

    h = installed_hrfs[
        :,
        roi,
    ]

    x = (
        rsHRF_iterative_wiener_deconv(
            y,
            h,
            TR=TR,
            MaxIter=WIENER_MAX_ITER,
            Tol=WIENER_TOL,
            Mode=WIENER_MODE,
            Smooth=WIENER_SMOOTH,
            LowPass=WIENER_LOWPASS,
        )
    )

    x = np.asarray(
        x,
        dtype=np.float64,
    ).ravel()

    print(
        "Output shape:",
        x.shape,
    )

    if x.shape != (
        EXPECTED_N,
    ):
        raise RuntimeError(
            f"Unexpected Wiener output "
            f"shape for ROI {roi_number}: "
            f"{x.shape}"
        )

    installed_deconv[
        :,
        j
    ] = x

    deconv_metadata.append({
        "roi": int(roi_number),
        "input_length": int(len(y)),
        "output_length": int(len(x)),
        "nan_count": int(
            np.isnan(x).sum()
        ),
        "inf_count": int(
            np.isinf(x).sum()
        ),
    })


installed_deconv_path = (
    INSPECT_OUT
    / "installed_wiener_representative_ROIs_1200x6.npy"
)

np.save(
    installed_deconv_path,
    installed_deconv,
)

print()
print(
    "Saved installed Wiener outputs:"
)

print(
    installed_deconv_path
)


# ============================================================
# PLOTS OF ACTUAL INSTALLED OUTPUTS
# ============================================================

PLOT_OUT = (
    INSPECT_OUT
    / "plots"
)

PLOT_OUT.mkdir(
    parents=True,
    exist_ok=True,
)


print()
print("=" * 80)
print("PLOTTING ACTUAL INSTALLED OUTPUTS")
print("=" * 80)


# ------------------------------------------------------------
# HRF plots
# ------------------------------------------------------------

time_hrf = (
    np.arange(
        BF.shape[0]
    )
    * DT
)

for roi_number in representative_rois:

    roi = roi_number - 1

    plt.figure(
        figsize=(10, 5)
    )

    plt.plot(
        time_hrf,
        installed_hrfs[:, roi],
        label="Installed rsHRF HRF",
    )

    plt.xlabel(
        "Microtime (seconds)"
    )

    plt.ylabel(
        "HRF amplitude"
    )

    plt.title(
        f"ACTUAL installed rsHRF HRF "
        f"— REST1_LR ROI {roi_number:03d}"
    )

    plt.legend()

    plt.tight_layout()

    plt.savefig(
        PLOT_OUT
        / f"REST1_LR_ROI_{roi_number:03d}_installed_HRF.png",
        dpi=180,
    )

    plt.close()


# ------------------------------------------------------------
# Wiener plots
# ------------------------------------------------------------

time_bold = (
    np.arange(
        EXPECTED_N
    )
    * TR
)

for j, roi_number in enumerate(
    representative_rois
):

    plt.figure(
        figsize=(12, 5)
    )

    plt.plot(
        time_bold,
        installed_deconv[:, j],
        label="Installed rsHRF Wiener",
    )

    plt.xlabel(
        "Time (seconds)"
    )

    plt.ylabel(
        "Deconvolved signal"
    )

    plt.title(
        f"ACTUAL installed rsHRF Wiener "
        f"— REST1_LR ROI {roi_number:03d}"
    )

    plt.legend()

    plt.tight_layout()

    plt.savefig(
        PLOT_OUT
        / f"REST1_LR_ROI_{roi_number:03d}_installed_Wiener.png",
        dpi=180,
    )

    plt.close()


# ============================================================
# SAVE METADATA
# ============================================================

metadata = {
    "input": str(INPUT),

    "output_directory": str(
        INSPECT_OUT
    ),

    "TR": TR,
    "T": T,
    "T0": T0,
    "dt": DT,

    "TD_DD": TD_DD,
    "AR_lag": AR_LAG,
    "threshold": THR,
    "localK": LOCAL_K,

    "HRF_len": HRF_LEN,

    "min_onset_search":
        MIN_ONSET_SEARCH,

    "max_onset_search":
        MAX_ONSET_SEARCH,

    "candidate_lags_microtime":
        LAGS.tolist(),

    "candidate_lags_seconds":
        (
            LAGS * DT
        ).tolist(),

    "canonical_basis_shape":
        list(
            BF.shape
        ),

    "bold_shape":
        list(
            bold.shape
        ),

    "installed_beta_shape":
        list(
            beta.shape
        ),

    "installed_event_shape":
        list(
            np.asarray(
                event_bold,
                dtype=object,
            ).shape
        ),

    "installed_hrf_waveform_shape":
        list(
            installed_hrfs.shape
        ),

    "representative_rois":
        representative_rois.tolist(),

    "wiener_parameters": {
        "MaxIter":
            WIENER_MAX_ITER,
        "Tol":
            WIENER_TOL,
        "Mode":
            WIENER_MODE,
        "Smooth":
            WIENER_SMOOTH,
        "LowPass":
            WIENER_LOWPASS,
    },

    "software": {
        "python":
            sys.version,

        "platform":
            platform.platform(),

        "rsHRF":
            getattr(
                rsHRF,
                "__version__",
                "unknown",
            ),

        "numpy":
            np.__version__,

        "nibabel":
            nib.__version__,
    },

    "files": {
        "canonical_basis":
            str(
                INSPECT_OUT
                / "canonical_hrf_basis_101x3.npy"
            ),

        "installed_beta":
            str(
                beta_path
            ),

        "installed_event_bold":
            str(
                events_path
            ),

        "installed_hrf_waveforms":
            str(
                installed_hrf_path
            ),

        "installed_wiener_representative":
            str(
                installed_deconv_path
            ),

        "plots":
            str(
                PLOT_OUT
            ),
    },

    "wiener_metadata":
        deconv_metadata,
}


metadata_path = (
    INSPECT_OUT
    / "installed_rshrf_metadata.json"
)

with open(
    metadata_path,
    "w",
    encoding="utf-8",
) as f:

    json.dump(
        metadata,
        f,
        indent=2,
    )


# ============================================================
# FINAL SUMMARY
# ============================================================

print()
print("=" * 80)
print("ACTUAL INSTALLED rsHRF INSPECTION COMPLETE")
print("=" * 80)

print()
print("Canonical basis:")
print(
    BF.shape
)

print()
print("Installed compute_hrf beta:")
print(
    beta.shape
)

print()
print("Installed event output:")
print(
    np.asarray(
        event_bold,
        dtype=object,
    ).shape
)

print()
print("Installed reconstructed HRF waveforms:")
print(
    installed_hrfs.shape
)

print()
print("Installed Wiener representative output:")
print(
    installed_deconv.shape
)

print()
print("Output directory:")
print(
    INSPECT_OUT
)

print()
print("Metadata:")
print(
    metadata_path
)

print()
print("=" * 80)
print(
    "NEXT STEP: use these saved ACTUAL installed outputs "
    "as the reference for independent validation."
)
print("=" * 80)


# ============================================================
# ERROR HANDLING
# ============================================================
