r"""
fourier_deconv.py  (post-registration library; spec Section 15.25; reads no data)

Regularised frequency-domain (Fourier) inverse filter for the registered Wiener-versus-Fourier sensitivity comparison.
For one parcel and one run: y (N frames, TR = 0.72 s), h (effective canon2dd HRF sampled at the TR).
  1. h <- h / max|h|                      (peak-normalised; the filter gain does not depend on the HRF amplitude)
  2. yc <- y - mean(y)                    (the mean is removed, as in the installed Wiener routine)
  3. Y = rfft(yc, NFFT), H = rfft(h, NFFT), NFFT = 2048 (zero padding; NFFT >= N + len(h) - 1, so the model y = h * x is a linear
     convolution of a zero-padded x and no circular wrap-around enters)
  4. X(f) = conj(H(f)) Y(f) / (|H(f)|^2 + rho * max_f |H(f)|^2)
  5. x = irfft(X, NFFT)[:N]               (truncation to the N observed frames)
rho is the single regularisation constant, relative to the peak power gain of the HRF. It is fixed by synthetic calibration
(calibrate_fourier.py), never by any real-data statistic. No taper, band limit, detrending or z-scoring is applied.
The unobserved BOLD tail (frames after N) is taken as zero, which makes the last frames less accurate; this is accepted.
"""
import numpy as np

TR = 0.72
NFFT = 2048


def normalise_hrf(h):
    h = np.asarray(h, float).ravel()
    if h.size == 0 or not np.all(np.isfinite(h)):
        raise ValueError("HRF is empty or not finite")
    m = np.max(np.abs(h))
    if m <= 0:
        raise ValueError("HRF is all zero")
    return h / m


def fourier_deconv(y, h, rho, nfft=NFFT):
    y = np.asarray(y, float).ravel()
    if y.size < 2 or not np.all(np.isfinite(y)):
        raise ValueError("BOLD series is too short or not finite")
    if not (np.isfinite(rho) and rho > 0):
        raise ValueError("rho must be positive and finite")
    h = normalise_hrf(h)
    if nfft < y.size + h.size - 1:
        raise ValueError("NFFT is shorter than N + len(h) - 1")
    Y = np.fft.rfft(y - y.mean(), nfft)
    H = np.fft.rfft(h, nfft)
    P = np.abs(H) ** 2
    X = np.conj(H) * Y / (P + rho * P.max())
    x = np.fft.irfft(X, nfft)[: y.size]
    if not np.all(np.isfinite(x)):
        raise ValueError("non-finite output")
    return x


def fourier_deconv_matrix(bold, hrf, rho, nfft=NFFT):
    """bold: (N, p); hrf: (L, p) with one column per parcel (zero-padded at the end). Returns (N, p)."""
    bold, hrf = np.asarray(bold, float), np.asarray(hrf, float)
    if bold.ndim != 2 or hrf.ndim != 2 or bold.shape[1] != hrf.shape[1]:
        raise ValueError(f"shapes do not match: {bold.shape}, {hrf.shape}")
    return np.column_stack([fourier_deconv(bold[:, j], hrf[:, j], rho, nfft) for j in range(bold.shape[1])])
