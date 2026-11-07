r"""
calibrate_fourier.py  (post-registration, synthetic data only; spec Section 15.25)

Fixes the single regularisation constant rho of fourier_deconv.py. No real data, no outcome and no reliability statistic is read.
Synthetic design (all seeds from SEED_FOURIER = 20261107; realisation (scenario s, repeat k) uses default_rng([SEED, s, k])):
  HRF      double-gamma (SPM form, peaks 6 s and 16 s, undershoot ratio 1/6) sampled at TR = 0.72 s over 24 s, with a random
           time scale U(0.8, 1.25), a random lag of 0-2 samples and a random amplitude U(0.5, 2)
  latent   'events': each frame is an event with probability 0.08, amplitude U(0.5, 1.5);  'ar1': AR(1), phi = 0.5, unit innovations
  BOLD     y = (h * x)[:N] + white Gaussian noise with SD = kappa x SD(h * x), kappa in {0.5, 1, 2}; N = 1200
  scenarios 2 latent types x 3 noise levels = 6
Criterion: for each rho on a log grid (1e-4 ... 1, 9 values) the mean over repeats of the Pearson r between the recovered series
and the true latent series, averaged over the six scenarios; the rho with the highest value is chosen (ties go to the larger rho).
The baseline r(y, x) without deconvolution is reported. If rsHRF is importable (the confirmatory environment, 1.7.0) the installed
iterative Wiener routine, called as in the pipeline (TR, MaxIter 50, Tol 1e-4, Mode rest), is scored on the first WIENER_REPEATS
repeats of each scenario for information only; it does not enter the choice of rho.

Usage (repo root, Windows):
  py pipeline\calibrate_fourier.py docs\fourier_calibration_report.txt docs\fourier_rho.json
Aborts if either output exists (single use).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import gamma

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import fourier_deconv as fd

SEED_FOURIER = 20261107
N = 1200
RHO_GRID = np.logspace(-4, 0, 9)
KAPPAS = (0.5, 1.0, 2.0)
LATENTS = ("events", "ar1")
REPEATS = 200
WIENER_REPEATS = 30


def synth_hrf(rng):
    scale, lag, amp = rng.uniform(0.8, 1.25), int(rng.integers(0, 3)), rng.uniform(0.5, 2.0)
    t = (np.arange(0, 24, fd.TR) - lag * fd.TR) / scale
    t = np.where(t > 0, t, 0.0)
    h = gamma.pdf(t, 6) - gamma.pdf(t, 16) / 6.0
    return amp * h


def synth_latent(kind, rng, n=N):
    if kind == "events":
        return (rng.random(n) < 0.08) * rng.uniform(0.5, 1.5, n)
    e = rng.normal(size=n); x = np.zeros(n)
    for i in range(1, n):
        x[i] = 0.5 * x[i - 1] + e[i]
    return x


def synth_bold(scn, rep, n=N):
    kind, kappa = LATENTS[scn // len(KAPPAS)], KAPPAS[scn % len(KAPPAS)]
    rng = np.random.default_rng([SEED_FOURIER, scn, rep])
    h = synth_hrf(rng); x = synth_latent(kind, rng, n)
    s = np.convolve(x, h)[:n]
    return x, s + kappa * s.std() * rng.normal(size=n), h


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def calibrate(repeats=REPEATS, wiener_repeats=WIENER_REPEATS, grid=RHO_GRID, n=N, use_wiener=True):
    wiener = None
    if use_wiener:
        try:
            from rsHRF.iterative_wiener_deconv import rsHRF_iterative_wiener_deconv as wiener
        except Exception:
            wiener = None
    S = len(LATENTS) * len(KAPPAS)
    R = np.zeros((S, len(grid))); base = np.zeros(S); W = np.full(S, np.nan); wfail = 0
    for s in range(S):
        acc = np.zeros(len(grid)); b = []; w = []
        for k in range(repeats):
            x, y, h = synth_bold(s, k, n)
            b.append(corr(y, x))
            for j, rho in enumerate(grid):
                acc[j] += corr(fd.fourier_deconv(y, h, rho), x)
            if wiener is not None and k < wiener_repeats:
                try:
                    w.append(corr(np.asarray(wiener(y, fd.normalise_hrf(h), TR=fd.TR, MaxIter=50, Tol=1e-4, Mode="rest")).ravel()[:n], x))
                except Exception:
                    wfail += 1
        R[s], base[s] = acc / repeats, float(np.mean(b))
        if w:
            W[s] = float(np.mean(w))
    mean_r = R.mean(0)
    best = int(np.where(mean_r >= mean_r.max() - 1e-12)[0][-1])
    return dict(grid=[float(g) for g in grid], per_scenario_r=R.tolist(), mean_r=mean_r.tolist(), baseline_r=base.tolist(),
                wiener_r=[None if np.isnan(v) else float(v) for v in W], wiener_available=wiener is not None, wiener_failures=wfail,
                rho=float(grid[best]), rho_index=best, best_rho_per_scenario=[float(grid[int(np.argmax(R[s]))]) for s in range(S)],
                repeats=repeats, n=n, seed=SEED_FOURIER)


def report(c):
    S = len(c["baseline_r"]); names = [f"{LATENTS[s // len(KAPPAS)]}, kappa {KAPPAS[s % len(KAPPAS)]}" for s in range(S)]
    L = ["Fourier deconvolution: synthetic calibration of rho (spec 15.25). No real data used.",
         f"seed {c['seed']}, N = {c['n']}, repeats = {c['repeats']}, grid = {', '.join(f'{g:.0e}' for g in c['grid'])}", "",
         "Mean Pearson r between recovered and true latent series; rows = scenarios, columns = rho:",
         f"{'scenario':22} {'BOLD':>7} " + " ".join(f"{g:>7.0e}" for g in c["grid"]) + f" {'Wiener':>7}"]
    for s in range(S):
        wv = c["wiener_r"][s]
        L.append(f"{names[s]:22} {c['baseline_r'][s]:7.3f} " + " ".join(f"{v:7.3f}" for v in c["per_scenario_r"][s]) +
                 f" {('%7.3f' % wv) if wv is not None else '    n/a'}")
    L.append(f"{'mean over scenarios':22} {np.mean(c['baseline_r']):7.3f} " + " ".join(f"{v:7.3f}" for v in c["mean_r"]))
    L += ["", f"Chosen rho (highest mean r, ties to the larger value): {c['rho']:.0e}",
          "Best rho per scenario (information only): " + ", ".join(f"{v:.0e}" for v in c["best_rho_per_scenario"]),
          f"Wiener comparison: available = {c['wiener_available']}, failures = {c['wiener_failures']} (information only, not used to choose rho)"]
    return "\n".join(L)


def main():
    if len(sys.argv) != 3:
        print(__doc__); sys.exit(1)
    rep, js = Path(sys.argv[1]), Path(sys.argv[2])
    for o in (rep, js):
        if o.exists():
            print(f"ABORT: {o} exists."); sys.exit(1)
    c = calibrate()
    rep.write_text(report(c), encoding="utf-8")
    js.write_text(json.dumps(dict(rho=c["rho"], grid=c["grid"], mean_r=c["mean_r"], seed=c["seed"], repeats=c["repeats"], n=c["n"],
                                  rule="grid value with the highest mean latent-recovery r over six synthetic scenarios; ties to the larger rho"), indent=2), encoding="utf-8")
    print(report(c)); print("\nWrote", rep, "and", js)


if __name__ == "__main__":
    main()
