import sys, tempfile, json, subprocess
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fourier_deconv as fd, calibrate_fourier as cf
HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(61)

def test_noiseless_recovery():
    for s in (0, 3):                                    # events and ar1 latent types
        r = np.random.default_rng([1, s]); h = cf.synth_hrf(r); x = cf.synth_latent(cf.LATENTS[s // 3], r); x = x - x.mean()
        y = np.convolve(x, h)                           # full linear convolution of a zero-mean latent: the model holds exactly
        xr = fd.fourier_deconv(y, h, 1e-10)[:1200]
        assert cf.corr(xr, x) > 0.999, (s, cf.corr(xr, x))
        yt = np.convolve(x, h)[:1200]                   # truncated tail, as in real runs: recovery is approximate but clearly positive
        assert cf.corr(fd.fourier_deconv(yt, h, 1e-2), x) > 0.5, s

def test_invariances():
    r = np.random.default_rng(2); h = cf.synth_hrf(r); x = cf.synth_latent("events", r); y = np.convolve(x, h)[:1200] + r.normal(size=1200)
    a = fd.fourier_deconv(y, h, 1e-2)
    assert np.allclose(a, fd.fourier_deconv(y, 5 * h, 1e-2))              # HRF amplitude
    assert np.allclose(a, fd.fourier_deconv(y + 1000.0, h, 1e-2))         # mean of the series
    assert np.allclose(a, fd.fourier_deconv(np.r_[y], np.r_[h, np.zeros(40)], 1e-2))   # trailing zeros of the HRF
    assert a.shape == (1200,) and np.isrealobj(a) and np.isfinite(a).all()

def test_regularisation_shrinks_noise():
    r = np.random.default_rng(3); h = cf.synth_hrf(r); y = r.normal(size=1200)
    sd = [fd.fourier_deconv(y, h, rho).std() for rho in (1e-4, 1e-2, 1.0)]
    assert sd[0] > sd[1] > sd[2]

def test_matrix_and_errors():
    r = np.random.default_rng(4); B = r.normal(size=(1200, 5)); H = np.column_stack([cf.synth_hrf(r) for _ in range(5)])
    M = fd.fourier_deconv_matrix(B, H, 1e-2)
    assert M.shape == (1200, 5) and all(np.allclose(M[:, j], fd.fourier_deconv(B[:, j], H[:, j], 1e-2)) for j in range(5))
    for bad in (lambda: fd.fourier_deconv(B[:, 0], np.zeros(30), 1e-2), lambda: fd.fourier_deconv(B[:, 0], H[:, 0], 0.0),
                lambda: fd.fourier_deconv(np.r_[B[:5, 0], np.nan], H[:, 0], 1e-2), lambda: fd.fourier_deconv(B[:, 0], H[:, 0], 1e-2, nfft=1200),
                lambda: fd.fourier_deconv_matrix(B, H[:, :4], 1e-2)):
        try: bad(); assert False
        except ValueError: pass

def test_calibration_small_and_deterministic():
    c1 = cf.calibrate(repeats=6, use_wiener=False); c2 = cf.calibrate(repeats=6, use_wiener=False)
    assert c1["rho"] == c2["rho"] and c1["mean_r"] == c2["mean_r"] and c1["rho"] in c1["grid"]
    assert max(c1["mean_r"]) > np.mean(c1["baseline_r"])                      # deconvolution recovers the latent better than raw BOLD
    assert len(c1["per_scenario_r"]) == 6 and "Chosen rho" in cf.report(c1)
    cw = cf.calibrate(repeats=2, wiener_repeats=1, grid=cf.RHO_GRID[:3], n=600)
    assert cw["wiener_available"] in (True, False)
    x, y, h = cf.synth_bold(0, 0); x2, y2, h2 = cf.synth_bold(0, 0); assert np.array_equal(y, y2)

def test_cli_single_use():
    with tempfile.TemporaryDirectory() as t:
        rep, js = Path(t, "r.txt"), Path(t, "r.json"); rep.write_text("x")
        p = subprocess.run([sys.executable, str(HERE / "calibrate_fourier.py"), str(rep), str(js)], capture_output=True, text=True)
        assert p.returncode == 1 and "exists" in p.stdout and not js.exists()

if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"): f(); print("ok", k)
    print("tests passed")
