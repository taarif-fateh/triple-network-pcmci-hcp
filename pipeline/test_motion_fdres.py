import hashlib, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_motion_fdres as mf, analysis_core as ac, run_h6b_cpm as cpm
HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(51)

def chk_text(extra=()):
    L = [f"{hashlib.sha256((HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in ("analysis_core.py", "permutation_driver.py", "run_h6b_cpm.py", "run_h6a_h3.py")]
    L += [f"{hashlib.sha256(Path(p).read_bytes()).hexdigest()}  E:\\x\\{Path(p).name}" for p in extra]
    return "\n".join(L) + "\n"

def table(t, n=120, effect=0.0):
    subs = [str(100000 + i) for i in range(n)]
    ec = rng.normal(size=(n, 6)); fc = rng.normal(size=(n, 3))
    d = pd.DataFrame({"subject": subs, "sex": rng.choice(["M", "F"], n), "age_band": rng.choice(["22-25", "26-30", "31-35", "36+"], n),
                      "mean_fd_all": rng.uniform(.05, .3, n), "pmat24": rng.integers(8, 25, n), "dccs": rng.normal(size=n) + effect * ec[:, 1],
                      **{f"fc_{p}": fc[:, i] for i, p in enumerate(mf.FC_ORDER)}, **{f"ec_{p}": ec[:, i] for i, p in enumerate(mf.EC_ORDER)}})
    d.to_csv(t + "/tab.csv", index=False); Path(t, "chk.txt").write_text(chk_text()); return d

def test_equivalence_with_frozen_cv():
    n = 100; X9 = rng.normal(size=(n, 9)); y = rng.normal(size=n); fd = rng.uniform(.05, .3, n)
    C = ac.build_covariates(rng.choice(["M", "F"], n), rng.choice(ac.AGE_LEVELS, n), fd, rng.normal(size=n))
    for ex in (False, True):
        a = ac.run_cv(X9[:, :3], X9, y, C, 0, ex)
        b = mf.run_cv_fdres(X9[:, :3], X9, y, C, 0, ex, fd, residualise=False)
        for k in ("pred1", "pred2", "y", "ref"):
            assert np.array_equal(a[k], b[k]), k
        assert a["lam1"] == b["lam1"] and a["lam2"] == b["lam2"]
    c = mf.run_cv_fdres(X9[:, :3], X9, y, C, 0, False, fd, residualise=True)
    assert not np.array_equal(a["pred2"], c["pred2"]) and np.all(np.isfinite(c["pred2"]))

def test_fd_resid():
    n = 80; fd = rng.uniform(.05, .3, n); X = rng.normal(size=(n, 5)) + 4 * fd[:, None] ** 2 + 2 * fd[:, None]
    tr, te = np.arange(60), np.arange(60, 80)
    rtr, rte = mf.fd_resid(X[tr], fd[tr], X[te], fd[te])
    D = mf.fd_design(fd[tr]); assert np.abs(D.T @ rtr).max() < 1e-9
    beta = np.linalg.lstsq(D, X[tr], rcond=None)[0]; assert np.allclose(rte, X[te] - mf.fd_design(fd[te]) @ beta)
    X2 = X.copy(); X2[te] += 100                                                  # test rows never enter the fit
    rtr2, _ = mf.fd_resid(X2[tr], fd[tr], X2[te], fd[te]); assert np.array_equal(rtr, rtr2)

def test_cpm_motion_confound_removed():
    n, p = 400, 500; fd = rng.uniform(.05, .3, n); q = (fd - fd.mean()) ** 2
    y = 40 * q + rng.normal(size=n) * .1                                           # quadratic motion path survives the linear FD adjustment
    X = rng.normal(size=(n, p)); X[:, :60] += 40 * q[:, None]
    C = ac.build_covariates(rng.choice(["M", "F"], n), rng.choice(ac.AGE_LEVELS, n), fd, rng.normal(size=n))
    r_raw = cpm.cpm_repeat(X, y, C, 0)[0]; r_res = mf.cpm_repeat_fd(X, y, C, fd, 0)[0]
    assert r_raw > 0.3 and abs(r_res) < 0.2, (r_raw, r_res)
    Xs = rng.normal(size=(n, p)); y2 = rng.normal(size=n); Xs[:, :40] += 0.5 * y2[:, None]
    assert mf.cpm_repeat_fd(Xs, y2, C, fd, 0)[0] > 0.4                              # a real association survives

def go(t, mode, npy="-", **k):
    return mf.run(mode, t + "/tab.csv", npy, t + "/chk.txt", t + f"/{mode}.json", 20, 2, 1, expected_n=120, **k)

def test_h3_mode_and_guards():
    with tempfile.TemporaryDirectory() as t:
        table(t, effect=0.0); r = go(t, "h3", here=HERE)
        assert set(r["analyses"]) == {"outliers_included", "outliers_excluded"} and not r["decision"]["h3_pass"]
        try: go(t, "h3", here=HERE); assert False
        except SystemExit: pass
    with tempfile.TemporaryDirectory() as t:
        table(t, effect=1.5); r = go(t, "h3", here=HERE); assert r["analyses"]["outliers_included"]["observed"]["delta"] > 0.02
    with tempfile.TemporaryDirectory() as t:
        table(t); Path(t, "chk.txt").write_text(chk_text() + "0" * 64 + "  pipeline\\run_h6b_cpm.py\n")
        try: go(t, "h3", here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "h3.json").exists()

def test_cpm_mode_and_guards():
    with tempfile.TemporaryDirectory() as t:
        d = table(t); n = len(d); y = d["dccs"].to_numpy(float)
        M = rng.normal(size=(n, 44850)).astype(np.float32); M[:, :40] += (0.5 * y[:, None]).astype(np.float32)
        np.save(t + "/m.npy", M); Path(t, "chk.txt").write_text(chk_text([t + "/m.npy"]))
        r = go(t, "cpm_nodeconv", t + "/m.npy", here=HERE)
        assert r["association_present"] and r["observed"]["r"] > 0.3 and r["meta"]["sha256"]["matrix"]
        np.save(t + "/m.npy", M[:, ::-1])
        try: mf.run("cpm_nodeconv", t + "/tab.csv", t + "/m.npy", t + "/chk.txt", t + "/o2.json", 20, 2, 1, expected_n=120, here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "o2.json").exists()
        try: mf.run("bogus", t + "/tab.csv", "-", t + "/chk.txt", t + "/o3.json", 20, 2, 1, expected_n=120, here=HERE); assert False
        except SystemExit: pass

if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"): f(); print("ok", k)
    print("tests passed")
