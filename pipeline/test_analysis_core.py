r"""
test_analysis_core.py - synthetic-data checks for analysis_core.py (Section 15.16).
Run:  py pipeline\test_analysis_core.py        (exit 0 only if every check passes)
No real data is read.
"""
import sys
import time

import numpy as np

import analysis_core as ac

FAILS = []


def check(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


def synth(n=864, seed=0, fc_signal=0.0, ec_signal=0.0, ec_from_fc=0.0, cov_signal=True):
    r = np.random.default_rng(seed)
    sex = r.choice(["F", "M"], n, p=[.536, .464])
    age = r.choice(ac.AGE_LEVELS, n, p=[.23, .43, .335, .005])
    fd = r.gamma(6, .025, n)
    pm = r.integers(5, 25, n).astype(float)
    C = ac.build_covariates(sex, age, fd, pm)
    fc = r.normal(size=(n, 3))
    ec = r.normal(size=(n, 6)) + ec_from_fc * np.column_stack([fc, fc])
    y = r.normal(size=n)
    if cov_signal:
        y = y + 0.05 * (sex == "M") + 2 * fd + 0.03 * pm
    y = y + fc_signal * fc[:, 0] + ec_signal * ec[:, 0]
    return C, fc, np.column_stack([fc, ec]), y


# 1. ridge correctness against the stated objective
r = np.random.default_rng(1)
X = r.normal(size=(200, 4)); y = X @ [1, -.5, 0, .2] + r.normal(size=200)
lam = 0.3
mu, sd = X.mean(0), X.std(0); Z = (X - mu) / sd
from scipy.optimize import minimize
obj = lambda t: np.mean((y - t[0] - Z @ t[1:]) ** 2) + lam * np.sum(t[1:] ** 2)
t = minimize(obj, np.zeros(5), method="BFGS", options=dict(gtol=1e-10)).x
m = ac.fit_single(X, y, lam)
check("ridge matches direct minimisation of MSE + lambda*||b||^2",
      np.max(np.abs(m[2] - t[1:])) < 1e-5 and abs(m[3] - t[0] - 0) < 1e-4 + abs(Z.mean()),
      f"max |db| = {np.max(np.abs(m[2]-t[1:])):.1e}")
pp = ac.ridge_path_predict(X, y, X[:5], np.array([lam]))[:, 0]
check("SVD path prediction equals single fit", np.allclose(pp, ac.predict_single(m, X[:5])))
b0 = ac.fit_single(X, y, 1e-12)
ols = np.linalg.lstsq(np.c_[np.ones(200), Z], y, rcond=None)[0]
check("lambda -> 0 recovers OLS", np.allclose(b0[2], ols[1:], atol=1e-6))
big = ac.fit_single(X, y, 1e6)
check("lambda = 1e6 is effectively intercept-only", np.max(np.abs(big[2])) < 1e-5)

# 2. influence statistic: brute-force deletion, and OLS Cook's D at lambda -> 0
n, p = 60, 5
X = r.normal(size=(n, p)); y = X @ r.normal(size=p) * .3 + r.normal(size=n)
lams = np.array([1e-9, 0.05, 0.7, 20.0])
D = ac.ridge_influence(X, y, lams)
mu, sd = X.mean(0), X.std(0); Zs = np.c_[np.ones(n), (X - mu) / sd]
worst = 0
for jj, lam in enumerate(lams[1:], 1):
    Lm = np.diag([0] + [n * lam] * p)
    H = Zs @ np.linalg.solve(Zs.T @ Zs + Lm, Zs.T); yh = H @ y
    e = y - yh; peff = np.trace(H); s2 = e @ e / (n - peff)
    for i in range(n):
        keep = np.arange(n) != i
        b = np.linalg.solve(Zs[keep].T @ Zs[keep] + Lm, Zs[keep].T @ y[keep])
        d = yh - Zs @ b
        worst = max(worst, abs(D[i, jj] - d @ d / (peff * s2)))
check("ridge influence equals brute-force row deletion", worst < 1e-9, f"max diff {worst:.1e}")
H0 = Zs @ np.linalg.solve(Zs.T @ Zs, Zs.T); e0 = y - H0 @ y; h0 = np.diag(H0)
cook = e0 ** 2 * h0 / ((p + 1) * (e0 @ e0 / (n - p - 1)) * (1 - h0) ** 2)
check("lambda -> 0 equals OLS Cook's D", np.max(np.abs(D[:, 0] - cook)) < 1e-6)

# 3. fold integrity
folds = ac.make_outer_folds(864, 0)
check("outer folds: 10 labels, every row assigned, fold sizes >= 86",
      folds.min() == 0 and folds.max() == 9 and len(folds) == 864 and np.bincount(folds).min() >= 86)
inner = ac.make_inner_folds(778, 0, 3)
check("inner folds cover the outer-training rows", len(inner) == 778 and inner.max() == 4)
check("folds reproducible; repeats differ",
      np.array_equal(folds, ac.make_outer_folds(864, 0)) and not np.array_equal(folds, ac.make_outer_folds(864, 1)))

# 4. leakage: scrambling held-out outcomes must not change that fold's predictions
C, fc, Xall, y = synth(fc_signal=.15, ec_signal=.05, seed=2)
res = ac.run_cv(fc, Xall, y, C, 0)
fo = res["folds"]
y2 = y.copy(); t0 = fo == 0
y2[t0] = np.random.default_rng(9).normal(size=t0.sum()) * 50
res2 = ac.run_cv(fc, Xall, y2, C, 0)
check("held-out outcomes do not affect that fold's predictions (both models)",
      np.array_equal(res["pred1"][t0], res2["pred1"][t0]) and np.array_equal(res["pred2"][t0], res2["pred2"][t0]))
res2e = ac.run_cv(fc, Xall, y2, C, 0, exclude=True)
rese = ac.run_cv(fc, Xall, y, C, 0, exclude=True)
check("same, outliers-excluded variant",
      np.array_equal(rese["pred2"][t0], res2e["pred2"][t0]))
check("every row scored exactly once", np.all(np.isfinite(res["pred1"])) and np.all(np.isfinite(res["pred2"])))

# 5. reproducibility
resb = ac.run_cv(fc, Xall, y, C, 0)
check("identical output on rerun", np.array_equal(res["pred2"], resb["pred2"]))

# 6. behaviour under no signal / planted signal
C0, fc0, X0, y0 = synth(seed=3, cov_signal=True)
s = [ac.summarise(ac.run_cv(fc0, X0, y0, C0, rep)) for rep in range(3)]
d0 = np.mean([a["delta"] for a in s]); r20 = np.mean([a["r2_m2"] for a in s])
check("no signal: R2 close to or below 0 and delta close to or below 0", r20 < 0.01 and d0 < 0.005,
      f"mean R2(M2)={r20:.4f}, mean delta={d0:.4f}")
up = np.mean([np.mean(np.array(ac.run_cv(fc0, X0, y0, C0, rep)["lam1"]) >= 55) for rep in range(3)])
print(f"      share of Model 1 outer-fold optima in the top 6 grid points under no signal: {up:.2f}")
C1, fc1, X1, y1 = synth(seed=4, fc_signal=.25)
s1 = ac.summarise(ac.run_cv(fc1, X1, y1, C1, 0))
check("planted FC signal: Model 1 R2 clearly above 0", s1["r2_m1"] > 0.02, f"R2(M1)={s1['r2_m1']:.3f}")
C2, fc2, X2, y2_ = synth(seed=5, ec_signal=.3)
s2 = ac.summarise(ac.run_cv(fc2, X2, y2_, C2, 0))
check("planted EC signal: delta R2 clearly above 0", s2["delta"] > 0.02, f"delta={s2['delta']:.3f}")

# 7. empty age band in a training fold: no crash, zero coefficient
Ce = C.copy(); Ce[:, 3] = 0.0; Ce[0, 3] = 1.0          # 36+ held by a single subject
tr = np.arange(1, len(y))                                # training set without that subject
yadj = ac.adjust(y, Ce, tr)
check("empty age indicator in training rows handled (pseudo-inverse)", np.all(np.isfinite(yadj)))
check("adjusted training residuals have mean ~0", abs(yadj[tr].mean()) < 1e-9)

# 8. outlier rule: one common mask, planted outliers, drop share
C3, fc3, X3, y3 = synth(seed=6, fc_signal=.1)
yo = y3.copy(); idx = np.random.default_rng(1).choice(864, 25, replace=False); yo[idx] += 8
re_ = ac.run_cv(fc3, X3, yo, C3, 0, exclude=True)
print(f"      outliers-excluded run, share of training rows dropped per fold: "
      f"mean {np.mean(re_['drop']):.3f}, max {np.max(re_['drop']):.3f} (one mask, both models)")
fo3 = ac.make_outer_folds(864, 0); tr3 = np.where(fo3 != 0)[0]
yadj3 = ac.adjust(yo, C3, tr3)
kp = ac.common_keep(X3[tr3], yadj3[tr3])
planted = np.isin(tr3, idx)
check("planted outliers (+8) are flagged and dropped from fitting",
      (~kp[planted]).mean() > 0.95, f"{(~kp[planted]).mean():.2f} of {planted.sum()} planted rows dropped")
check("the mask is training-only: changing held-out rows leaves it unchanged",
      np.array_equal(kp, ac.common_keep(X3[tr3], ac.adjust(np.where(fo3 == 0, 99.0, yo), C3, tr3)[tr3])))
shares = []
for sd_ in range(4):
    Cc, fcc, Xc, yc = synth(seed=20 + sd_, fc_signal=.1)
    shares += ac.run_cv(fcc, Xc, yc, Cc, 0, exclude=True)["drop"]
check("clean Gaussian data: drop share per fold is modest (< 10%)", max(shares) < 0.10,
      f"mean {np.mean(shares):.3f}, max {np.max(shares):.3f} over 40 folds")
# zero-inflated EC (about 10% exact zeros), SD 0.2, as in the real coefficients
shz = []
for sd_ in range(4):
    Cz, fcz, Xz, yz = synth(seed=30 + sd_, fc_signal=.1)
    rz = np.random.default_rng(100 + sd_)
    ecz = 0.2 * Xz[:, 3:] * (rz.random(Xz[:, 3:].shape) > 0.10)
    Xz = np.column_stack([Xz[:, :3], ecz])
    shz += ac.run_cv(fcz, Xz, yz, Cz, 0, exclude=True)["drop"]
check("zero-inflated EC (10% zeros): drop share per fold < 10%", max(shz) < 0.10,
      f"mean {np.mean(shz):.3f}, max {np.max(shz):.3f} over 40 folds")

# 9. transfer outcomes are carried through
ex = ac.run_cv(fc1, X1, y1, C1, 0, extra={"o": y1[::-1].copy()})
check("extra outcomes scored in-fold and scaled", np.all(np.isfinite(ex["extra"]["o"])))

# 9b. invalid inputs fail loudly
def raises(fn):
    try:
        fn()
    except ValueError:
        return True
    return False
check("constant outcome raises", raises(lambda: ac.run_cv(fc1, X1, np.full(864, 3.0), C1, 0)))
Xbad = X1.copy(); Xbad[5, 2] = np.nan
check("NaN feature raises", raises(lambda: ac.run_cv(Xbad[:, :3], Xbad, y1, C1, 0)))
check("mismatched row counts raise", raises(lambda: ac.run_cv(fc1[:-1], X1, y1, C1, 0)))
check("zero R^2 denominator raises", raises(lambda: ac.pooled_r2(np.ones(5), np.zeros(5), np.ones(5))))

# 10. timing
t = time.time(); ac.run_cv(fc1, X1, y1, C1, 0); t_in = time.time() - t
t = time.time(); ac.run_cv(fc1, X1, y1, C1, 0, exclude=True); t_ex = time.time() - t
print(f"      one repeat, n=864: included {t_in:.2f} s, excluded {t_ex:.2f} s "
      f"-> 1,000 permutations x 10 repeats: {t_in*1e4/3600:.1f} h / {t_ex*1e4/3600:.1f} h single core")

print()
if FAILS:
    print("FAILED:", FAILS); sys.exit(1)
print("All checks passed.")
