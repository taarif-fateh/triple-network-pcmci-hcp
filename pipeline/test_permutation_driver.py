r"""test_permutation_driver.py - synthetic checks for permutation_driver.py. No real data.
Run:  py pipeline\test_permutation_driver.py"""
import sys
import numpy as np
import analysis_core as ac
import permutation_driver as pdv
from calibrate_permutation import synth

FAILS = []
def check(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + detail) if detail else ""))
    if not ok: FAILS.append(name)

def main():
    C, fc, X, y = synth("fc_only", 7)
    n = len(y)
    i1, i2 = pdv.perm_indices(n, 3), pdv.perm_indices(n, 3)
    check("permutation indices reproducible and a true permutation",
          np.array_equal(i1, i2) and np.array_equal(np.sort(i1), np.arange(n)))
    check("different permutation numbers differ", not np.array_equal(i1, pdv.perm_indices(n, 4)))
    fit, res = pdv.freedman_lane_parts(y, C, fc)
    D = np.column_stack([C, fc])
    check("Freedman-Lane residuals are orthogonal to covariates and FC", np.max(np.abs(D.T @ res)) < 1e-7)
    check("Freedman-Lane null keeps the fitted part", np.allclose(pdv.null_outcome("fl", y, fit, res, i1) - res[i1], fit))
    check("registered null permutes raw y only", np.array_equal(np.sort(pdv.null_outcome("registered", y, fit, res, i1)), np.sort(y)))
    a = pdv.run_test(fc, X, y, C, B=9, repeats=1, mode="registered")
    b = pdv.run_test(fc, X, y, C, B=9, repeats=1, mode="registered")
    check("results reproducible", a["p_delta"] == b["p_delta"] and np.array_equal(a["null_delta"], b["null_delta"]))
    p = pdv.run_test(fc, X, y, C, B=9, repeats=1, mode="registered", n_jobs=2)
    check("parallel run equals serial run", np.array_equal(a["null_delta"], p["null_delta"]) and a["p_delta"] == p["p_delta"])
    check("p-value in [1/(B+1), 1]", 0.1 <= a["p_delta"] <= 1.0)
    f = pdv.run_test(fc, X, y, C, B=9, repeats=1, mode="fl")
    check("Freedman-Lane run returns finite p-values", np.isfinite(f["p_delta"]) and np.isfinite(f["p_r"]))
    e = pdv.run_test(fc, X, y, C, B=5, repeats=1, exclude=True, mode="registered")
    check("outliers-excluded run works", np.isfinite(e["p_delta"]))
    try:
        pdv.run_test(fc, X, y, C, B=2, repeats=1, mode="nope"); ok = False
    except ValueError:
        ok = True
    check("unknown mode raises", ok)
    print(); 
    if FAILS: print("FAILED:", FAILS); sys.exit(1)
    print("All checks passed.")

if __name__ == "__main__":
    main()
