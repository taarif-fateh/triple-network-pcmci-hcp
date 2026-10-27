r"""
calibrate_permutation.py  (post-registration; synthetic data only; spec Section 15.16 (i)-(iii))

Measures the rejection rates of the registered H3 permutation test and the Freedman-Lane
companion on simulated datasets (N = 864) under four scenarios:
  null        no FC or EC signal (covariates only)         -> size of both tests
  fc_only     FC predicts the outcome, EC independent noise -> size for "EC adds beyond FC"
  fc_derived  FC predicts the outcome, 3 EC columns = 0.6*FC + noise (EC carries FC
              information but nothing extra)                -> size under FC-EC dependence
  ec_true     EC (independent of FC) predicts the outcome   -> power (large effect)
  ec_small    same with an effect near the registered delta R2 of 0.02 -> power for the
              registered criterion (p < 0.05 AND delta R2 >= 0.02)
Reported: rate of p_delta < 0.05 for each test; rate of delta >= 0.02; rate of both; rate of
H2 p_r < 0.05 (size under null, power when FC predicts).

Usage:  py pipeline\calibrate_permutation.py SCENARIO S B R JOBS [exclude]
  e.g.  py pipeline\calibrate_permutation.py fc_derived 200 199 2 8
Each dataset costs about  B*R*2 CV repeats (registered + FL).
"""
import sys
import time
from multiprocessing import Pool

import numpy as np

import analysis_core as ac
import permutation_driver as pdv


def synth(scenario, seed, n=864):
    r = np.random.default_rng(seed)
    sex = r.choice(["F", "M"], n, p=[.536, .464])
    age = r.choice(ac.AGE_LEVELS, n, p=[.23, .43, .335, .005])
    fd, pm = r.gamma(6, .025, n), r.integers(5, 25, n).astype(float)
    C = ac.build_covariates(sex, age, fd, pm)
    fc = r.normal(size=(n, 3))
    ec = r.normal(size=(n, 6))
    y = r.normal(size=n) + 0.05 * (sex == "M") + 2 * fd + 0.03 * pm
    if scenario == "fc_only":
        y = y + 0.25 * fc[:, 0]
    elif scenario == "fc_derived":
        ec[:, :3] = 0.6 * fc + 0.8 * ec[:, :3]
        y = y + 0.25 * fc[:, 0]
    elif scenario == "ec_true":
        y = y + 0.25 * ec[:, 0]
    elif scenario == "ec_small":
        y = y + 0.20 * ec[:, 0]
    elif scenario != "null":
        raise ValueError(scenario)
    return C, fc, np.column_stack([fc, ec]), y


def one(args):
    scenario, s, B, R, exclude = args
    C, fc, X, y = synth(scenario, 1000 + s)
    reg = pdv.run_test(fc, X, y, C, B, R, exclude, "registered")
    fl = pdv.run_test(fc, X, y, C, B, R, exclude, "fl")
    return dict(delta=reg["observed"]["delta"], p_reg=reg["p_delta"], p_fl=fl["p_delta"], p_r=reg["p_r"])


def main():
    if len(sys.argv) < 6:
        print(__doc__); sys.exit(1)
    scenario, S, B, R, jobs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    exclude = len(sys.argv) > 6 and sys.argv[6] == "exclude"
    t = time.time()
    with Pool(jobs) as pool:
        res = pool.map(one, [(scenario, s, B, R, exclude) for s in range(S)])
    d = np.array([x["delta"] for x in res]); pr = np.array([x["p_reg"] for x in res])
    pf = np.array([x["p_fl"] for x in res]); pp = np.array([x["p_r"] for x in res])
    se = lambda p: np.sqrt(p * (1 - p) / S)
    f = lambda a: f"{a:.3f} (SE {se(a):.3f})"
    print(f"scenario={scenario}  S={S} datasets, B={B} permutations, R={R} repeats, exclude={exclude}")
    print(f"  mean observed delta R2:                 {d.mean():.4f}")
    print(f"  registered test, p_delta < 0.05:        {f((pr < .05).mean())}")
    print(f"  Freedman-Lane,   p_delta < 0.05:        {f((pf < .05).mean())}")
    print(f"  delta R2 >= 0.02:                       {f((d >= .02).mean())}")
    print(f"  registered p<.05 AND delta >= 0.02:     {f(((pr < .05) & (d >= .02)).mean())}")
    print(f"  FL p<.05 AND delta >= 0.02:             {f(((pf < .05) & (d >= .02)).mean())}")
    print(f"  H2 (Pearson r of Model 1) p < 0.05:     {f((pp < .05).mean())}")
    print(f"  elapsed {time.time()-t:.0f} s")


if __name__ == "__main__":
    main()
