import hashlib, json, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_h6_variants as v
import analysis_core as ac
HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(31)

def chk_text():
    return "\n".join(f"{hashlib.sha256((HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in ("analysis_core.py", "permutation_driver.py")) + "\n"

def table(t, n=120, flagged=12, flagfmt="bool", effect=0.0):
    subs = [str(100000 + i) for i in range(n)]
    ec = rng.normal(size=(n, 6)); fc = rng.normal(size=(n, 3))
    fl = np.zeros(n, bool); fl[rng.choice(n, flagged, replace=False)] = True
    d = pd.DataFrame({"subject": subs, "sex": ["F"] * (n // 2) + ["M"] * (n - n // 2), "age_band": rng.choice(["22-25", "26-30", "31-35", "36+"], n),
                      "structural_qc_flag": fl if flagfmt == "bool" else fl.astype(int),
                      "mean_fd_all": rng.uniform(.05, .3, n), "pmat24": rng.integers(8, 25, n), "dccs": rng.normal(size=n) + effect * ec[:, 1],
                      **{f"fc_{p}": fc[:, i] for i, p in enumerate(v.FC_ORDER)}, **{f"ec_{p}": ec[:, i] for i, p in enumerate(v.EC_ORDER)}})
    d.to_csv(t + "/tab.csv", index=False); Path(t, "chk.txt").write_text(chk_text()); return d

def go(t, var, **k):
    return v.run(var, t + "/tab.csv", t + "/chk.txt", t + f"/{var}.json", 20, 2, 1, expected_n=120, here=HERE, **k)

def test_selection_counts():
    with tempfile.TemporaryDirectory() as t:
        d = table(t, flagged=12)
        m, z = v.select(d, "h6e", 12); assert m.sum() == 108 and not z
        m, z = v.select(d, "motion_drop"); assert m.all() and z
        m, _ = v.select(d, "sex_F", min_stratum=50); assert m.sum() == 60 and (d.loc[m, "sex"] == "F").all()
        for bad in (lambda: v.select(d, "h6e", 44), lambda: v.select(d, "sex_M", min_stratum=100), lambda: v.select(d, "nope")):
            try: bad(); assert False
            except ValueError: pass
        d["structural_qc_flag"] = "maybe"
        try: v.select(d, "h6e", 12); assert False
        except ValueError as e: assert "unrecognised" in str(e)
        d["structural_qc_flag"] = ["True", "False"] * 60; assert v.parse_flag(d["structural_qc_flag"]).sum() == 60

def test_runs_and_guards():
    with tempfile.TemporaryDirectory() as t:
        table(t, flagged=12, flagfmt="int")
        r = go(t, "h6e", expected_flagged=12); assert r["meta"]["n"] == 108 and set(r["analyses"]) == {"outliers_included", "outliers_excluded"}
        r = go(t, "motion_drop"); assert r["meta"]["n"] == 120 and not r["decision"]["h3_pass"]
        r = go(t, "sex_M", min_stratum=50); assert r["meta"]["n"] == 60 and r["meta"]["sex_counts"] == {"M": 60}
        try: go(t, "motion_drop"); assert False
        except SystemExit: pass
        Path(t, "chk.txt").write_text(chk_text() + "0" * 64 + "  pipeline\\analysis_core.py\n")
        try: go(t, "sex_F", min_stratum=50); assert False
        except SystemExit: pass
        assert not Path(t, "sex_F.json").exists()

def test_motion_drop_ignores_fd_and_effect_detected():
    with tempfile.TemporaryDirectory() as t:
        d = table(t, flagged=12, effect=1.5)
        r = go(t, "motion_drop"); assert r["analyses"]["outliers_included"]["observed"]["delta"] > 0.02
        C0 = ac.build_covariates(d["sex"], d["age_band"], np.zeros(len(d)), d["pmat24"]); y = d["dccs"].to_numpy(float)
        tr = np.arange(100); a = ac.adjust(y, C0, tr)
        C1 = np.delete(C0, 5, axis=1); b = ac.adjust(y, C1, tr)                  # column 5 = FD
        assert np.allclose(a, b)                                                  # zero column == column dropped

if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"): f(); print("ok", k)
    print("tests passed")
