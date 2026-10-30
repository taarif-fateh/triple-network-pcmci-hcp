import hashlib, json, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_nodeconv as tn, run_nodeconv_variant as nv, make_nodeconv_fc as mk, run_h6a_h3 as h6
HERE = Path(__file__).resolve().parent

import analysis_core as _ac
_orig_run_cv = _ac.run_cv
def _run_cv_compat(*a, **k):                 # no-op for the frozen analysis_core (which returns "drop");
    out = _orig_run_cv(*a, **k)              # lets an older copy without that key be tested too
    if "drop" not in out:
        out["drop"] = list(out.get("drop2", [])) or [0.0]
    return out
_ac.run_cv = _run_cv_compat
rng = np.random.default_rng(11)

def chk_text(extra=()):
    names = set(mk.FROZEN) | set(nv.FROZEN) | {"qc_nodeconv_fc_relation.py", "analysis_core.py", "permutation_driver.py"}
    lines = [f"{hashlib.sha256((HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in sorted(names)]
    lines += [f"{hashlib.sha256(Path(p).read_bytes()).hexdigest()}  docs\\{Path(p).name}" for p in extra]
    return "\n".join(lines) + "\n"

def test_make_fc():
    with tempfile.TemporaryDirectory() as t:
        subs = [str(500000 + i) for i in range(4)]; idx = tn.build(t, subs)
        Path(t, "chk.txt").write_text(chk_text())
        nv.run("subset", t, t + "/map.csv", t + "/subj.csv", t + "/chk.txt", t + "/rep.txt", 1, expected_n=4)
        rows = {"subject": subs}
        fc = [mk.fisher_edges(np.load(Path(t, s, f"{s}_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "combined", "network_averaged_SN_FPCN_DMN.npy"))) for s in subs]
        tab = pd.DataFrame({"subject": subs, **{k: [f[k] for f in fc] for k in fc[0]}}); tab.to_csv(t + "/tab.csv", index=False)
        mk.run(t + "/tab.csv", t + "/rep_subjects.csv", t, t + "/map.csv", t + "/chk.txt", t + "/fc.csv", expected_n=4)
        out = pd.read_csv(t + "/fc.csv"); assert out.shape == (4, 4) and np.isfinite(out.iloc[:, 1:].to_numpy()).all()
        tab.loc[1, "fc_SN_DMN"] += 0.01; tab.to_csv(t + "/bad.csv", index=False)
        try: mk.run(t + "/bad.csv", t + "/rep_subjects.csv", t, t + "/map.csv", t + "/chk.txt", t + "/fc2.csv", expected_n=4); assert False
        except ValueError as e: assert "FC definition" in str(e)
        assert not Path(t, "fc2.csv").exists()
        try: mk.run(t + "/tab.csv", t + "/rep_subjects.csv", t, t + "/map.csv", t + "/chk.txt", t + "/fc.csv", expected_n=4); assert False
        except SystemExit: pass

def make_inputs(t, n=120, effect=0.0):
    subs = [str(600000 + i) for i in range(n)]
    ec = rng.normal(size=(n, 6)); fc = rng.normal(size=(n, 3))
    y = rng.normal(size=n) + effect * ec[:, 1]
    tab = pd.DataFrame({"subject": subs, "sex": rng.choice(["M", "F"], n), "age_band": rng.choice(["22-25", "26-30", "31-35", "36+"], n),
                        "mean_fd_all": rng.uniform(.05, .3, n), "pmat24": rng.integers(8, 25, n), "dccs": y})
    tab.to_csv(t + "/tab.csv", index=False)
    pd.DataFrame({"subject": subs, **{f"fc_{p}": fc[:, i] for i, p in enumerate(h6.FC_ORDER)}}).to_csv(t + "/fc.csv", index=False)
    pd.DataFrame({"subject": subs, **{f"ec_{p}": ec[:, i] for i, p in enumerate(h6.EC_ORDER)}}).to_csv(t + "/ec.csv", index=False)
    Path(t, "chk.txt").write_text(chk_text([t + "/fc.csv", t + "/ec.csv"]))

def test_h6a_null_and_effect():
    with tempfile.TemporaryDirectory() as t:
        make_inputs(t, 120, effect=0.0)
        r = h6.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE)
        assert set(r["analyses"]) == {"outliers_included", "outliers_excluded"} and not r["decision"]["h6a_h3_pass"]
        assert "h2_p" not in json.dumps(r)
        try: h6.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE); assert False
        except SystemExit: pass
    with tempfile.TemporaryDirectory() as t:
        make_inputs(t, 120, effect=1.5)
        r = h6.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE)
        assert r["analyses"]["outliers_included"]["observed"]["delta"] > 0.02, r["analyses"]["outliers_included"]["observed"]

def test_h6a_guards():
    with tempfile.TemporaryDirectory() as t:
        make_inputs(t, 120)
        Path(t, "ec.csv").write_text(Path(t, "ec.csv").read_text() + " ")      # feature file changed after hashing
        try: h6.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "o.json").exists()
    with tempfile.TemporaryDirectory() as t:
        make_inputs(t, 120)
        fc = pd.read_csv(t + "/fc.csv"); fc.loc[0, "subject"] = 1; fc.to_csv(t + "/fc.csv", index=False)
        Path(t, "chk.txt").write_text(chk_text([t + "/fc.csv", t + "/ec.csv"]))
        try: h6.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE); assert False
        except SystemExit: pass

if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k)
    print("tests passed")
