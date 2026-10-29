"""Synthetic-data tests for run_h1.py and qc_fixed_lag_diagnostic.py (py -m pytest or py this file)."""
import hashlib, json, os, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_h1 as h1
import qc_fixed_lag_diagnostic as dg

rng = np.random.default_rng(1)

def make_ec(n=864, mu=None, zero_frac=0.1):
    mu = mu or {}
    d = {"subject": [str(100000 + i) for i in range(n)]}
    for p in h1.PATHS:
        x = rng.normal(mu.get(p, 0.0), 0.2, n)
        x[rng.random(n) < zero_frac] = 0.0
        d[f"ec_{p}"] = x
    return pd.DataFrame(d)

def test_holm():
    p = np.array([0.01, 0.04, 0.03, 0.005])
    a = h1.holm(p)
    assert np.allclose(a, [0.03, 0.06, 0.06, 0.02]), a
    assert np.all(h1.holm(np.array([0.9, 0.8])) <= 1)

def test_h1_null_and_effects():
    res = h1.analyse(make_ec())
    assert res["holm_over"] == 8 and len(res["tests"]) == 8
    assert not res["summary"]["hub_supported"]
    res = h1.analyse(make_ec(mu={"FPCN_DMN": -0.1, "SN_DMN": -0.1}))
    assert res["summary"]["suppression_supported"]
    assert res["summary"]["links_present"]["SN_DMN"]
    res = h1.analyse(make_ec(mu={"FPCN_DMN": +0.1}))
    assert res["tests"]["FPCN_DMN"]["significant_0.01"] and not res["summary"]["suppression_supported"]

def test_hub():
    e = make_ec(); e["ec_SN_FPCN"] += 0.3; e["ec_SN_DMN"] += 0.3
    assert h1.analyse(e)["summary"]["hub_supported"]

def test_skew_rule_and_wilcoxon_n():
    e = make_ec(); e["ec_SN_FPCN"] = rng.exponential(0.1, len(e)) * (rng.random(len(e)) > 0.1)
    v = h1.analyse(e)["tests"]["SN_FPCN"]
    assert v["primary"] == "wilcoxon" and v["n_wilcoxon"] == int((e.ec_SN_FPCN != 0).sum())
    assert h1.analyse(make_ec())["tests"]["FPCN_SN"]["primary"] == "t"

def test_nan_and_missing():
    e = make_ec(); e.loc[3, "ec_SN_DMN"] = np.nan
    for bad in (e, make_ec().drop(columns="ec_DMN_SN")):
        try: h1.analyse(bad); assert False
        except ValueError: pass

def test_h1_cli_single_use_and_size():
    import subprocess
    def call(tab, out):
        return subprocess.run([sys.executable, str(Path(h1.__file__)), str(tab), str(out)],
                              capture_output=True, text=True).returncode
    with tempfile.TemporaryDirectory() as t:
        t = Path(t); make_ec().to_csv(t/"a.csv", index=False); make_ec(100).to_csv(t/"b.csv", index=False)
        assert call(t/"a.csv", t/"o.json") == 0
        assert json.loads((t/"o.json").read_text())["n"] == 864
        assert call(t/"a.csv", t/"o.json") != 0
        assert call(t/"b.csv", t/"o2.json") != 0
        assert not (t/"o2.json").exists()

def ar_series(n, coupling, seed):
    r = np.random.default_rng(seed); x = np.zeros((n, 3)); e = r.normal(size=(n, 3))
    for t in range(1, n):
        x[t] = 0.4 * x[t-1] + e[t]
        x[t, 1] += coupling * x[t-1, 0]      # SN -> FPCN lag 1
    return x

def test_subject_row_and_reliability():
    # subject-specific true coupling shared across both sessions -> fixed-lag value reliable
    rows = []
    for s in range(24):
        c = rng.uniform(-0.3, 0.3)
        net = np.vstack([ar_series(2400, c, 1000+s), ar_series(2400, c, 5000+s)])
        rows.append(dg.subject_row(str(s), net))
    d = pd.DataFrame(rows)
    r = dg.rel_stats(d["v_SN_FPCN_L1__s1"], d["v_SN_FPCN_L1__s2"])
    assert r["r"] > 0.85, r
    rn = dg.rel_stats(d["v_FPCN_SN_L1__s1"], d["v_FPCN_SN_L1__s2"])
    assert abs(rn["r"]) < 0.5
    assert "sel_SN_FPCN__s1" in d and "v_DMN_DMN_L1__s2" in d
    # session split is first/second 2400 rows: change second half, first-half values unchanged
    net = np.vstack([ar_series(2400, 0.2, 1), ar_series(2400, 0.2, 2)])
    a = dg.subject_row("x", net); net2 = net.copy(); net2[2400:] = ar_series(2400, -0.3, 9)
    b = dg.subject_row("x", net2)
    assert a["v_SN_FPCN_L1__s1"] == b["v_SN_FPCN_L1__s1"] and a["v_SN_FPCN_L1__s2"] != b["v_SN_FPCN_L1__s2"]

def test_bad_series():
    for bad in (np.zeros((4800, 2)), np.full((4800, 3), np.nan)):
        try: dg.subject_row("x", bad); assert False
        except ValueError: pass

def test_stats_helpers():
    a = rng.normal(size=500); s = dg.rel_stats(a, a)
    assert abs(s["r"] - 1) < 1e-9 and abs(s["icc"] - 1) < 1e-9 and s["sign"] == 100
    assert dg.rel_stats(a, np.zeros(500)) is None
    b = a + rng.normal(size=500); s = dg.rel_stats(a, b)
    assert abs(s["sb"] - 2*s["r"]/(1+s["r"])) < 1e-12

def test_end_to_end_and_guards():
    with tempfile.TemporaryDirectory() as t:
        t = Path(t); subs = [str(200000 + i) for i in range(4)]
        for i, s in enumerate(subs):
            p = dg.sdir(t, s) / "rsHRF_Schaefer300_TR072" / "combined"; p.mkdir(parents=True)
            np.save(p/"network_averaged_SN_FPCN_DMN.npy", np.vstack([ar_series(2400, .2, i), ar_series(2400, .2, 50+i)]))
        pd.DataFrame({"subject": subs, "age": 1}).to_csv(t/"tab.csv", index=False)
        h = hashlib.sha256((Path(dg.__file__).parent/"run_pcmci.py").read_bytes()).hexdigest()
        (t/"chk.txt").write_text(f"{h}  pipeline\\run_pcmci.py\n", encoding="utf-8")
        out = t/"rep.txt"
        dg.run(t, t/"tab.csv", t/"chk.txt", out, 1, expected_n=4)
        assert out.exists() and (t/"rep_subjects.csv").exists()
        txt = out.read_text(); assert "Positive control" in txt and "Reproduction check" in txt
        try: dg.run(t, t/"tab.csv", t/"chk.txt", out, 1, expected_n=4); assert False
        except SystemExit: pass
        (t/"chk.txt").write_text("0"*64 + "  pipeline\\run_pcmci.py\n")
        try: dg.run(t, t/"tab.csv", t/"chk.txt", t/"rep2.txt", 1, expected_n=4); assert False
        except SystemExit: pass
        assert not (t/"rep2.txt").exists()
        (t/"chk.txt").write_text(f"{h}  pipeline\\run_pcmci.py\n")
        (dg.sdir(t, subs[0]) / "rsHRF_Schaefer300_TR072" / "combined" / "network_averaged_SN_FPCN_DMN.npy").unlink()
        try: dg.run(t, t/"tab.csv", t/"chk.txt", t/"rep3.txt", 1, expected_n=4); assert False
        except FileNotFoundError: pass
        assert not (t/"rep3.txt").exists()

if __name__ == "__main__":
    n = 0
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); n += 1; print("ok", k)
    print(n, "tests passed")
