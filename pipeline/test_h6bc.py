import hashlib, json, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_nodeconv as tn, run_nodeconv_variant as nv, make_h6_features as mk, run_h6c_h3 as h6c, run_h6b_cpm as h6b
import analysis_core as ac
HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(21)
tn.GROUP = ["SN"] * 39 + ["FPCN"] * 48 + ["DMN"] * 58 + ["Other"] * 155      # real group sizes

def chk_text(extra=()):
    names = set(mk.FROZEN) | {"analysis_core.py", "permutation_driver.py"}
    lines = [f"{hashlib.sha256((HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in sorted(names)]
    lines += [f"{hashlib.sha256(Path(p).read_bytes()).hexdigest()}  docs\\{Path(p).name}" for p in extra]
    return "\n".join(lines) + "\n"

def fake_table(t, subs):
    fc = [mk.fisher_edges(np.load(Path(t, s, f"{s}_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "combined", "network_averaged_SN_FPCN_DMN.npy"))) for s in subs]
    tab = pd.DataFrame({"subject": subs, **{f"fc_{a}_{b}": [f[(a, b)] for f in fc] for a, b in mk.EDGES}})
    tab.to_csv(t + "/tab.csv", index=False); return tab

def test_make_features():
    with tempfile.TemporaryDirectory() as t:
        subs = [str(700000 + i) for i in range(4)]; tn.build(t, subs)
        Path(t, "chk.txt").write_text(chk_text()); tab = fake_table(t, subs)
        mk.run(t + "/tab.csv", t, t + "/map.csv", t + "/chk.txt", t + "/s.csv", t + "/p.npy", expected_n=4)
        s = pd.read_csv(t + "/s.csv"); M = np.load(t + "/p.npy")
        assert s.shape == (4, 7) and M.shape == (4, 10440) and np.isfinite(M).all()
        # session split: REST1 edge equals a direct computation on the first 2400 rows
        sid = subs[0]; st = np.load(Path(t, sid, f"{sid}_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "combined", "network_averaged_SN_FPCN_DMN.npy"))
        assert np.isclose(s.loc[0, "fc_SN_FPCN__s1"], np.arctanh(np.corrcoef(st[:2400, 0], st[:2400, 1])[0, 1]))
        assert np.isclose(s.loc[0, "fc_SN_DMN__s2"], np.arctanh(np.corrcoef(st[2400:, 0], st[2400:, 2])[0, 1]))
        # parcel edge (0,1) of the first block is the first upper-triangle entry
        idx = nv.load_mapping_indices(t + "/map.csv"); p = idx["SN"] + idx["FPCN"] + idx["DMN"]
        comb = np.load(Path(t, sid, f"{sid}_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "combined", "REST1_REST2_PCMCI_deconvolved_4800x300.npy"))
        assert np.isclose(M[0, 0], np.arctanh(np.corrcoef(comb[:, p[0]], comb[:, p[1]])[0, 1]))
        tab.loc[1, "fc_SN_DMN"] += 0.01; tab.to_csv(t + "/bad.csv", index=False)
        try: mk.run(t + "/bad.csv", t, t + "/map.csv", t + "/chk.txt", t + "/s2.csv", t + "/p2.npy", expected_n=4); assert False
        except ValueError as e: assert "FC definition" in str(e)
        assert not Path(t, "s2.csv").exists() and not Path(t, "p2.npy").exists()
        try: mk.run(t + "/tab.csv", t, t + "/map.csv", t + "/chk.txt", t + "/s.csv", t + "/p.npy", expected_n=4); assert False
        except SystemExit: pass
    with tempfile.TemporaryDirectory() as t:                 # broken mapping stops the run
        subs = [str(700000 + i) for i in range(3)]; tn.build(t, subs, break_map=True)
        Path(t, "chk.txt").write_text(chk_text()); fake_table(t, subs)
        try: mk.run(t + "/tab.csv", t, t + "/map.csv", t + "/chk.txt", t + "/s.csv", t + "/p.npy", expected_n=3); assert False
        except ValueError as e: assert "mapping" in str(e)

def h6c_inputs(t, n=120, effect=0.0):
    subs = [str(800000 + i) for i in range(n)]
    ec = rng.normal(size=(n, 12)); fc = rng.normal(size=(n, 6))
    y = rng.normal(size=n) + effect * ec[:, 1]
    pd.DataFrame({"subject": subs, "sex": rng.choice(["M", "F"], n), "age_band": rng.choice(["22-25", "26-30", "31-35", "36+"], n),
                  "mean_fd_REST1": rng.uniform(.05, .3, n), "mean_fd_REST2": rng.uniform(.05, .3, n),
                  "pmat24": rng.integers(8, 25, n), "dccs": y}).to_csv(t + "/tab.csv", index=False)
    pd.DataFrame({"subject": subs, **{f"fc_{p}__s{s}": fc[:, i * 2 + s - 1] for i, p in enumerate(h6c.FC_ORDER) for s in (1, 2)}}).to_csv(t + "/fc.csv", index=False)
    pd.DataFrame({"subject": subs, **{f"sel_{p}__s{s}": ec[:, i * 2 + s - 1] for i, p in enumerate(h6c.EC_ORDER) for s in (1, 2)}, "other": 1.0}).to_csv(t + "/ec.csv", index=False)
    Path(t, "chk.txt").write_text(chk_text([t + "/fc.csv", t + "/ec.csv"]))

def test_h6c():
    with tempfile.TemporaryDirectory() as t:
        h6c_inputs(t, 120, 0.0)
        r = h6c.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE)
        assert set(r["analyses"]) == {f"REST{s}|{o}" for s in (1, 2) for o in ("outliers_included", "outliers_excluded")}
        assert not any(r["decision"][k] for k in ("REST1_h3_pass", "REST2_h3_pass"))
        try: h6c.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE); assert False
        except SystemExit: pass
    with tempfile.TemporaryDirectory() as t:             # the planted effect sits in column 1 = sel_SN_FPCN__s2, i.e. REST2 only
        h6c_inputs(t, 120, 1.5)
        r = h6c.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE)
        a = r["analyses"]
        assert a["REST2|outliers_included"]["observed"]["delta"] > 0.02 and a["REST1|outliers_included"]["observed"]["delta"] < 0.02, {k: v["observed"] for k, v in a.items()}
    with tempfile.TemporaryDirectory() as t:             # uses the session's own FD and features: swap is detectable
        h6c_inputs(t, 120, 0.0)
        Path(t, "ec.csv").write_text(Path(t, "ec.csv").read_text() + " ")
        try: h6c.run(t + "/tab.csv", t + "/fc.csv", t + "/ec.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=120, here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "o.json").exists()

def test_cpm_core():
    n, p = 400, 300
    X = rng.normal(size=(n, p)); y = rng.normal(size=n)
    Xs = X.copy(); Xs[:, :20] += 0.6 * y[:, None]; Xs[:, 20:40] -= 0.6 * y[:, None]
    C = np.column_stack([np.ones(n), rng.normal(size=n)])
    r_sig, _, npos, nneg = h6b.cpm_repeat(Xs, y, C, 0)
    r_null, _, _, _ = h6b.cpm_repeat(X, y, C, 0)
    assert r_sig > 0.5 and npos >= 15 and nneg >= 15 and abs(r_null) < 0.25, (r_sig, r_null)
    pred, a, b = h6b.select_and_fit(X[:300], y[:300], X[300:])      # leakage: test rows never enter selection
    X2 = X.copy(); X2[300:] = rng.normal(size=(100, p)) * 50
    pred2, a2, b2 = h6b.select_and_fit(X2[:300], y[:300], X2[300:])
    assert (a, b) == (a2, b2)
    Xz = np.zeros((300, 5)); pr, a3, b3 = h6b.select_and_fit(X[:300, :5] * 0 + rng.normal(size=(300, 5)) * 1e-3, np.ones(300) + rng.normal(size=300), X[300:, :5])
    assert np.isfinite(pr).all()

def test_h6b_end_to_end_and_guards():
    with tempfile.TemporaryDirectory() as t:
        n = 120; subs = [str(900000 + i) for i in range(n)]
        y = rng.normal(size=n); M = rng.normal(size=(n, 10440)); M[:, :30] += 0.5 * y[:, None]
        pd.DataFrame({"subject": subs, "sex": rng.choice(["M", "F"], n), "age_band": rng.choice(["22-25", "26-30", "31-35", "36+"], n),
                      "mean_fd_all": rng.uniform(.05, .3, n), "pmat24": rng.integers(8, 25, n), "dccs": y}).to_csv(t + "/tab.csv", index=False)
        sh = list(rng.permutation(n)); order = [subs[i] for i in sh]                       # npy/csv in a different row order than the table
        pd.DataFrame({"subject": order}).to_csv(t + "/fc.csv", index=False); np.save(t + "/p.npy", M[sh])
        Path(t, "chk.txt").write_text(chk_text([t + "/fc.csv", t + "/p.npy"]))
        r = h6b.run(t + "/tab.csv", t + "/fc.csv", t + "/p.npy", t + "/chk.txt", t + "/o.json", 30, 2, 1, expected_n=n, here=HERE)
        assert r["observed"]["r"] > 0.3 and r["p_one_tailed"] < 0.1 and r["h6b_h2_type_pass"], r["observed"]
        try: h6b.run(t + "/tab.csv", t + "/fc.csv", t + "/p.npy", t + "/chk.txt", t + "/o.json", 30, 2, 1, expected_n=n, here=HERE); assert False
        except SystemExit: pass
        np.save(t + "/p.npy", M[sh][:, ::-1])                                              # feature file changed after hashing
        try: h6b.run(t + "/tab.csv", t + "/fc.csv", t + "/p.npy", t + "/chk.txt", t + "/o2.json", 30, 2, 1, expected_n=n, here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "o2.json").exists()

if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k)
    print("tests passed")
