import hashlib, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_nodeconv as tn, run_nodeconv_variant as nv, make_h6_features as mk, make_wholebrain_fc as wb, run_cpm_whole as rc
HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(41)
tn.GROUP = ["SN"] * 39 + ["FPCN"] * 48 + ["DMN"] * 58 + ["Other"] * 155

def chk_text(extra=()):
    names = set(wb.FROZEN) | {"analysis_core.py", "permutation_driver.py", "run_h6b_cpm.py"}
    L = [f"{hashlib.sha256((HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in sorted(names)]
    L += [f"{hashlib.sha256(Path(p).read_bytes()).hexdigest()}  E:\\x\\{Path(p).name}" for p in extra]
    return "\n".join(L) + "\n"

def fixtures(t, subs):
    tn.build(t, subs); idx = nv.load_mapping_indices(t + "/map.csv"); base = lambda s: Path(t, s, f"{s}_Rest3TRecommended", "rsHRF_Schaefer300_TR072")
    fc, nd = [], []
    for s in subs:
        fc.append(mk.fisher_edges(np.load(base(s) / "combined" / "network_averaged_SN_FPCN_DMN.npy")))
        nd.append(mk.fisher_edges(nv.net_average(wb.nodeconv_series(base(s)), idx)))
    mkdf = lambda L: pd.DataFrame({"subject": subs, **{f"fc_{a}_{b}": [f[(a, b)] for f in L] for a, b in mk.EDGES}})
    mkdf(fc).to_csv(t + "/tab.csv", index=False); mkdf(nd).to_csv(t + "/nd.csv", index=False); return mkdf(nd)

def test_make():
    with tempfile.TemporaryDirectory() as t:
        subs = [str(400000 + i) for i in range(3)]; nd = fixtures(t, subs); Path(t, "chk.txt").write_text(chk_text())
        wb.run(t + "/tab.csv", t + "/nd.csv", t, t + "/map.csv", t + "/chk.txt", t + "/a.npy", t + "/b.npy", expected_n=3)
        A, B = np.load(t + "/a.npy"), np.load(t + "/b.npy")
        assert A.shape == B.shape == (3, 44850) and A.dtype == np.float32 and not np.allclose(A, B)
        s = subs[0]; base = Path(t, s, f"{s}_Rest3TRecommended", "rsHRF_Schaefer300_TR072")
        z = wb.nodeconv_series(base); assert np.isclose(B[0, 0], np.arctanh(np.corrcoef(z[:, 0], z[:, 1])[0, 1]), atol=1e-5)
        bad = nd.copy(); bad.loc[1, "fc_SN_DMN"] += 0.01; bad.to_csv(t + "/nd_bad.csv", index=False)
        try: wb.run(t + "/tab.csv", t + "/nd_bad.csv", t, t + "/map.csv", t + "/chk.txt", t + "/c.npy", t + "/d.npy", expected_n=3); assert False
        except ValueError as e: assert "H6(a)" in str(e)
        assert not Path(t, "c.npy").exists() and not Path(t, "d.npy").exists()
        try: wb.run(t + "/tab.csv", t + "/nd.csv", t, t + "/map.csv", t + "/chk.txt", t + "/a.npy", t + "/b.npy", expected_n=3); assert False
        except SystemExit: pass

def test_run():
    with tempfile.TemporaryDirectory() as t:
        n = 120; subs = [str(500000 + i) for i in range(n)]; y = rng.normal(size=n); M = rng.normal(size=(n, 44850)).astype(np.float32)
        M[:, :40] += (0.5 * y[:, None]).astype(np.float32)
        pd.DataFrame({"subject": subs, "sex": rng.choice(["M", "F"], n), "age_band": rng.choice(["22-25", "26-30", "31-35", "36+"], n),
                      "mean_fd_all": rng.uniform(.05, .3, n), "pmat24": rng.integers(8, 25, n), "dccs": y}).to_csv(t + "/tab.csv", index=False)
        np.save(t + "/m.npy", M); Path(t, "chk.txt").write_text(chk_text([t + "/m.npy"]))
        r = rc.run("deconv", t + "/tab.csv", t + "/m.npy", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=n, here=HERE)
        assert r["association_present"] and r["observed"]["r"] > 0.3 and r["ci95_approx"][0] < r["observed"]["r"] < r["ci95_approx"][1]
        assert r["difference_from_benchmark"] == r["observed"]["r"] - 0.145 and r["meta"]["dtype"] == "float32"
        for a in ("deconv", "nodeconv"):
            try: rc.run(a, t + "/tab.csv", t + "/m.npy", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=n, here=HERE); assert False
            except SystemExit: pass
        np.save(t + "/m.npy", M[:, ::-1])
        try: rc.run("nodeconv", t + "/tab.csv", t + "/m.npy", t + "/chk.txt", t + "/o2.json", 20, 2, 1, expected_n=n, here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "o2.json").exists()
        try: rc.run("bogus", t + "/tab.csv", t + "/m.npy", t + "/chk.txt", t + "/o3.json", 20, 2, 1, expected_n=n, here=HERE); assert False
        except SystemExit: pass

if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"): f(); print("ok", k)
    print("tests passed")
