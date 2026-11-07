import hashlib, json, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_nodeconv as tn, run_nodeconv_variant as nv, run_fourier_variant as fv, run_fourier_h3 as fh, fourier_deconv as fd, calibrate_fourier as cf
import qc_fixed_lag_diagnostic as dg
HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(71)
tn.GROUP = ["SN"] * 39 + ["FPCN"] * 48 + ["DMN"] * 58 + ["Other"] * 155

def chk_text(t, extra=()):
    names = set(fv.FROZEN) | {"analysis_core.py", "permutation_driver.py", "run_h6a_h3.py", "run_h1.py"}
    L = [f"{hashlib.sha256((HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in sorted(names)]
    L += [f"{hashlib.sha256(Path(p).read_bytes()).hexdigest()}  E:\\x\\{Path(p).name}" for p in extra]
    return "\n".join(L) + "\n"

def fixtures(t, subs):
    tn.build(t, subs)
    for s in subs:
        h = Path(t, s, f"{s}_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "hrf"); h.mkdir()
        for r in nv.RUNS:
            r_ = np.random.default_rng([int(s), len(r)]); np.save(h / f"{r}_effective_hrf.npy", np.column_stack([cf.synth_hrf(r_) for _ in range(300)]))
    Path(t, "rho.json").write_text(json.dumps({"rho": 0.1}))
    Path(t, "chk.txt").write_text(chk_text(t, [t + "/rho.json"]))

def go(t, mode, n, out, **k):
    return fv.run(mode, t, t + "/map.csv", t + "/subj.csv", t + "/rho.json", t + "/chk.txt", t + f"/{out}", 1, expected_n=n, **k)

def test_subset_and_all_and_guards():
    with tempfile.TemporaryDirectory() as t:
        subs = [str(300000 + i) for i in range(3)]; fixtures(t, subs)
        sc = pd.read_csv(t + "/subj.csv", dtype={"subject": str}); sc["in_subset150"] = [True, True, False]; sc.to_csv(t + "/subj.csv", index=False)
        go(t, "subset", 2, "sub.txt", here=HERE)
        d = pd.read_csv(t + "/sub_subjects.csv", dtype={"subject": str}); assert list(d.subject) == subs[:2]
        assert all(c in d.columns for c in ["ec_SN_FPCN", "ec_DMN_FPCN", "fc_SN_FPCN", "fc_FPCN_DMN", "fc_SN_DMN", "corr_wiener_SN", "sel_SN_DMN__s1", "v_SN_DMN_L1__s2"])
        txt = Path(t, "sub.txt").read_text(); assert "Fourier deconvolution" in txt and "Wiener deconvolution (primary)" in txt and "rho = 0.1" in txt
        # the series is the documented chain: deconvolve each run/parcel, concatenate, average the mapped parcels
        s = subs[0]; base = Path(t, s, f"{s}_Rest3TRecommended", "rsHRF_Schaefer300_TR072"); idx = nv.load_mapping_indices(t + "/map.csv")
        x = fv.fourier_series(base, 0.1); parts = []
        for r in nv.RUNS:
            parts.append(fd.fourier_deconv_matrix(np.load(base / "bold" / f"{r}_1200x300.npy"), np.load(base / "hrf" / f"{r}_effective_hrf.npy"), 0.1))
        assert np.array_equal(x, np.vstack(parts)); net = nv.net_average(x, idx)
        assert np.isclose(d.loc[0, "fc_SN_FPCN"], np.arctanh(np.corrcoef(net[:, 0], net[:, 1])[0, 1]))
        go(t, "all", 3, "all.txt", here=HERE); assert len(pd.read_csv(t + "/all_subjects.csv")) == 3
        try: go(t, "all", 3, "all.txt", here=HERE); assert False
        except SystemExit: pass
        Path(t, "rho.json").write_text(json.dumps({"rho": 0.3}))                      # changed after hashing
        try: go(t, "all", 3, "all2.txt", here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "all2.txt").exists()
    with tempfile.TemporaryDirectory() as t:                                           # broken mapping stops the run
        subs = [str(300000 + i) for i in range(2)]; tn.build(t, subs, break_map=True)
        for s in subs:
            h = Path(t, s, f"{s}_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "hrf"); h.mkdir()
            for r in nv.RUNS: np.save(h / f"{r}_effective_hrf.npy", np.column_stack([cf.synth_hrf(rng) for _ in range(300)]))
        Path(t, "rho.json").write_text(json.dumps({"rho": 0.1})); Path(t, "chk.txt").write_text(chk_text(t, [t + "/rho.json"]))
        try: go(t, "all", 2, "x.txt", here=HERE); assert False
        except ValueError as e: assert "mapping" in str(e)
        assert not Path(t, "x.txt").exists()

def test_missing_hrf_stops():
    with tempfile.TemporaryDirectory() as t:
        subs = [str(300000 + i) for i in range(2)]; fixtures(t, subs)
        Path(t, subs[1], f"{subs[1]}_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "hrf", "REST2_RL_effective_hrf.npy").unlink()
        try: go(t, "all", 2, "x.txt", here=HERE); assert False
        except FileNotFoundError: pass
        assert not Path(t, "x.txt").exists()

def test_fourier_h3():
    with tempfile.TemporaryDirectory() as t:
        n = 120; subs = [str(100000 + i) for i in range(n)]; ec = rng.normal(size=(n, 6)); fc = rng.normal(size=(n, 3)); y = rng.normal(size=n) + 1.5 * ec[:, 1]
        pd.DataFrame({"subject": subs, "sex": rng.choice(["M", "F"], n), "age_band": rng.choice(["22-25", "26-30", "31-35", "36+"], n),
                      "mean_fd_all": rng.uniform(.05, .3, n), "pmat24": rng.integers(8, 25, n), "dccs": y}).to_csv(t + "/tab.csv", index=False)
        pd.DataFrame({"subject": subs, **{f"fc_{p}": fc[:, i] for i, p in enumerate(fh.FC_ORDER)}, **{f"ec_{p}": ec[:, i] for i, p in enumerate(fh.EC_ORDER)}}).to_csv(t + "/f.csv", index=False)
        Path(t, "chk.txt").write_text(chk_text(t, [t + "/f.csv"]))
        r = fh.run(t + "/tab.csv", t + "/f.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=n, here=HERE)
        assert r["analyses"]["outliers_included"]["observed"]["delta"] > 0.02 and "fourier_h3_pass" in r["decision"]
        try: fh.run(t + "/tab.csv", t + "/f.csv", t + "/chk.txt", t + "/o.json", 20, 2, 1, expected_n=n, here=HERE); assert False
        except SystemExit: pass
        Path(t, "f.csv").write_text(Path(t, "f.csv").read_text() + " ")
        try: fh.run(t + "/tab.csv", t + "/f.csv", t + "/chk.txt", t + "/o2.json", 20, 2, 1, expected_n=n, here=HERE); assert False
        except SystemExit: pass
        assert not Path(t, "o2.json").exists()

if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"): f(); print("ok", k)
    print("tests passed")
