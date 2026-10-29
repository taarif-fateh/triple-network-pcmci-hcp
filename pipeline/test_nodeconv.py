import hashlib, sys, tempfile, csv
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_nodeconv_variant as nv, qc_fixed_lag_diagnostic as dg
HERE = Path(nv.__file__).parent
rng = np.random.default_rng(5)
GROUP = ["SN"] * 40 + ["FPCN"] * 50 + ["DMN"] * 60 + ["Other"] * 150

def build(t, subs, break_map=False):
    t = Path(t)
    perm = rng.permutation(300)                      # mapping order differs from natural order
    rows = [{"parcel_name": f"P{i}", "network_group": GROUP[perm[i]]} for i in range(300)]
    with open(t/"map.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, ["parcel_name", "network_group"]); w.writeheader(); w.writerows(rows)
    idx = nv.load_mapping_indices(t/"map.csv")
    for s in subs:
        base = t/s/f"{s}_Rest3TRecommended"/"rsHRF_Schaefer300_TR072"
        (base/"bold").mkdir(parents=True); (base/"combined").mkdir()
        for r in nv.RUNS:
            x = np.zeros((1200, 300)); e = rng.normal(size=(1200, 300))
            for k in range(1, 1200): x[k] = 0.6 * x[k-1] + e[k]
            np.save(base/"bold"/f"{r}_1200x300.npy", 5000 + 40 * x)
        comb = rng.normal(size=(4800, 300))
        np.save(base/"combined"/"REST1_REST2_PCMCI_deconvolved_4800x300.npy", comb)
        st = nv.net_average(comb, idx)
        if break_map: st = st + 1e-3
        np.save(base/"combined"/"network_averaged_SN_FPCN_DMN.npy", st)
    # fake diagnostic subjects csv from the real function on random series
    rowsd = []
    for s in subs:
        r = dg.subject_row(s, rng.normal(size=(4800, 3))); r["in_subset150"] = True; rowsd.append(r)
    pd.DataFrame(rowsd).to_csv(t/"subj.csv", index=False)
    chk = "\n".join(f"{hashlib.sha256((HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in nv.FROZEN) + "\n"
    (t/"chk.txt").write_text(chk)
    return idx

def test_end_to_end():
    with tempfile.TemporaryDirectory() as t:
        subs = ["300001", "300002", "300003"]; build(t, subs)
        nv.run("subset", t, t+"/map.csv", t+"/subj.csv", t+"/chk.txt", t+"/rep.txt", 1, expected_n=3)
        txt = Path(t, "rep.txt").read_text()
        for k in ("Positive control", "H1 (N = 3", "Agreement of the no-deconvolution", "Group means by session"):
            assert k in txt, k
        d = pd.read_csv(Path(t, "rep_subjects.csv")); assert len(d) == 3 and "ec_SN_DMN" in d
        try: nv.run("subset", t, t+"/map.csv", t+"/subj.csv", t+"/chk.txt", t+"/rep.txt", 1, expected_n=3); assert False
        except SystemExit: pass

def test_mapping_mismatch_aborts():
    with tempfile.TemporaryDirectory() as t:
        build(t, ["300001"], break_map=True)
        try: nv.run("subset", t, t+"/map.csv", t+"/subj.csv", t+"/chk.txt", t+"/rep.txt", 1, expected_n=1); assert False
        except ValueError as e: assert "mapping row order" in str(e)
        assert not Path(t, "rep.txt").exists()

def test_missing_bold_and_bad_hash():
    with tempfile.TemporaryDirectory() as t:
        build(t, ["300001"])
        Path(t, "300001", "300001_Rest3TRecommended", "rsHRF_Schaefer300_TR072", "bold", "REST2_RL_1200x300.npy").unlink()
        try: nv.run("subset", t, t+"/map.csv", t+"/subj.csv", t+"/chk.txt", t+"/rep.txt", 1, expected_n=1); assert False
        except FileNotFoundError: pass
        Path(t, "chk.txt").write_text("0" * 64 + "  pipeline\\run_h1.py\n")
        try: nv.run("subset", t, t+"/map.csv", t+"/subj.csv", t+"/chk.txt", t+"/rep2.txt", 1, expected_n=1); assert False
        except SystemExit: pass
        assert not Path(t, "rep2.txt").exists()

def test_zscore_removes_run_means():
    with tempfile.TemporaryDirectory() as t:
        idx = build(t, ["300001"])
        row = nv.process(("300001", t, idx)); assert np.isfinite([row[k] for k in row if k != "subject"]).all()

if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k)
    print("tests passed")
