import sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_nodeconv as tn, run_nodeconv_variant as nv, qc_nodeconv_fc_relation as fr
import hashlib
def setup(t, n=6):
    subs = [str(400000 + i) for i in range(n)]
    tn.build(t, subs)
    chk = "\n".join(f"{hashlib.sha256((fr.HERE/f).read_bytes()).hexdigest()}  pipeline\\{f}" for f in set(fr.FROZEN + nv.FROZEN)) + "\n"
    Path(t, "chk.txt").write_text(chk)
    nv.run("subset", t, t + "/map.csv", t + "/subj.csv", t + "/chk.txt", t + "/rep.txt", 1, expected_n=n)
    return subs
def test_runs_and_checks():
    with tempfile.TemporaryDirectory() as t:
        setup(t)
        fr.run(t + "/rep_subjects.csv", t, t + "/map.csv", t + "/chk.txt", t + "/fc.txt")
        txt = Path(t, "fc.txt").read_text()
        assert "FC reliability" in txt and "asym SN-DMN" in txt and txt.count("resid") >= 24
        try: fr.run(t + "/rep_subjects.csv", t, t + "/map.csv", t + "/chk.txt", t + "/fc.txt"); assert False
        except SystemExit: pass
def test_tampered_csv_aborts():
    with tempfile.TemporaryDirectory() as t:
        setup(t, 3)
        d = pd.read_csv(t + "/rep_subjects.csv"); d.loc[0, "v_SN_DMN_L1__s1"] += 0.01; d.to_csv(t + "/bad.csv", index=False)
        try: fr.run(t + "/bad.csv", t, t + "/map.csv", t + "/chk.txt", t + "/fc2.txt"); assert False
        except ValueError as e: assert "differs" in str(e)
        assert not Path(t, "fc2.txt").exists()
def test_fc_helpers():
    x = np.random.default_rng(1).normal(size=(2400, 3)); x[:, 1] += 0.7 * x[:, 0]
    assert fr.fisher_fc(x)[("SN", "FPCN")] > 0.5
    r = np.random.default_rng(2); a = r.normal(size=100); y = 4 * a + r.normal(size=100); assert abs(np.corrcoef(fr.resid(y, a), a)[0, 1]) < 1e-9
if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k)
    print("tests passed")
