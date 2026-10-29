import sys, subprocess, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import qc_group_mean_sessions as g
rng = np.random.default_rng(3)
def make(n=864, shift=0.0):
    d = {"subject": [str(i) for i in range(n)]}
    for s in (1, 2):
        for p in g.PATHS:
            d[f"sel_{p}__s{s}"] = rng.normal(0, .2, n) + (shift if p == "SN_DMN" else 0)
            for l in g.LAGS: d[f"v_{p}_L{l}__s{s}"] = rng.normal(0, .05, n)
    return pd.DataFrame(d)
def test_stats():
    a = g.stat(rng.normal(0.1, 0.2, 864)); assert a["p"] < 1e-6 and a["m"] > 0
    assert np.isnan(g.stat(np.zeros(10))["p"])
def test_build_detects_group_mean():
    out = "\n".join(g.build(make(shift=-0.1)))
    line = [l for l in out.splitlines() if l.startswith("SN_DMN sel")][0]
    assert "same sign yes" in line and "(p " in line and float(line.split("REST1")[1].split()[0]) < -0.08
    assert "hub L1" in out and "asym" in out
def test_cli():
    def call(*a): return subprocess.run([sys.executable, g.__file__, *map(str, a)], capture_output=True, text=True).returncode
    with tempfile.TemporaryDirectory() as t:
        t = Path(t); make().to_csv(t/"a.csv", index=False); make(50).to_csv(t/"b.csv", index=False)
        bad = make(); bad.loc[0, "sel_SN_DMN__s1"] = np.nan; bad.to_csv(t/"c.csv", index=False)
        assert call(t/"a.csv", t/"o.txt") == 0 and (t/"o.txt").exists()
        assert call(t/"a.csv", t/"o.txt") != 0
        assert call(t/"b.csv", t/"o2.txt") != 0 and not (t/"o2.txt").exists()
        assert call(t/"c.csv", t/"o3.txt") != 0 and not (t/"o3.txt").exists()
if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k)
    print("tests passed")
