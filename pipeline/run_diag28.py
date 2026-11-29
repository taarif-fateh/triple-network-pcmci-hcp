"""Run-join diagnostic for the Wiener network series. Post hoc, outcome-blind.

Reads only the `subject` column of --subjects and each subject's stored
network_averaged_SN_FPCN_DMN.npy (4800 x 3; columns SN, FPCN, DMN; runs LR, RL, LR, RL).

Arms (per session: REST1 = rows 0-2399, REST2 = rows 2400-4799):
  A  as frozen: two runs joined, lag windows cross the join
  B  each run mean-removed, then joined      (isolates a step in run means)
  C  each run mean-removed, runs passed to tigramite as separate datasets
     (no lag window crosses the join)
B vs C differ only in the handling of the join.

Run from the repository root:
  python run_diag28.py --root E:\\HCP --subjects docs\\analysis_table_864_fc.csv
Add --limit 10 for a trial (no reproduction check, separate output name).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import argparse, csv, hashlib, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from tigramite import data_processing as pp
from tigramite.pcmci import PCMCI
from tigramite.independence_tests.parcorr import ParCorr

NET = ["SN", "FPCN", "DMN"]
CROSS = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
ALPHA = 1 - (1 - 0.01) ** (1 / 5)
# selected-coefficient retest r, wiener|U, N = 864 (diag27_all_report.txt, 3 decimals)
RECORDED = [0.026, -0.034, -0.070, 0.038, 0.005, 0.007]
ARMS = "ABC"

def pcmci(frame):
    r = PCMCI(dataframe=frame, cond_ind_test=ParCorr(significance="analytic"),
              verbosity=0).run_pcmci(tau_min=1, tau_max=5, pc_alpha=None)
    v, p = r["val_matrix"], r["p_matrix"]
    sel = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            k = 1 + int(np.argmin(p[i, j, 1:6]))
            sel[i, j] = v[i, j, k] if p[i, j, k] < ALPHA else 0.0
    return v[:, :, 1:6].copy(), sel

def one(job):
    sub, path = job
    x = np.load(path)
    if x.shape != (4800, 3) or not np.isfinite(x).all():
        raise ValueError(f"{sub}: bad array {x.shape}")
    out = {a: [] for a in ARMS}
    for s0 in (0, 2400):
        runs = [x[s0:s0 + 1200].astype(float), x[s0 + 1200:s0 + 2400].astype(float)]
        dm = [r - r.mean(0) for r in runs]
        frames = {"A": pp.DataFrame(np.vstack(runs)),
                  "B": pp.DataFrame(np.vstack(dm)),
                  "C": pp.DataFrame({0: dm[0], 1: dm[1]}, analysis_mode="multiple")}
        for a in ARMS:
            out[a].append(pcmci(frames[a]))
    return sub, out

def corr(a, b):
    return np.nan if a.std() == 0 or b.std() == 0 else float(np.corrcoef(a, b)[0, 1])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--subjects", required=True)
    ap.add_argument("--out", default="docs")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    with open(a.subjects, newline="", encoding="utf-8-sig") as f:
        subs = [row["subject"] for row in csv.DictReader(f)]
    if len(set(subs)) != len(subs) or (not a.limit and len(subs) != 864):
        sys.exit(f"expected 864 unique subjects, got {len(subs)}")
    if a.limit:
        subs = subs[:a.limit]
    tag = f"trial{a.limit}" if a.limit else "all"
    rep = Path(a.out) / f"diag28_{tag}_report.txt"
    tab = Path(a.out) / f"diag28_{tag}_subjects.csv"
    if rep.exists() or tab.exists():
        sys.exit("output exists; not overwriting")
    jobs = []
    for s in subs:
        hits = list((Path(a.root) / s).rglob("network_averaged_SN_FPCN_DMN.npy"))
        if len(hits) != 1:
            sys.exit(f"{s}: expected 1 network file, found {len(hits)}")
        jobs.append((s, str(hits[0])))
    with Pool(a.workers) as pool:
        res = pool.map(one, jobs, chunksize=1)

    sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    L = [f"Run-join diagnostic, Wiener network series, N = {len(res)}", f"Script SHA-256: {sha}", ""]
    M = {}
    for arm in ARMS:
        raw = np.array([[res[n][1][arm][s][0] for s in (0, 1)] for n in range(len(res))])  # n,s,i,j,lag
        sel = np.array([[res[n][1][arm][s][1] for s in (0, 1)] for n in range(len(res))])
        rs = [corr(sel[:, 0, i, j], sel[:, 1, i, j]) for i, j in CROSS]
        M[arm] = float(np.nanmean(rs))
        if arm == "A" and not a.limit:
            diff = max(abs(x - y) for x, y in zip(rs, RECORDED))
            if not diff <= 0.0006:
                sys.exit(f"REPRODUCTION FAILED (max diff {diff:.4f}); nothing written")
            L += [f"Reproduction of wiener|U, arm A: max diff {diff:.4f} PASS", ""]
        L.append(f"[arm {arm}] mean selected-coefficient retest r {M[arm]:+.3f}")
        for (i, j), r in zip(CROSS, rs):
            L.append(f"  {NET[i]}->{NET[j]}: r {r:+.3f}")
        nz = np.mean([sel[:, :, i, j] != 0 for i, j in CROSS])
        L.append(f"  share of selected cross coefficients nonzero: {nz:.3f}")
        for lag in range(5):
            sd = np.mean([raw[:, :, i, j, lag].std(ddof=1) for i, j in CROSS])
            rt = np.nanmean([corr(raw[:, 0, i, j, lag], raw[:, 1, i, j, lag]) for i, j in CROSS])
            big = np.mean([np.abs(raw[:, :, i, j, lag]) > 0.5 for i, j in CROSS])
            L.append(f"  lag {lag+1} cross MCI: SD {sd:.3f}, retest r {rt:+.3f}, share |v|>0.5 {big:.3f}")
        ar = np.concatenate([raw[:, :, i, i, 0].ravel() for i in range(3)])
        q = np.percentile(ar, [5, 50, 95])
        rt = [corr(raw[:, 0, i, i, 0], raw[:, 1, i, i, 0]) for i in range(3)]
        L.append("  AR lag-1 p5/p50/p95: " + " / ".join(f"{v:.3f}" for v in q)
                 + "; retest r SN, FPCN, DMN: " + ", ".join(f"{v:+.3f}" for v in rt))
        L.append("")
    if M["B"] < 0.05 and M["C"] >= 0.15:
        label = "J1: removing join-crossing windows restores reliability"
    elif M["C"] < 0.05:
        label = "J2: removing join-crossing windows does not restore reliability (read SD and nonzero share separately)"
    else:
        label = "J3: other / partial (report all arm values)"
    L.append("Label (descriptive cut points 0.05 and 0.15, as in 15.27): " + label)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    with open(tab, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["subject", "arm", "session", "source", "target", "selected"] + [f"mci_L{k}" for k in range(1, 6)])
        for sub, o in res:
            for arm in ARMS:
                for s in (0, 1):
                    for i in range(3):
                        for j in range(3):
                            w.writerow([sub, arm, s + 1, NET[i], NET[j], o[arm][s][1][i, j], *o[arm][s][0][i, j]])
    rep.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

if __name__ == "__main__":
    main()
