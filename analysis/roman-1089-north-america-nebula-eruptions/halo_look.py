"""rate of raw differences and of rule changes by distance from bright stars, stars far from listed young ones; counts only"""
import sys, json, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, sys.argv[1]); from select_k import *
R = sys.argv[2]; U = json.load(open(sys.argv[1] + "/RULES.json")); u, m, x = load(U, R + "/ukidss.parquet", R + "/match")
tm = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(R + "/tmass/s*.csv"))], ignore_index=True); young = pd.read_parquet(R + "/young.parquet"); sig = {e: scatter(x, e, U) for e in (1, 2)}
x["dy_"] = cKDTree(xy(young.ra, young.dec)).query(xy(x.ra, x.dec))[0]; raw = np.zeros(len(x), bool); rule = raw.copy(); use = raw.copy()
for e in (1, 2):
    k = x[f"k{e}"]; ok = (k.between(12, 16.5) & x[f"b{e}"].isin([0, 16, 64, 80])).values; use |= ok; raw |= ok & ((x.y - k).abs() >= 1).values; st, t = change(x, e, sig[e], U); st = drop_disagreeing(x, st, t, e); rule |= ok & (st != 0) & (t != "")
q = (x.dy_ > 60).values & use; x, raw, rule = x[q], raw[q], rule[q]; P = xy(x.ra, x.dec); xt = np.zeros(len(x), bool)
for n in range(1, 9): xt |= xtalk_hits(x.ra, x.dec, tm, -10, 11, n, U)
print("stars", len(x), "| raw 1 mag differences", raw.sum(), "| rule changes", rule.sum(), "| at possible crosstalk places", xt.sum(), "raw", raw[xt].sum(), "rule", rule[xt].sum()); rad = np.r_[0:40:4, 40:100:10, 100:160:20]; lo = -10.; F = np.ones(len(x), bool)
for hi in (4, 5, 6, 7, 8, 9, 10, 11):
    s = tm[(tm.k_m >= lo) & (tm.k_m < hi)]; d = cKDTree(xy(s.ra, s.dec)).query(P)[0]; d = np.where(d < 1, 1e9, d); F &= d > (150 if hi <= 8 else 40); print(f"K {lo:.0f} to {hi}: {len(s)} stars; ring: n, rule changes in 1000 [without crosstalk places], raw in 1000"); lo = hi
    for a, b in zip(rad[:-1], rad[1:]):
        g = (d >= a) & (d < b); c = g & ~xt
        if g.sum() >= 20: print(f"   {a:3d}-{b:3d} {g.sum():6d}  {1000*rule[g].mean():6.2f} [{1000*rule[c].mean():6.2f}]  {1000*raw[g].mean():6.1f}")
print("far from all:", F.sum(), "rule in 1000: %.3f" % (1000 * rule[F].mean()), "without crosstalk places %.3f" % (1000 * rule[F & ~xt].mean()), "raw %.1f" % (1000 * raw[F].mean()))
