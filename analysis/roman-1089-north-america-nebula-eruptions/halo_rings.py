"""change rate (rule of A5) by distance from bright stars, each class measured outside the halos of all the other classes and away from crosstalk places; sources more than 60 arcsec from listed young stars; counts only
usage: halo_rings.py <this dir> <data dir>"""
import sys, json, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, sys.argv[1]); from select_k import *
R = sys.argv[2]; U = json.load(open(sys.argv[1] + "/RULES.json")); u, m, x = load(U, R + "/ukidss.parquet", R + "/match")
tm = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(R + "/tmass/s*.csv"))], ignore_index=True); young = pd.read_parquet(R + "/young.parquet"); sig = {e: scatter(x, e, U) for e in (1, 2)}
dy = cKDTree(xy(young.ra, young.dec)).query(xy(x.ra, x.dec))[0]; o = np.zeros(len(x), bool); use = o.copy(); A = o.copy(); red = o.copy()
for e in (1, 2):
    k = x[f"k{e}"]; st, t = change(x, e, sig[e], U); st = drop_disagreeing(x, st, t, e); ok = k.between(12, 16.5).values & (t != ""); use |= ok; o |= ok & (st != 0); A |= ok & (t == "A"); red |= ok & (x.h - k >= .6).values
ct = np.any([xtalk_hits(x.ra, x.dec, tm, -10, 11, n, U) for n in range(1, 9)], axis=0); q = (dy > 60) & use & ~ct; o, A, red = o[q], A[q], red[q]; P = xy(x.ra[q], x.dec[q]); H = [4, 5, 6, 7, 8, 9, 10, 11]; lo = -10.; D = {}
for hi in H:
    s = tm[(tm.k_m >= lo) & (tm.k_m < hi)]; lo = hi; d = cKDTree(xy(s.ra, s.dec)).query(P)[0]; D[hi] = np.where(d < 1, 1e9, d)
g0 = dict(zip(H, (150, 100, 60, 45, 30, 25, 15, 12))); far = np.all([D[h] > (150 if h <= 8 else 40) for h in H], axis=0); out = np.all([D[h] > g0[h] for h in H], axis=0)
print("sources", len(o), "| far", far.sum(), "rate in 1000 %.2f" % (1000 * o[far].mean()), "| outside the first-guess halos", out.sum(), "rate %.2f" % (1000 * o[out].mean()))
for nm, z in (("tier A", A), ("tier B", ~A), ("red", red), ("not red", ~red)): print("   far,", nm, (far & z).sum(), "changed", o[far & z].sum(), "| outside halos", (out & z).sum(), "changed", o[out & z].sum())
rad = np.r_[0:40:4, 40:100:10, 100:220:20]; print("changes in 1000 (number changed / sources), others' halos taken out"); T = {}
for h in H:
    oth = np.all([D[j] > g0[j] for j in H if j != h], axis=0); T[h] = [f"{1000 * o[g].mean():.1f} ({o[g].sum()}/{g.sum()})" if g.sum() else "" for a, b in zip(rad[:-1], rad[1:]) for g in [oth & (D[h] >= a) & (D[h] < b)]]
print(pd.DataFrame(T, index=[f"{a}-{b}" for a, b in zip(rad[:-1], rad[1:])]).rename(columns=lambda c: f"K<{c}").to_string())
