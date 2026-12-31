"""where do rule changes among stars far from listed young ones and from bright stars come from? grouped counts only"""
import sys, json, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, sys.argv[1]); from select_k import *
R = sys.argv[2]; U = json.load(open(sys.argv[1] + "/RULES.json")); u, m, x = load(U, R + "/ukidss.parquet", R + "/match")
tm = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(R + "/tmass/s*.csv"))], ignore_index=True); young = pd.read_parquet(R + "/young.parquet"); sig = {e: scatter(x, e, U) for e in (1, 2)}
dy = cKDTree(xy(young.ra, young.dec)).query(xy(x.ra, x.dec))[0]; clear = halo_mask(x.ra, x.dec, tm, [(4, 150), (5, 100), (6, 60), (7, 45), (8, 30), (9, 25), (10, 15), (11, 12)]); xt = np.zeros(len(x), bool)
for n in range(1, 9): xt |= xtalk_hits(x.ra, x.dec, tm, -10, 11, n, U)
L = []
for e in (1, 2):
    k = x[f"k{e}"]; st, t = change(x, e, sig[e], U); st = drop_disagreeing(x, st, t, e); q = (dy > 60) & clear & ~xt & k.between(12, 16.5).values & (t != ""); o = 3 - e
    L.append(pd.DataFrame(dict(e=e, fs=x.fs[q], year=x[f"y{e}"][q].round(1), k=k[q], st=st[q], t=t[q], jh=(x.j - x.h)[q], hk=(x.h - k)[q], other=(x[f"k{o}"] - k)[q], none=(x.s >= FAINT)[q], ynone=(x.y >= FAINT)[q], mv=x[f"mv{e}"].notna()[q], n=x.n[q], prim=((x.prim == 0) | (x.prim == x.fs))[q], dif=(x.y - k)[q])))
D = pd.concat(L); D["ch"] = D.st != 0; r = lambda g: pd.Series(dict(n=len(g), changed=int(g.ch.sum()), per1000=round(1000 * g.ch.mean(), 2), up=int((g.st > 0).sum()), down=int((g.st < 0).sum())))
print(r(D).to_dict())
for c, b in (("t", None), ("year", None), ("k", [12, 13, 14, 15, 15.5, 16, 16.5]), ("prim", None), ("n", None)): print(D.groupby(pd.cut(D[c], b) if b else D[c]).apply(r, include_groups=False).to_string())
C = D[D.ch]; print("down: no Roman source at all", int((C.st[C.none] < 0).sum()), "| nothing within 2 arcsec", int((C.ynone).sum()), "| mover partner", int(C.mv.sum()), "| of", len(C)); o = C.other.abs(); print("other K epoch: none", int(o.isna().sum()), "| agrees with this one within 0.3", int((o < .3).sum()), "| 0.3 to 1", int(o.between(.3, 1).sum()), "| differs by more than 1", int((o > 1).sum()))
print("J or H missing among changed", int((C.jh.isna()).sum()), "H-K median", round(C.hk.median(), 2)); f = D.groupby(["fs", "e"]).apply(r, include_groups=False); f = f[f.n > 300].sort_values("per1000"); print("frame sets: rate per 1000, percentiles 5 25 50 75 95 100:", np.percentile(f.per1000, [5, 25, 50, 75, 95, 100]).round(2)); print(f.tail(12).to_string())
print("\n== shape of the changed ones")
A = x.loc[D.index].reset_index(drop=True); D = D.reset_index(drop=True); D["uclass"] = np.where(D.e == 1, A.c1, A.c2); D["ext"] = A.ext.round(1).values; D["gof"] = A.gof.values; D["a14"] = np.where(D.e == 1, A.k1a1 - A.k1a4, A.k2a1 - A.k2a4)
for c in ("uclass", "ext"): print(D.groupby(c).apply(r, include_groups=False).to_string())
print(pd.crosstab([D.uclass, D.ext > .4], D.ch).to_string()); g = D[(D.k > 15.5)]; print("K 15.5 to 16.5: fit quality median changed %.1f, unchanged %.1f; aperture 1 minus 4 changed %.2f, unchanged %.2f" % (g.gof[g.ch].median(), g.gof[~g.ch].median(), g.a14[g.ch].median(), g.a14[~g.ch].median()))
s = D[(D.uclass == -1) & (D.ext < .5)]; print("stars in both surveys:", r(s).to_dict()); print(s.groupby("t").apply(r, include_groups=False).to_string()); print("their colour: H-K median changed", s.hk[s.ch].median())
