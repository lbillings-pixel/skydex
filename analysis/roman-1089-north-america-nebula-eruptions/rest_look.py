"""what is left as a change after A5, outside halos and crosstalk places, more than 60 arcsec from listed young stars: grouped counts only. usage: rest_look.py <this dir> <data dir>"""
import sys, json, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, sys.argv[1]); from select_k import *
R = sys.argv[2]; U = json.load(open(sys.argv[1] + "/RULES.json")); u, m, x = load(U, R + "/ukidss.parquet", R + "/match")
tm = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(R + "/tmass/s*.csv"))], ignore_index=True); young = pd.read_parquet(R + "/young.parquet"); sig = {e: scatter(x, e, U) for e in (1, 2)}; gaia = pd.read_csv(R + "/gaia_pm50.csv")
dy = cKDTree(xy(young.ra, young.dec)).query(xy(x.ra, x.dec))[0]; clear = halo_mask(x.ra, x.dec, tm, [(4, 300), (5, 100), (6, 60), (7, 45), (8, 30), (9, 25), (10, 15), (11, 12)]); ct = np.any([xtalk_hits(x.ra, x.dec, tm, -10, 11, n, U) for n in range(1, 9)], axis=0); L = []
for e in (1, 2):
    k = x[f"k{e}"]; o = x[f"k{3 - e}"]; st, t = change(x, e, sig[e], U); st = drop_disagreeing(x, st, t, e); q = (dy > 60) & clear & ~ct & k.between(12, 16.5).values & (t != "")
    od = (o - k).abs(); L.append(pd.DataFrame(dict(st=st, tier=t, k=k, hk=x.h - k, cls=x[f"c{e}"], ext=x.ext > .4, other=np.where(o.isna(), "no other epoch", np.where(od < .3, "same within 0.3", np.where(od < 1, "0.3 to 1", "differs by 1 or more"))), roman=np.where(x.s >= FAINT, "no source in 0.6", "source"), exact=(x.y - x.k1 if e == 1 else x.y - x.k2), aper=(x.ya - k), mover=x[f"mv{e}"].notna() | gaia_fast(x, gaia, x[f"y{e}"].fillna(2008), U), ell=x[f"l{e}"], a14=x[f"k{e}a1"] - x[f"k{e}a4"], yr=x[f"y{e}"].round(0)))[q])
D = pd.concat(L); D["shape"] = np.where((D.cls == -1) | (D.cls == -2), "star", np.where(D.cls == 1, "galaxy", "other")) + np.where(D.ext, "/ext", "/point"); C = D[D.st != 0]; print("source-epochs", len(D), "changed", len(C), "up", (C.st > 0).sum())
for t in "AB":
    a, c = D[D.tier == t], C[C.tier == t]; print(f"\n== tier {t}: {len(a)} changed {len(c)}")
    for v in ("shape", "other", "roman", "mover"): print(pd.DataFrame(dict(n=a[v].value_counts(), changed=c[v].value_counts())).fillna(0).astype(int).assign(per1000=lambda z: (1000 * z.changed / z.n).round(2)).to_string())
    print("by shape and other epoch:"); print(pd.crosstab(c["shape"], c.other).to_string()); print("aperture (0.8 arcsec) fainter by: percentiles 10 50 90", np.percentile(c.aper, [10, 50, 90]).round(2), "| K", np.percentile(c.k, [10, 50, 90]).round(2), "| H-K", np.nanpercentile(c.hk, [10, 50, 90]).round(2))
