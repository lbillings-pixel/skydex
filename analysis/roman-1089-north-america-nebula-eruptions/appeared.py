"""'Appeared' sources of the opened list: does UKIDSS (any epoch or frame set, K, or J and H) or 2MASS already show the star? usage: appeared.py <this dir> <data dir> <out csv>"""
import sys, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, sys.argv[1]); from select_k import xy
R = sys.argv[2]; E = pd.read_csv(R + "/list_opened.csv"); a = E[E.kind == "appeared"].copy().reset_index(drop=True); t = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(R + "/tmass/s*.csv"))], ignore_index=True).drop_duplicates(["ra", "dec"]); t["k_m"] = pd.to_numeric(t.k_m, errors="coerce"); u = pd.read_parquet(R + "/ukidss.parquet", columns=["ra", "dec", "k1", "k2", "b1", "b2", "c1", "c2", "j", "h", "fs", "y1", "y2"])
P = xy(a.ra, a.dec); T, Tu = cKDTree(xy(t.ra, t.dec)), cKDTree(xy(u.ra, u.dec)); L = []
for p, k, J, M in zip(P, a.k26, Tu.query_ball_point(P, 1.0), T.query_ball_point(P, 1.2)):
    v = np.r_[u.k1.values[J], u.k2.values[J]]; y = np.r_[u.y1.values[J], u.y2.values[J]]; g = np.isfinite(v); v, y = v[g], y[g]; km = t.k_m.values[M]; km = km[np.isfinite(km)]
    b = np.argmin(abs(v - k)) if len(v) else None; near = u.iloc[Tu.query(p)[1]]; L.append(dict(uk_n=len(v), uk_dk=k - v[b] if len(v) else np.nan, uk_year=y[b] if len(v) else np.nan, jh=bool(len(J) and np.isfinite(u.j.values[J]).any() and np.isfinite(u.h.values[J]).any()), tm_dk=k - km[np.argmin(abs(km - k))] if len(km) else np.nan, du=Tu.query(p)[0]))
a = a.join(pd.DataFrame(L)); uk, tm = a.uk_dk.abs() < 1, a.tm_dk.abs() < 1; a["seen_before"] = np.where(uk & tm, "UKIDSS other epoch and 2MASS", np.where(uk, "UKIDSS other epoch", np.where(tm, "2MASS", np.where(a.uk_n > 0, "UKIDSS other epoch, 1 mag or more different", np.where(a.jh, "UKIDSS J and H only", ""))))); a.to_csv(sys.argv[3], index=False)
print(a.seen_before.replace("", "nowhere").value_counts().to_string()); n = a[a.seen_before.isin(["", "UKIDSS J and H only", "UKIDSS other epoch, 1 mag or more different"])]; print(n[["id", "ra", "dec", "k26", "n", "ext", "gof", "epoch", "uk_n", "uk_dk", "uk_year", "tm_dk", "du", "seen_before"]].round(3).to_string())
