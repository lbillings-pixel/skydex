"""stars that became too bright for Roman F213: UKIDSS K 11.5 to 16.5 without a valid F213 value, looked up in F184 (expected F184 from UKIDSS H and K, fitted on ordinary stars).
usage: too_bright.py <states.parquet> <f184 dir> <out csv>"""
import sys, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
C0 = np.cos(np.radians(44.3)); xy = lambda r, d: np.c_[np.asarray(r) * C0 * 3600, np.asarray(d) * 3600]
X = pd.read_parquet(sys.argv[1], columns=["sid", "ra", "dec", "h", "bh", "k1", "k2", "b1", "b2", "c1", "c2", "y1", "y2", "n", "s", "y", "dyoung", "clear", "xt", "mover", "st1", "st2", "t1", "t2", "prime"]); X = X[X.prime].reset_index(drop=True)
good = X.b1.isin([0, 16, 64, 80]) | X.b2.isin([0, 16, 64, 80]); k = np.fmin(X.k1, X.k2); X = X[good & k.between(11.5, 16.5)].reset_index(drop=True); X["kmin"], X["kmax"] = np.fmin(X.k1, X.k2), np.fmax(X.k1, X.k2)
X["bad213"] = (X.n == 0) | (X.s >= 25) | ~np.isfinite(X.y); T = cKDTree(xy(X.ra, X.dec)); L = []
for f in sorted(glob.glob(sys.argv[2] + "/r01*.parquet")):
    t = pd.read_parquet(f, columns=["ra", "dec", "psf_flux", "aper04_flux", "aper08_flux", "warning_flags"]); t = t[np.isfinite(t.ra + t.dec)]; d, i = T.query(xy(t.ra, t.dec), distance_upper_bound=.6); m = np.isfinite(d)
    L.append(pd.DataFrame(dict(i=i[m], d=d[m], psf=t.psf_flux.values[m], a4=t.aper04_flux.values[m], a8=t.aper08_flux.values[m], fl=t.warning_flags.values[m])))
A = pd.concat(L); A["m"] = 31.4 - 2.5 * np.log10(A.psf.where(A.psf > 0)); A["ma"] = 31.4 - 2.5 * np.log10(A.a8.where(A.a8 > 0)); g = A.groupby("i"); X["f184"], X["f184a"], X["n184"], X["sat"] = g.m.median(), g.ma.median(), g.size(), g.fl.max(); X["hk"] = X.h - X.kmin
o = X[~X.bad213 & (X.st1 == 0) & (X.st2 == 0) & X.k1.notna() & X.k2.notna() & X.f184.notna() & X.hk.between(0, 4) & X.kmin.between(13, 16) & X.clear]; F = np.c_[np.ones(len(o)), o.hk]; p = np.linalg.lstsq(F, o.f184 - o.kmin, rcond=None)[0]; r = o.f184 - o.kmin - F @ p; print("ordinary stars", len(o), "fit F184(AB) = K +", p.round(3), "x (1, H-K); scatter", round(1.4826 * np.median(abs(r - np.median(r))), 3), "| beyond 1 mag brighter", int((r < -1).sum()), "of", len(o))
X["d184"] = X.f184 - X.kmin - p[0] - p[1] * X.hk.fillna(X.hk.median()); X["d184a"] = X.f184a - X.kmin - p[0] - p[1] * X.hk.fillna(X.hk.median())
B = X[X.bad213]; print("UKIDSS stars K 11.5-16.5:", len(X), "| without a valid F213 value", len(B), "| of these in F184", int(B.n184.notna().sum()), "| clear of halos", int(B.clear.sum())); C = B[(B.d184 < -1) | (B.d184a < -1)]; print("brighter by 1 mag or more in F184 (psf or aperture):", len(C), "| clear", int(C.clear.sum()), "| within 1 arcsec of a listed young star", int((C.dyoung < 1).sum()), "| K >= 12:", int((C.kmin >= 12).sum()))
C.to_csv(sys.argv[3], index=False); print(C[(C.dyoung < 1) | C.clear].sort_values("d184").drop(columns=["bh", "prime", "sid", "t1", "t2"]).round(3).head(45).to_string())
Q = C[C.clear & (C.b1 == 0) & (C.b2 == 0) & C.k1.notna() & C.k2.notna() & (C.sat > 0)]; print("clear of halos, both UKIDSS epochs without any error bit, saturated in F184:", len(Q)); print(Q[["ra", "dec", "h", "k1", "k2", "f184", "f184a", "d184", "d184a", "dyoung"]].round(4).to_string())
