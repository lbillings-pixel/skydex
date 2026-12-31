"""how bright can Roman F213 catalogue values be trusted? 2MASS stars (quality A in K, more than 60 arcsec from listed young stars, no 2MASS neighbour within 5 arcsec) against the brightest Roman source within 0.6 arcsec, exposure by exposure
usage: bright_look.py <this dir> <data dir>"""
import sys, glob, json, re
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy.spatial import cKDTree
sys.path.insert(0, sys.argv[1]); from select_k import xy, C0
R = sys.argv[2]; t = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(R + "/tmass/s*.csv"))], ignore_index=True).drop_duplicates(["ra", "dec"]); t["k_m"] = pd.to_numeric(t.k_m, errors="coerce"); t = t[t.k_m.notna()].reset_index(drop=True); P = xy(t.ra, t.dec); T = cKDTree(P); young = pd.read_parquet(R + "/young.parquet")
lone = np.array([len(j) for j in T.query_ball_point(P, 5)]) == 1; q = t[lone & (cKDTree(xy(young.ra, young.dec)).query(P)[0] > 60) & t.k_m.between(8, 14) & t.ph_qual.str[2].eq("A")].reset_index(drop=True); L = []
off = {r[0]: (float(r[2]), float(r[3]), float(r[-1])) for f in glob.glob(R + "/match/log_*.csv") for r in [l.rstrip().split(",") for l in open(f)] if len(r) > 5}
for f in sorted(glob.glob(R + "/f213/r01*.parquet"))[::3]:  # every third exposure
    c = pq.read_table(f, columns=["ra", "dec", "ra_psf", "dec_psf", "psf_flux", "aper04_flux", "aper08_flux", "psf_gof", "psf_flags", "image_flags", "warning_flags"]).to_pandas(); c = c[np.isfinite(c.ra) & np.isfinite(c.dec)]
    if Path(f).name not in off: continue
    ox, oy, zp = off[Path(f).name]; pc = xy(c.ra, c.dec); s = q[q.ra.between(c.ra.min() + .003, c.ra.max() - .003) & q.dec.between(c.dec.min() + .002, c.dec.max() - .002)]; tc = cKDTree(pc)
    if not len(s): continue
    # inside the detector: at least 3 catalogue sources in each quadrant within 25 arcsec
    ps = xy(s.ra, s.dec) + [ox, oy]
    for (i, r), J, p in zip(s.iterrows(), tc.query_ball_point(ps, 25), ps):
        v = pc[J] - p
        if len(J) < 12 or min(np.bincount((v[:, 0] > 0) * 2 + (v[:, 1] > 0), minlength=4)) < 2: continue
        d = np.hypot(*v.T); h = np.asarray(J)[d < .6]; z = dict(k=r.k_m, hk=r.h_m - r.k_m if pd.notna(r.h_m) else np.nan, found=len(h) > 0)
        if len(h):
            b = c.iloc[h].sort_values("aper04_flux").iloc[-1]; m = lambda x: 31.4 - 2.5 * np.log10(x) - zp if x > 0 else np.nan; z.update(psf=m(b.psf_flux), a4=m(b.aper04_flux), a8=m(b.aper08_flux), gof=b.psf_gof)
        L.append(z)
D = pd.DataFrame(L); D["bin"] = pd.cut(D.k, [8, 9, 9.5, 10, 10.5, 11, 11.5, 12, 12.5, 13, 14]); D["usable"] = D.psf.notna() & (D.gof <= 1000)
def g(x):
    u = x[x.usable]; e = u.psf - u.k; return pd.Series(dict(n=len(x), source=round(x.found.mean(), 3), usable=round(x.usable.mean(), 3), median=round(e.median(), 3), p5=round(e.quantile(.05), 2), p95=round(e.quantile(.95), 2), within03=round((e.abs() < .3).mean(), 3), too_bright03=round((e < -.3).mean(), 4), gof=round(x.gof.median(), 1), a8_minus_k=round((x.a8 - x.k).median(), 2)))
print(D.groupby("bin", observed=True).apply(g, include_groups=False).to_string())
