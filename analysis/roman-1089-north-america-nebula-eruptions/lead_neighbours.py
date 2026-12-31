"""Is the bright object of 2026 the UKIDSS star, and could neighbours give its SPHEREx light? Offsets in each Roman filter; K light of everything else nearby, in UKIDSS and in Roman F213.
usage: lead_neighbours.py <ukidss.parquet> <f213 dir> <f184 dir> <f106 dir> <ra> <dec> <out csv>"""
import sys, glob, numpy as np, pandas as pd
ra, de = float(sys.argv[5]), float(sys.argv[6]); c = np.cos(np.radians(de)); sep = lambda a, d: np.hypot((a - ra) * c, d - de) * 3600
u = pd.read_parquet(sys.argv[1], columns=["ra", "dec", "j", "h", "k1", "k2", "y1", "y2", "prim", "fs"]); u = u[(u.prim == 0) | (u.prim == u.fs)]; u["sep"] = sep(u.ra, u.dec); n = u[u.sep < 30].sort_values("sep")
s = n.iloc[0]; print(f"UKIDSS star {s.sep:.2f} arcsec from the place given, K {s.k1:.2f} and {s.k2:.2f}"); o = n.iloc[1:]
for r in (6, 9, 12, 20, 30):
    q = o[o.sep < r]; k = np.fmin(q.k1, q.k2).dropna(); print(f"  other UKIDSS sources within {r} arcsec: {len(q)}, together K {-2.5 * np.log10((10 ** (-.4 * k)).sum()):.2f}, brightest {k.min():.2f}" if len(k) else f"  other UKIDSS sources within {r} arcsec: none")
L = []
for b, d, zp in (("F213", sys.argv[2], 31.4), ("F184", sys.argv[3], 31.4), ("F106", sys.argv[4], 31.4)):
    for f in sorted(glob.glob(d + "/r01*.parquet")):
        t = pd.read_parquet(f, columns=["ra", "dec", "psf_flux", "aper08_flux", "warning_flags"]); t = t[np.isfinite(t.ra + t.dec)]; t["sep"] = sep(t.ra, t.dec); q = t[t.sep < 15]
        if len(q) and t.sep.min() < 5: L.append(q.assign(band=b, exposure=f.replace("\\", "/").split("/")[-1].split(".")[0], ab=zp - 2.5 * np.log10(q.psf_flux.where(q.psf_flux > 0)), ab08=zp - 2.5 * np.log10(q.aper08_flux.where(q.aper08_flux > 0)), dx=(q.ra - s.ra) * c * 3600, dy=(q.dec - s.dec) * 3600))
n2 = n.assign(band="UKIDSS K", exposure="", ab=np.nan, ab08=np.nan, warning_flags=np.nan, dx=(n.ra - s.ra) * c * 3600, dy=(n.dec - s.dec) * 3600, kbright=np.fmin(n.k1, n.k2)); A = pd.concat(L); pd.concat([n2, A])[["band", "exposure", "ra", "dec", "dx", "dy", "sep", "ab", "ab08", "warning_flags", "kbright"]].round(5).to_csv(sys.argv[7], index=False)
for (b, e), q in A.groupby(["band", "exposure"]):
    m = q[np.hypot(q.dx, q.dy) < .6].sort_values("ab").head(1); o = q[np.hypot(q.dx, q.dy) > 1.0].ab08; print(b, e, "| at the star:", m[["dx", "dy", "ab", "ab08", "warning_flags"]].round(3).values.tolist(), "| others 1 to 15 arcsec: brightest AB", round(o.min(), 2), "all together", round(-2.5 * np.log10((10 ** (-.4 * o.dropna())).sum()), 2), "n", len(o))
