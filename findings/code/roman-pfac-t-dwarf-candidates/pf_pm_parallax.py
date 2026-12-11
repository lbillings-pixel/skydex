"""Exploratory follow-up of pf_pm.py (2026-12-11): is the candidates' coherent drift on the skycell grid in the
direction parallax would produce over the actual epochs? Predicted drift per mas of parallax uses the Earth's
barycentric position (astropy) at each detection epoch of 261p72x41y66 sid 311, fitted with the same design as
pf_pm.py (zero point per band + common slope); sky -> grid orientation from sources' (ra, dec) vs (x_psf, y_psf).
Also compares candidates with compact sources and galaxies at matched S/N.
Usage: python -I pf_pm_parallax.py pf/pm_all.csv pf/merged12 pf/sources.parquet pf/footers.csv"""
import os, sys
import numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
A = pd.read_csv(sys.argv[1]); mdir, srcf, footf = sys.argv[2:5]
cell, sid = "261p72x41y66", 311
D = pd.read_parquet(os.path.join(mdir, cell + "_det.parquet"))
F = pd.read_csv(footf, dtype={"visit": str}); F["visit"] = F.visit.astype("int64")
F["mjd"] = pd.to_datetime(F.time_mean).map(lambda t: t.to_julian_date() - 2400000.5)
D = D.merge(F[F.skycell == cell][["visit", "filter", "mjd"]], on=["visit", "filter"])
S = pd.read_parquet(srcf, columns=["cell", "sid", "ra", "dec"]); S = S[S.cell == cell]
M = D.groupby("sid")[["x_psf", "y_psf"]].median().join(S.set_index("sid")[["ra", "dec"]], how="inner").dropna()
ra0, dec0 = M.ra.median(), M.dec.median()
xi = (M.ra - ra0) * np.cos(np.radians(dec0)) * 3600 * 1000; eta = (M.dec - dec0) * 3600 * 1000  # mas (east, north)
J = np.c_[np.ones(len(M)), xi, eta]
cx, *_ = np.linalg.lstsq(J, M.x_psf.values, rcond=None); cy, *_ = np.linalg.lstsq(J, M.y_psf.values, rcond=None)
print("grid px per mas: dx/dE %.5f dx/dN %.5f dy/dE %.5f dy/dN %.5f" % (cx[1], cx[2], cy[1], cy[2]))
g = D[(D.sid == sid) & D["filter"].isin(["f106", "f129", "f158", "f184"])]
t = Time(g.mjd.values, format="mjd")
e = get_body_barycentric("earth", t)
X, Y, Z = e.x.to("AU").value, e.y.to("AU").value, e.z.to("AU").value
a, d = np.radians(ra0), np.radians(dec0)
dE = X * np.sin(a) - Y * np.cos(a)                                    # mas per mas of parallax
dN = X * np.cos(a) * np.sin(d) + Y * np.sin(a) * np.sin(d) - Z * np.cos(d)
px, py = cx[1] * dE + cx[2] * dN, cy[1] * dE + cy[2] * dN               # grid px per mas of parallax
bands = sorted(g["filter"].unique()); t0 = g.mjd.mean()
Amat = np.c_[np.stack([(g["filter"] == b).values for b in bands], 1).astype(float), g.mjd.values - t0]
sx = np.linalg.lstsq(Amat, px, rcond=None)[0][-1] * 55 * 365.25; sy = np.linalg.lstsq(Amat, py, rcond=None)[0][-1] * 55 * 365.25
print(f"epochs {len(g)}, MJD {g.mjd.min():.1f}-{g.mjd.max():.1f}: predicted drift per mas of parallax = ({sx:+.2f}, {sy:+.2f}) mas/yr on (x, y)")
c = A[A.kind == "candidate"]
lo, hi = c.snr_med.quantile(0.1), c.snr_med.quantile(0.9)
print(f"S/N-matched ({lo:.0f}-{hi:.0f}) signed medians, mas/yr:")
for k in ("candidate", "compact", "galaxy"):
    x = A[(A.kind == k) & A.snr_med.between(lo, hi)]
    print(f"  {k:9s} n={len(x):6d}  mux {x.mux_my.median():+6.1f}  muy {x.muy_my.median():+6.1f}")
