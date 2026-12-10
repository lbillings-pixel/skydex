"""Known-object test (eu/PLAN.md): our Euclid+Roman proper motions vs Gaia DR3 for stars in common.
Gaia positions propagated from 2016.0 to the Euclid reference epoch with Gaia PMs, matched to our objects within 0.3".
Our (pmx, pmy) are tangent-plane motions in a galaxy frame (absolute); compared to (pmra*, pmdec).
Usage: python -I eu_gaia.py <caldir> <gaia.csv> <ra0> <dec0> <ref_mjd>"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree

cd, gf, RA0, DE0, MJD = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
F = pd.read_parquet(os.path.join(cd, "pm_objects.parquet"))
G = pd.read_csv(gf)
G = G[np.isfinite(G.pmra)].copy()
dt = (2000.0 + (MJD - 51544.5) / 365.25) - 2016.0
dec = G.dec + G.pmdec * dt / 3.6e6; ra = G.ra + G.pmra * dt / 3.6e6 / np.cos(np.radians(G.dec))
d2r = np.pi / 180
a, d, a0, d0 = ra * d2r, dec * d2r, RA0 * d2r, DE0 * d2r
c = np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a - a0)
G["x"] = np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600; G["y"] = np.degrees((np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a - a0)) / c) * 3600
t = cKDTree(np.c_[F.ex, F.ey]); dd, j = t.query(np.c_[G.x, G.y], distance_upper_bound=0.3)
ok = np.isfinite(dd)
M = G[ok].copy().reset_index(drop=True); M = M.join(F.iloc[j[ok]].reset_index(drop=True), rsuffix="_o"); M["sep"] = dd[ok]
M["dx"] = M.pmx - M.pmra; M["dy"] = M.pmy - M.pmdec
M["zx"] = M.dx / np.hypot(M.spmx, M.pmra_error); M["zy"] = M.dy / np.hypot(M.spmy, M.pmdec_error)
M.to_csv(os.path.join(cd, "gaia_compare.csv"), index=False)
print(f"Gaia stars with PM in the catalogue area matched: {len(M)} (Gaia rows with PM {len(G)})")
for lo, hi in ((15, 17), (17, 18), (18, 19), (19, 20), (20, 21)):
    s = M[(M.phot_g_mean_mag >= lo) & (M.phot_g_mean_mag < hi) & (M.ruwe < 1.4)]
    if len(s) < 5: continue
    mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
    print(f"G {lo}-{hi}: n {len(s):4d}  median d(pmra*,pmdec) {s.dx.median():+.2f} {s.dy.median():+.2f} mas/yr  "
          f"robust scatter {mad(s.dx):.2f} {mad(s.dy):.2f}  our formal {s.spm.median():.2f}  Gaia err {s.pmra_error.median():.2f}  "
          f"robust z-scatter {mad(s.zx):.2f} {mad(s.zy):.2f}  Euclid-only vs Gaia scatter {mad(s.pmex - s.pmra):.2f} {mad(s.pmey - s.pmdec):.2f}")
