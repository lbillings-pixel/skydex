"""Characterise the standard-branch selection (std_final.csv): RA/Dec at the Euclid reference epoch; Gaia DR3 counterpart
(<= 1", any source; PM and parallax if present) and CatWISE2020 (<= 2"); colours; reduced proper motion H_VIS; parallax
with an empirical error (k_plx and zero-point from Gaia stars G 18-21, RUWE < 1.4, computed here).
Usage: python -I eu_char.py <caldir> <gaia.csv> <catwise.csv> <ra0> <dec0> <ref_mjd>  -> <caldir>/std_char.csv"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree

cd, gf, cf, RA0, DE0, MJD = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v)))
S = pd.read_csv(os.path.join(cd, "std_final.csv"))
d2r = np.pi / 180
def untan(x, y):
    xi, eta = np.radians(x / 3600), np.radians(y / 3600); a0, d0 = RA0 * d2r, DE0 * d2r
    den = np.cos(d0) - eta * np.sin(d0)
    return np.degrees(a0 + np.arctan2(xi, den)) % 360, np.degrees(np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den)))
def tan(ra, dec):
    a, d, a0, d0 = np.radians(ra), np.radians(dec), RA0 * d2r, DE0 * d2r
    c = np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a - a0)
    return np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600, np.degrees((np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a - a0)) / c) * 3600
S["ra"], S["dec"] = untan(S.ex.values, S.ey.values)
ep = 2000.0 + (MJD - 51544.5) / 365.25
# parallax calibration from Gaia stars
M = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))[["rid", "cid", "parallax", "parallax_error", "phot_g_mean_mag", "ruwe"]]
M = M.merge(pd.read_parquet(os.path.join(cd, "plx_objects.parquet"))[["rid", "cid", "plx", "splx"]], on=["rid", "cid"])
M = M[(M.ruwe < 1.4) & (M.phot_g_mean_mag >= 18) & (M.phot_g_mean_mag < 21)]
zp = np.median(M.plx - M.parallax); kp = mad((M.plx - M.parallax - zp) / np.hypot(M.splx, M.parallax_error))
print(f"parallax: zero-point (ours - Gaia) {zp:+.2f} mas, error inflation {kp:.2f} (n {len(M)})")
S["plx_c"] = S.plx - zp; S["splx_e"] = kp * S.splx; S["plx_sig"] = S.plx_c / S.splx_e
# Gaia
G = pd.read_csv(gf); dt = ep - 2016.0
gx, gy = tan(G.ra + G.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(G.dec)), G.dec + G.pmdec.fillna(0) * dt / 3.6e6)
d, j = cKDTree(np.c_[gx, gy]).query(np.c_[S.ex, S.ey], distance_upper_bound=1.0); ok = np.isfinite(d)
for c in ("source_id", "phot_g_mean_mag", "pmra", "pmdec", "parallax", "parallax_error", "ruwe"):
    S["g_" + c] = np.where(ok, G[c].values[np.minimum(j, len(G) - 1)], np.nan)
S["g_sep"] = np.where(ok, d, np.nan)
# CatWISE (positions moved with their own PM from epoch 2015.4)
C = pd.read_csv(cf); dc = ep - 2015.4
cx, cy = tan(C.ra + C.pmra.fillna(0) * dc / 3600 / np.cos(np.radians(C.dec)), C.dec + C.pmdec.fillna(0) * dc / 3600)
d, j = cKDTree(np.c_[cx, cy]).query(np.c_[S.ex, S.ey], distance_upper_bound=2.0); ok = np.isfinite(d)
for c in ("source_name", "w1mpro", "w2mpro", "pmra", "pmdec", "sigpmra"):
    S["cw_" + c] = np.where(ok, C[c].values[np.minimum(j, len(C) - 1)], np.nan)
S["cw_sep"] = np.where(ok, d, np.nan)
S["vis_j"] = S.mvis - S.mj; S["j_h"] = S.mj - S.mh; S["Hvis"] = S.mvis + 5 * np.log10(S.p5 / 1000) + 5
S["vtan_if_plx"] = np.where(S.plx_sig >= 3, 4.74 * S.p5 / S.plx_c, np.nan)
S.to_csv(os.path.join(cd, "std_char.csv"), index=False)
hasg = np.isfinite(S.g_pmra)
print(f"selected {len(S)}: Gaia PM {hasg.sum()}, Gaia source without PM {(S.g_source_id.notna() & ~hasg).sum()}, no Gaia source {S.g_source_id.isna().sum()}; CatWISE {S.cw_source_name.notna().sum()}")
g = S[hasg]
print(f"Gaia-PM subset: ours-Gaia median {np.median(g.pm5x - g.g_pmra):+.2f} {np.median(g.pm5y - g.g_pmdec):+.2f}, scatter {mad(g.pm5x - g.g_pmra):.2f} {mad(g.pm5y - g.g_pmdec):.2f}, "
      f"max |diff| {np.hypot(g.pm5x - g.g_pmra, g.pm5y - g.g_pmdec).max():.1f} mas/yr")
N = S[~hasg]
print(f"no Gaia PM: {len(N)}; VIS {np.nanmin(N.mvis):.2f}-{np.nanmax(N.mvis):.2f}; PM {N.p5.min():.0f}-{N.p5.max():.0f} mas/yr; parallax >= 3 sigma: {(N.plx_sig >= 3).sum()}")
pd.set_option("display.width", 280)
cols = ["ra", "dec", "p5", "seff", "pe5", "plx_c", "splx_e", "mvis", "mj", "mh", "vis_j", "j_h", "m_f062", "m_f146", "m_f184", "Hvis", "rchi5", "g_phot_g_mean_mag", "cw_w1mpro", "cw_w2mpro"]
print(N.sort_values("p5", ascending=False)[cols].round(2).to_string())
