"""Gaia DR4 check of the selected movers. Fetches gaiadr4.gaia_source in a 0.45 deg cone around each tile centre (ESA
archive TAP; coordinates only are sent; cached to <cache>), propagates each mover's position from our reference epoch
(MJD 60544.13) back to the DR4 epoch with OUR proper motion, matches within 1", and compares proper motions where DR4 has
them. Usage: python -I eu_gaia4.py <cache_dir> <caldir>:<ra0>:<dec0> [...]"""
import sys, os, io, urllib.parse, urllib.request, numpy as np, pandas as pd
from scipy.spatial import cKDTree
U = "https://gea.esac.esa.int/tap-server/tap/sync"
COLS = ("source_id, ra, dec, ref_epoch, pmra, pmdec, pmra_error, pmdec_error, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, "
        "astrometric_params, unreliable_astrometry, classprob_dsc_combmod_quasar, classprob_dsc_combmod_star, classprob_dsc_combmod_galaxy")
cache = sys.argv[1]; os.makedirs(cache, exist_ok=True)
xyz = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
ALL = []
for arg in sys.argv[2:]:
    cd, ra0, de0 = arg.split(":"); f = os.path.join(cache, f"dr4_{float(ra0):.3f}_{float(de0):.3f}.csv")
    if not os.path.exists(f):
        q = f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra0},{de0},0.45))"
        d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
        open(f, "wb").write(urllib.request.urlopen(U, d, timeout=600).read())
    D = pd.read_csv(f); S = pd.read_csv(os.path.join(cd, "std_char.csv"))
    dt = (60544.13 - 51544.5) / 365.25 + 2000.0 - D.ref_epoch.iloc[0]
    ra_b = S.ra - S.pm5x / 3.6e6 / np.cos(np.radians(S.dec)) * dt; de_b = S.dec - S.pm5y / 3.6e6 * dt
    dd, ii = cKDTree(xyz(D.ra.values, D.dec.values)).query(xyz(ra_b.values, de_b.values))
    sep = np.degrees(dd) * 3600; m = sep < 1.0
    M = D.iloc[ii].reset_index(drop=True).add_prefix("d4_"); M["d4_sep"] = sep; M[~m] = np.nan
    S = pd.concat([S.reset_index(drop=True), M], axis=1); S["tile"] = cd
    S["blue12"] = (S.vis_j < 0.5) & (S.mvis >= 21) & (S.mvis < 25.5); ALL.append(S)
    print(f"{cd}: DR4 sources in cone {len(D)} (G max {D.phot_g_mean_mag.max():.2f}); movers {len(S)}; matched within 1\" {int(m.sum())}; "
          f"with DR4 PM {int((m & S.d4_pmra.notna()).sum())}")
S = pd.concat(ALL, ignore_index=True); h = S[S.d4_pmra.notna()]
dx, dy = h.pm5x - h.d4_pmra, h.pm5y - h.d4_pmdec; z = np.maximum(np.abs(dx), np.abs(dy)) / np.hypot(h.seff, np.hypot(h.d4_pmra_error, h.d4_pmdec_error))
print(f"all movers with DR4 PM: {len(h)}; ours - DR4 median {np.median(dx):+.2f} {np.median(dy):+.2f}; robust scatter {1.4826 * np.median(np.abs(dx - np.median(dx))):.2f} {1.4826 * np.median(np.abs(dy - np.median(dy))):.2f}; "
      f"max |diff| {np.hypot(dx, dy).max():.1f}; worst axis > 3 sigma (ours+DR4 errors): {int((z > 3).sum())}")
nd3 = S.g_pmra.isna(); print(f"movers without a DR3 PM: {int(nd3.sum())}; with a DR4 PM: {int((nd3 & S.d4_pmra.notna()).sum())}; matched to a DR4 source without PM: {int((nd3 & S.d4_source_id.notna() & S.d4_pmra.isna()).sum())}")
B = S[S.blue12].sort_values("mvis")
print("the 12 blue candidates:")
print(B[["ra", "dec", "mvis", "vis_j", "pm5x", "pm5y", "seff", "d4_source_id", "d4_sep", "d4_phot_g_mean_mag", "d4_bp_rp", "d4_pmra", "d4_pmdec", "d4_pmra_error", "d4_pmdec_error", "d4_parallax", "d4_parallax_error", "d4_unreliable_astrometry", "d4_classprob_dsc_combmod_quasar"]].round(3).to_string(index=False))
S[["tile", "ra", "dec", "d4_source_id", "d4_sep", "d4_phot_g_mean_mag", "d4_pmra", "d4_pmdec", "d4_pmra_error", "d4_pmdec_error", "d4_parallax", "d4_parallax_error", "d4_unreliable_astrometry"]].to_csv(os.path.join(cache, "movers_dr4.csv"), index=False)
print("movers without a DR3 PM that have a DR4 PM:")
n = S[nd3 & S.d4_pmra.notna()]
print(n[["tile", "ra", "dec", "mvis", "vis_j", "pm5x", "pm5y", "seff", "d4_phot_g_mean_mag", "d4_pmra", "d4_pmdec", "d4_pmra_error", "d4_pmdec_error", "d4_parallax", "d4_parallax_error", "d4_ruwe", "d4_unreliable_astrometry"]].round(2).to_string(index=False))
print("movers whose PM disagrees with DR4 by > 3 sigma on an axis:")
o = h[z > 3]
print(o[["tile", "ra", "dec", "mvis", "pm5x", "pm5y", "seff", "rchi5", "g_pmra", "g_pmdec", "d4_pmra", "d4_pmdec", "d4_pmra_error", "d4_pmdec_error", "d4_ruwe", "d4_unreliable_astrometry", "d4_sep"]].round(2).to_string(index=False))
G3 = pd.read_csv(os.path.join(os.path.dirname(cache.rstrip("/")) or ".", "gaia_1042.csv"))
for arg in sys.argv[2:]:
    cd, ra0, de0 = arg.split(":"); ra0, de0 = float(ra0), float(de0)
    c = np.degrees(np.arccos(np.clip(xyz(G3.ra.values, G3.dec.values) @ xyz(np.array([ra0]), np.array([de0])).T, -1, 1))).ravel()
    print(f"completeness check {cd}: Gaia DR3 sources in the same 0.45 deg cone: {int((c < 0.45).sum())}")
