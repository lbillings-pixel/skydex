"""Independent earlier epoch from the Legacy Surveys DR9 north (BASS/MzLS images, ~2015-2019): fetch ls_dr9.tractor in each
tile's box (NOIRLab Data Lab TAP; coordinates only), match our point-like targets (Euclid mean position, ~2024.6) to compact
LS sources (PSF/REX, not Gaia-fixed) within 1.5", subtract the median offset of a null set (non-selected targets with
|PM| < 2 sigma_eff and no Gaia match), and project each mover's offset onto its proper-motion direction:
along = offset . (-PM/|PM|) should equal |PM| x dt (dt ~ 5.6-9.6 yr), perp ~ 0.
Usage: python -I eu_ls.py <cache_dir> <caldir>:<ra0>:<dec0> [...]"""
import sys, os, urllib.parse, urllib.request, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
U = "https://datalab.noirlab.edu/tap/sync"; d2r = np.pi / 180
cache = sys.argv[1]; os.makedirs(cache, exist_ok=True)
mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v)))
def untan(x, y, ra0, de0):
    xi, eta = np.radians(x / 3600), np.radians(y / 3600); den = np.cos(de0 * d2r) - eta * np.sin(de0 * d2r)
    return np.degrees(ra0 * d2r + np.arctan2(xi, den)) % 360, np.degrees(np.arctan2(np.sin(de0 * d2r) + eta * np.cos(de0 * d2r), np.hypot(xi, den)))
OUT = []
for arg in sys.argv[2:]:
    cd, ra0, de0 = arg.split(":"); ra0, de0 = float(ra0), float(de0)
    F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], _ = rule(F, k, fl); F = F[targets(F)].copy()
    F["ra"], F["dec"] = untan(F.ex.values, F.ey.values, ra0, de0)
    f = os.path.join(cache, f"ls_dr9e_{ra0:.3f}_{de0:.3f}.csv")
    if not os.path.exists(f):
        q = (f"SELECT ra, dec, ra_ivar, dec_ivar, type, flux_g, flux_r, flux_z, ref_cat, brick_primary, mjd_min, mjd_max FROM ls_dr9.tractor "
             f"WHERE ra BETWEEN {F.ra.min() - 0.01} AND {F.ra.max() + 0.01} AND dec BETWEEN {F.dec.min() - 0.005} AND {F.dec.max() + 0.005}")
        d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "2000000", "QUERY": q}).encode()
        open(f, "wb").write(urllib.request.urlopen(U, d, timeout=900).read())
    L = pd.read_csv(f); L = L[(L.brick_primary.astype(str).str.lower().isin(["1", "true", "t"])) & L.type.isin(["PSF", "REX"]) & L.ref_cat.isna()]
    L["r"] = 22.5 - 2.5 * np.log10(L.flux_r.clip(lower=1e-3)); L["sig"] = np.sqrt(0.5 / L.ra_ivar + 0.5 / L.dec_ivar) * 3600
    cosd = np.cos(np.radians(de0))
    t = cKDTree(np.c_[L.ra.values * cosd, L.dec.values]); dd, ii = t.query(np.c_[F.ra.values * cosd, F.dec.values], distance_upper_bound=1.5 / 3600)
    ok = np.isfinite(dd); F = F[ok].copy(); Lm = L.iloc[ii[ok]]
    F["dx"] = (Lm.ra.values - F.ra.values) * np.cos(np.radians(F.dec.values)) * 3600; F["dy"] = (Lm.dec.values - F.dec.values) * 3600
    F["ls_r"], F["ls_sig"], F["ls_type"] = Lm.r.values, Lm.sig.values, Lm.type.values; F["tile"] = cd
    F["ls_t"] = 2000.0 + ((Lm.mjd_min.values + Lm.mjd_max.values) / 2 - 51544.5) / 365.25; F["ls_tspan"] = (Lm.mjd_max.values - Lm.mjd_min.values) / 365.25
    print(f"{cd}: LS compact non-Gaia sources {len(L)}; targets matched within 1.5\": {len(F)}")
    OUT.append(F)
F = pd.concat(OUT, ignore_index=True)
gaia = F.gaia.fillna(-1).astype("int64").between(0, 2**62)  # matched to a Gaia source in our catalogue
N = F[~F.sel & (F.p5 < 2 * F.seff) & ~gaia]
ox, oy = np.median(N.dx), np.median(N.dy); F["dx"] -= ox; F["dy"] -= oy
print(f"null set (non-selected, |PM| < 2 sigma_eff, no Gaia): n {len(N)}; median offset LS - ours {ox * 1000:+.0f}, {oy * 1000:+.0f} mas (subtracted)")
for lo, hi in ((19, 21), (21, 22), (22, 23), (23, 24), (24, 25.5)):
    b = N[(N.mvis >= lo) & (N.mvis < hi)]
    if len(b) > 10: print(f"   null VIS {lo}-{hi}: n {len(b):4d}  robust scatter per axis {mad(b.dx) * 1000:.0f}, {mad(b.dy) * 1000:.0f} mas  (median LS formal {np.median(b.ls_sig) * 1000:.0f})")
F["pm"] = np.hypot(F.pm5x, F.pm5y); ux, uy = -F.pm5x / F.pm, -F.pm5y / F.pm
F["along"] = F.dx * ux + F.dy * uy; F["perp"] = -F.dx * uy + F.dy * ux; F["dt"] = F.along / (F.pm / 1000)
T_EU = 2000.0 + (60544.13 - 51544.5) / 365.25  # our reference epoch (Euclid mean positions)
F["dt_pred"] = T_EU - F.ls_t; F["ratio"] = F.dt / F.dt_pred  # measured offset / (PM x baseline from LS mjd_min..max midpoint)
def nullsig(v):
    b = N[(N.mvis >= v - 0.75) & (N.mvis < v + 0.75)]; return np.hypot(mad(b.dx), mad(b.dy)) / np.sqrt(2) if len(b) > 10 else np.nan
F["nsig"] = [nullsig(v) for v in F.mvis]
M = F[F.sel & ~gaia].copy(); M["blue12"] = (M.mvis - M.mj < 0.5) & (M.mvis >= 21) & (M.mvis < 25.5)
G = F[F.sel & gaia]
print(f"selected movers matched: {int(F.sel.sum())}; with Gaia (LS non-Gaia-fixed match only): {len(G)}")
for lab, S in (("red movers without Gaia (validation)", M[~M.blue12]), ("the blue candidates", M[M.blue12])):
    z = S.along / S.nsig
    print(f"{lab}: n {len(S)}; median implied dt {np.median(S.dt):.1f} yr (robust scatter {mad(S.dt):.1f}); along > 3 null-sigma: {int((z > 3).sum())}; "
          f"median perp/null-sigma {np.median(np.abs(S.perp / S.nsig)):.2f}; |perp| > 3 null-sigma: {int((np.abs(S.perp / S.nsig) > 3).sum())}")
    ok = np.abs(S.perp / S.nsig) < 3
    print(f"   LS mid-epochs {S.ls_t.min():.1f}-{S.ls_t.max():.1f} (median span {np.median(S.ls_tspan):.1f} yr); baseline to Euclid {S.dt_pred[ok].min():.1f}-{S.dt_pred[ok].max():.1f} yr; "
          f"measured / predicted offset: median {np.median(S.ratio[ok]):.2f} (robust scatter {mad(S.ratio[ok]):.2f}, n {int(ok.sum())})")
print("the blue candidates (offsets in mas, LS minus ours, null offset removed):")
print(M[M.blue12].sort_values("mvis")[["tile", "ra", "dec", "mvis", "ls_r", "ls_type", "pm", "along", "perp", "nsig", "dt", "ls_t", "dt_pred", "ratio"]]
      .assign(along=lambda d: (d.along * 1000).round(0), perp=lambda d: (d.perp * 1000).round(0), nsig=lambda d: (d.nsig * 1000).round(0)).round(2).to_string(index=False))
# per-mover table for the page, plus the nearest LS source of any type for the blue candidates without a compact match
Lall = pd.concat([pd.read_csv(os.path.join(cache, f)) for f in sorted(os.listdir(cache)) if f.startswith("ls_dr9e_")], ignore_index=True)
Lall["r"] = 22.5 - 2.5 * np.log10(Lall.flux_r.clip(lower=1e-3))
M["sig_along"] = M.along / M.nsig; M["sig_perp"] = M.perp / M.nsig
M[["tile", "rid", "cid", "ls_r", "ls_type", "along", "perp", "nsig", "sig_along", "sig_perp", "dt", "ls_t", "dt_pred", "ratio"]].to_csv(os.path.join(cache, "ls_movers.csv"), index=False)
print("blue candidates without a compact LS match within 1.5\" (nearest LS source of any type within 3\"):")
allsel = []
for arg in sys.argv[2:]:
    cd, ra0, de0 = arg.split(":"); S = pd.read_csv(os.path.join(cd, "std_char.csv")); S["tile"] = cd; allsel.append(S)
S = pd.concat(allsel, ignore_index=True); S = S[(S.vis_j < 0.5) & (S.mvis >= 21) & (S.mvis < 25.5)]
S = S.merge(M[["tile", "rid", "cid"]].assign(m=1), on=["tile", "rid", "cid"], how="left")
for r in S[S.m.isna()].itertuples():
    d = np.hypot((Lall.ra - r.ra) * np.cos(np.radians(r.dec)), Lall.dec - r.dec) * 3600; j = d.idxmin()
    print(f"   {r.tile} {r.ra:.6f} {r.dec:+.6f} VIS {r.mvis:.2f}: " + (f"nearest LS {Lall.type[j]} r {Lall.r[j]:.2f} at {d[j]:.2f}\"" if d[j] < 3 else "no LS source within 3\""))
