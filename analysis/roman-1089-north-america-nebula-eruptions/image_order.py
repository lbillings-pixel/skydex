"""amendment A9: (1) the Gaia motion rule of the pre-registration at Roman's date, for the whole main list; (2) which stars get images.
usage: image_order.py <list_main.csv> <gaia_pm50.csv> <class.csv> <ukidss.parquet> <out movers csv> <out image list csv> <out not looked at csv>"""
import sys, numpy as np, pandas as pd
M, g, cl, u = pd.read_csv(sys.argv[1]), pd.read_csv(sys.argv[2]), pd.read_csv(sys.argv[3]), pd.read_parquet(sys.argv[4], columns=["ra", "dec", "y1", "y2"])
C0 = np.cos(np.radians(44.3)); PM, ROMAN, MAXN, SEP = 100., 2026.96, 60, .6
g = g[np.hypot(g.pmra, g.pmdec) > PM].reset_index(drop=True); pm = np.hypot(g.pmra, g.pmdec)
def near(ra, de, year):
    dt = year - g.ref_epoch; s = np.hypot((g.ra + g.pmra * dt / 3.6e6 / np.cos(np.radians(g.dec)) - ra) * C0, g.dec + g.pmdec * dt / 3.6e6 - de) * 3600; i = s.idxmin(); return s[i], pm[i], g.source_id[i]
o = []
for r in M.itertuples():
    j = np.argmin(np.hypot((u.ra.values - r.ra) * C0, u.dec.values - r.dec)); best = min((near(r.ra, r.dec, y) + (y,) for y in (ROMAN, u.y1.values[j], u.y2.values[j]) if np.isfinite(y)), key=lambda q: q[0])
    if best[0] < SEP: o.append(dict(id=r.id, ra=r.ra, dec=r.dec, kind=r.kind, tier=r.tier, k26=r.k26, gaia=best[2], pm_mas_yr=round(best[1], 1), sep_arcsec=round(best[0], 3), year=round(best[3], 2)))
V = pd.DataFrame(o); V.to_csv(sys.argv[5], index=False); print("main list", len(M), "| fast Gaia stars:", len(V), V.kind.value_counts().to_dict(), "| motions", V.pm_mas_yr.min(), "to", V.pm_mas_yr.max(), "mas/yr | largest offset", V.sep_arcsec.max())
E = M[~M.id.isin(V.id)].merge(cl[["id", "class"]], on="id", how="left"); assert E["class"].notna().all(); young = E["class"] == "likely young"; point = (E.kind == "appeared") & (E.ext <= .5) & ~young
E["why"] = np.where(young, "likely young", np.where(point, "appeared, point source", "")); a = E[young].sort_values(["tier", "id"]); b = E[point].sort_values("k26"); L = pd.concat([a, b]).head(MAXN); L.to_csv(sys.argv[6], index=False); N = E[~E.id.isin(L.id)]; N.to_csv(sys.argv[7], index=False)
print("left", len(E), "| likely young", int(young.sum()), "| appeared point sources", int(point.sum()), "| images for", len(L), L.why.value_counts().to_dict(), "| not looked at", len(N), N.groupby(["kind", "tier"]).size().to_dict())
