"""Target-selection blind spot: of F158 sources passing the shape/magnitude/edge/star cuts of o3_targets.py, how many
were dropped because no F087 source lay within 3 px (so no colour), and how many would be recovered at 5 px.
Restricted to the 936 searched cells (rounds 2 and 3). Usage: python -I o3_colourloss.py"""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
PIX, NX, H = 0.056, 5000, 107
cells = sorted(set(pd.read_csv("o3/cells_pick.csv").cell) | set(pd.read_csv("o3/cells_pick3.csv").cell))
n_pass = n3 = n5 = 0; dist = []
for cell in cells:
    try:
        c = pd.read_parquet(f"o3/cat/{cell}_f158.parquet"); g = pd.read_parquet(f"o3/cat/{cell}_f087.parquet", columns=["x_centroid", "y_centroid"])
    except Exception as e: print("missing", cell, e); continue
    c = c[np.isfinite(c.x_centroid) & np.isfinite(c.kron_abmag)]; s = c[c.kron_abmag < 16.0]
    L = c[c.is_extended & (c.kron_abmag > 16.5) & (c.kron_abmag < 20.5) & (c.fluxfrac_radius_50 > 0.25) & (c.fluxfrac_radius_50 < 1.5) & (c.ellipticity < 0.45)
          & (c.x_centroid > H + 5) & (c.x_centroid < NX - H - 5) & (c.y_centroid > H + 5) & (c.y_centroid < NX - H - 5)]
    if len(L) and len(s): L = L[cKDTree(np.c_[s.x_centroid, s.y_centroid]).query(np.c_[L.x_centroid, L.y_centroid])[0] > 20.0 / PIX]
    g = g[np.isfinite(g.x_centroid)]
    if not len(L): continue
    d = cKDTree(np.c_[g.x_centroid, g.y_centroid]).query(np.c_[L.x_centroid, L.y_centroid])[0] if len(g) else np.full(len(L), np.inf)
    n_pass += len(L); n3 += int((d < 3).sum()); n5 += int((d < 5).sum()); dist += list(d[d >= 3])
dist = np.array(dist)
print(f"{len(cells)} cells; sources passing shape/mag/edge/star cuts: {n_pass} (before de-duplication across overlapping cells)")
print(f"with an F087 match < 3 px (kept): {n3} ({n3 / n_pass:.1%}); lost to the 3 px match: {n_pass - n3} ({1 - n3 / n_pass:.1%}); "
      f"of those, within 5 px: {n5 - n3}; quantiles of the lost offsets (px): {np.round(np.quantile(dist, [.1, .5, .9]), 1).tolist() if len(dist) else []}")
