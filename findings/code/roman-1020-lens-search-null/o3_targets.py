"""Lens-galaxy targets for a pixel search: bright, extended, round-ish F158 sources with F087 - F158 colour.

Usage: python -I o3_targets.py <catdir> <out.csv>
All three filters share the sky cell's pixel grid, so colours match by position (within 3 px).
Also reports the HTTP range-request cost: unique 4 MiB lz4 chunks of the data array touched by 214-row stamps.
"""
import glob, os, sys, warnings
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
warnings.filterwarnings("ignore")
catdir, outp = sys.argv[1], sys.argv[2]
PIX, NX, H, CH = 0.056, 5000, 107, 4 * 1024 * 1024
COLS = ["x_centroid", "y_centroid", "ra_centroid", "dec_centroid", "kron_abmag", "is_extended", "ellipticity", "fluxfrac_radius_50", "semimajor"]
rows = []
for cell in sorted({os.path.basename(p).rsplit("_", 1)[0] for p in glob.glob(os.path.join(catdir, "*_f158.parquet"))}):
    try:
        c158 = pd.read_parquet(os.path.join(catdir, f"{cell}_f158.parquet"), columns=COLS)
        c087 = pd.read_parquet(os.path.join(catdir, f"{cell}_f087.parquet"), columns=["x_centroid", "y_centroid", "kron_abmag"])
        c106 = pd.read_parquet(os.path.join(catdir, f"{cell}_f106.parquet"), columns=["x_centroid", "y_centroid", "kron_abmag"])
    except Exception: continue
    c158 = c158[np.isfinite(c158.x_centroid) & np.isfinite(c158.kron_abmag)]
    stars = c158[c158.kron_abmag < 16.0]
    L = c158[c158.is_extended & (c158.kron_abmag > 16.5) & (c158.kron_abmag < 20.5) & (c158.fluxfrac_radius_50 > 0.25) & (c158.fluxfrac_radius_50 < 1.5) & (c158.ellipticity < 0.45)
             & (c158.x_centroid > H + 5) & (c158.x_centroid < NX - H - 5) & (c158.y_centroid > H + 5) & (c158.y_centroid < NX - H - 5)].copy()
    if len(L) and len(stars):
        d, _ = cKDTree(np.c_[stars.x_centroid, stars.y_centroid]).query(np.c_[L.x_centroid, L.y_centroid]); L = L[d > 20.0 / PIX]
    for name, cc in (("m087", c087), ("m106", c106)):
        cc = cc[np.isfinite(cc.x_centroid)]
        if len(cc) == 0 or len(L) == 0: L[name] = np.nan; continue
        d, j = cKDTree(np.c_[cc.x_centroid, cc.y_centroid]).query(np.c_[L.x_centroid, L.y_centroid]); L[name] = np.where(d < 3, cc.kron_abmag.values[j], np.nan)
    L["cell"] = cell; rows.append(L)
T = pd.concat(rows, ignore_index=True).rename(columns={"x_centroid": "x", "y_centroid": "y", "ra_centroid": "ra", "dec_centroid": "dec", "kron_abmag": "m158", "fluxfrac_radius_50": "r50"})
T["c087_158"] = T.m087 - T.m158
T["k"] = (T.ra * 3600).round(0).astype(int).astype(str) + "_" + (T.dec * 3600).round(0).astype(int).astype(str)
T = T.dropna(subset=["c087_158"]).sort_values("m158").drop_duplicates("k")
print(len(T), "bright smooth extended galaxies with colours | m158 quantiles", T.m158.quantile([.1, .5, .9]).round(2).to_dict())
# red sequence: colour above the running median + 0.0 at the same magnitude (keep the redder half), and a floor
med = T.groupby(pd.cut(T.m158, np.arange(16.5, 21, 0.5))).c087_158.transform("median")
print("colour quantiles", T.c087_158.quantile([.1, .25, .5, .75, .9]).round(2).to_dict())
T["red"] = T.c087_158 > np.maximum(med, 0.6)
def cost(S):
    ch = set()
    for r in S.itertuples():
        iy = int(round(r.y)); a, e = (iy - H) * NX * 4, (iy + H + 1) * NX * 4
        for k in range(a // CH, (e - 1) // CH + 1): ch.add((r.cell, k))
    return 3 * len(ch) * 4.2e6 / 1e9
for lab, S in (("all", T), ("red", T[T.red]), ("red m158<20", T[T.red & (T.m158 < 20)]), ("red m158<19.5", T[T.red & (T.m158 < 19.5)])):
    print(f"{lab}: {len(S)} targets, {S.cell.nunique()} cells, ~{cost(S):.0f} GB to transfer")
T.to_csv(outp, index=False)
