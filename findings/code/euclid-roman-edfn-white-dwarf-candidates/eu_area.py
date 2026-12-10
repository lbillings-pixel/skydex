"""Effective search area of the pilot: 20" cells with (a) Roman objects seen on >= 2 nights (>= 3 such objects in the cell)
and (b) Euclid detections in >= 5 distinct 30-day windows spanning >= 1.0 yr (high-motion branch), or >= 8 stacks (standard).
Usage: python -I eu_area.py <caldir>"""
import sys, os, numpy as np, pandas as pd
cd = sys.argv[1]; cell = 20.0
E = pd.read_parquet(os.path.join(cd, "euc_det.parquet"), columns=["xa", "ya", "t", "stack"])
RO = pd.read_parquet(os.path.join(cd, "rom_objects.parquet"))
E = E[np.isfinite(E.xa)]
E["i"] = np.floor(E.xa / cell).astype(int); E["j"] = np.floor(E.ya / cell).astype(int); E["w"] = np.floor((E.t - E.t.min()) / 30).astype(int)
S = E.drop_duplicates(["i", "j", "stack"])
g = S.groupby(["i", "j"])
C = pd.DataFrame({"nst": g.size(), "nwin": g.w.nunique(), "span": (g.t.max() - g.t.min()) / 365.25})
R = RO[RO.rnights >= 2]
rc = pd.Series(1, index=pd.MultiIndex.from_arrays([np.floor(R.rx / cell).astype(int), np.floor(R.ry / cell).astype(int)])).groupby(level=[0, 1]).size()
C["rom"] = rc.reindex(C.index).fillna(0) >= 3
a = cell ** 2 / 3600 ** 2
print(f"Euclid tile cells: {len(C)} ({len(C) * a:.3f} deg2); with Roman (>=2 nights): {C.rom.sum()} ({C.rom.sum() * a:.3f} deg2)")
print(f"  high-motion area (Roman & >=5 windows & span >= 1 yr): {(C.rom & (C.nwin >= 5) & (C.span >= 1)).sum() * a:.3f} deg2")
print(f"  standard area (Roman & >= 8 stacks): {(C.rom & (C.nst >= 8)).sum() * a:.3f} deg2")
