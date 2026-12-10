"""Overlap check between tiles: selected objects of tile B (std_char.csv) within 2" of ANY paired object of tile A
(pm_objects.parquet), in RA/Dec. Usage: python -I eu_dedupe.py <calA> <raA> <decA> <calB>"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree
a, ra0, de0, b = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
d2r = np.pi / 180
A = pd.read_parquet(os.path.join(a, "pm_objects.parquet"), columns=["ex", "ey"])
xi, eta = np.radians(A.ex / 3600), np.radians(A.ey / 3600); den = np.cos(de0 * d2r) - eta * np.sin(de0 * d2r)
ra = np.degrees(ra0 * d2r + np.arctan2(xi, den)); de = np.degrees(np.arctan2(np.sin(de0 * d2r) + eta * np.cos(de0 * d2r), np.hypot(xi, den)))
xyz = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
S = pd.read_csv(os.path.join(b, "std_char.csv"))
dd, _ = cKDTree(xyz(ra, de)).query(xyz(S.ra.values, S.dec.values))
print(f"{b}: {len(S)} selected; within 2\" of a {a} paired object: {int((np.degrees(dd) * 3600 < 2).sum())}")
