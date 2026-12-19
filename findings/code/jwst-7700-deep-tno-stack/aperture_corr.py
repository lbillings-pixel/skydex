"""Aperture correction: PSF-fit magnitude (as used for every quoted magnitude) minus magnitude in a 40-pixel (1.2 arcsec) radius, on isolated stars of the static images.

usage: aperture_corr.py <proc_dir> <out.json>
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_links import phot  # noqa: E402

proc, out = sys.argv[1:3]; V = []
for d in ("nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"):
    s = np.load(f"{proc}/{d}_static.npy").astype(float); e = np.load(f"{proc}/{d}_epsf.npy").astype(float); sm = ndi.gaussian_filter(np.nan_to_num(s), 0.8); gy, gx = np.mgrid[-60:61, -60:61]; R = np.hypot(gy, gx)
    for y, x in zip(*np.nonzero((sm == ndi.maximum_filter(sm, 41)) & (sm > 2) & (sm < 400))):
        if not (70 < y < 2026 and 70 < x < 2026):
            continue
        c = s[y - 60:y + 61, x - 60:x + 61]
        if np.isnan(c).any():
            continue
        bg = np.median(c[(R > 45) & (R < 60)]); c = c - bg; f = {q: c[R < q].sum() for q in (2, 5, 20, 40)}
        if f[2] / f[5] < 0.7 or not 1 <= f[40] / f[20] <= 1.06:              # compact, and nothing else inside 40 pixels
            continue
        best = max((phot(c, 1.0, 60 + a, 60 + b, e) for a in np.arange(-0.5, 0.51, 0.1) for b in np.arange(-0.5, 0.51, 0.1)), key=lambda m: m[0] / max(m[1], 1e-9) ** 0.5)
        V.append([d, float(2.5 * np.log10(f[40] / (best[0] / best[1])))])
v = np.array([a for _, a in V]); S = dict(n=len(v), median=float(np.median(v)), scatter=float(1.4826 * np.median(np.abs(v - np.median(v)))), err=float(1.4826 * np.median(np.abs(v - np.median(v))) / len(v) ** 0.5 * 1.25)); json.dump(dict(summary=S, stars=V), open(out, "w")); print(S)
