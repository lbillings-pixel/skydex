"""Photometry bias on injected moving objects (true AB 26-28.5 before the aperture correction), stationary PSF against trailed PSF. usage: trail_check.py <proc_dir> <det> <out.json>
Uses the one difference cube of injected objects that was kept (300 objects on one detector)."""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_links import TEXP, phot  # noqa: E402

warnings.filterwarnings("ignore"); proc, det, out = sys.argv[1:4]; m = json.load(open(f"{proc}/{det}_inj_meta.json")); D = np.load(f"{proc}/{det}_inj_diff.npy", mmap_mode="r"); ep = np.load(f"{proc}/{det}_epsf.npy").astype(float); var = m["var"]; I = json.load(open(f"{proc}/{det}_inject.json"))
w = WCS(fits.getheader(f"{proc}/../cal/{m['files'][0]}", "SCI"), naxis=2); mj = np.array(m["mjd"]); B = [[], []]
for o in I:
    if not 26 <= o["mag"] < 28.5:
        continue
    x, y = w.all_world2pix(o["ra"], o["dec"], 0); x, y = x + m["pad"], y + m["pad"]
    for e in range(3):
        k = np.arange(16 * e, 16 * e + 16); dx, dy = (np.gradient(c[k], mj[k]) * TEXP for c in (x, y))
        for i, t in enumerate((False, True)):
            M = np.array([phot(D[j], var[j], x[j], y[j], ep, trail=(float(a), float(b)) if t else (0.0, 0.0)) for j, a, b in zip(k, dx, dy)]); f = M[:, 0].sum() / max(M[:, 1].sum(), 1e-9); B[i].append(m["zp"] - 2.5 * np.log10(f) - o["mag"] if f > 0 and (M[:, 1] > 0).sum() >= 7 else np.nan)
B = np.array(B); B = B[:, np.isfinite(B).all(0)]; R = dict(n=B.shape[1], stationary=float(np.median(B[0])), trailed=float(np.median(B[1])), scatter=float(1.4826 * np.median(np.abs(B[1] - np.median(B[1]))))); json.dump(R, open(out, "w")); print(R)
