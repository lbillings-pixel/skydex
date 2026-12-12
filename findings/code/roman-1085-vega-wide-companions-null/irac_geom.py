"""Geometry only (no photometry): IRAC ch2 mosaic frame coverage at each vetted object's Roman position (stationary)
and at its position for a comoving object at the mosaic epoch; and the Gaia stars with PM > 30 mas/yr covered, as
motion positive controls.

Usage: uv run --no-sync python tools/irac_geom.py data/spitzer/mos outputs/phaseD/vetting/positions.csv data/gaia/gaia_dr3_vega_027.csv outputs/phaseD
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

PMRA, PMDEC, EP = 200.94, 286.23, 2026.93


def mosaics(mdir):
    out = {}
    for f in glob.glob(os.path.join(mdir, "*.fits")):
        aor = re.search(r"SPITZER_I2_(\d+)_", f).group(1)
        kind = re.search(r"_(maic|mcov|munc|mmsk)\.fits$", f).group(1)
        out.setdefault(aor, {})[kind] = f
    return out


def epoch(h):
    for k in ("MJDMEAN", "MJD_OBS"):
        if k in h:
            return Time(h[k], format="mjd").decimalyear
    return Time(h["DATE_OBS"]).decimalyear


def comoving(ra, dec, t):
    dt = t - EP
    return ra + PMRA * dt / 3.6e6 / np.cos(np.radians(dec)), dec + PMDEC * dt / 3.6e6


def main():
    mdir, pos, gaia, out = sys.argv[1:5]
    P = pd.read_csv(pos).set_index("vid")
    ga = pd.read_csv(gaia)
    hp = ga[np.hypot(ga.pmra.fillna(0), ga.pmdec.fillna(0)) > 30]
    rows = []
    for aor, d in sorted(mosaics(mdir).items()):
        h = fits.getheader(d["maic"])
        w = WCS(h)
        cov = fits.getdata(d["mcov"])
        t = epoch(h)
        rec = dict(aor=aor, epoch=round(t, 3))
        for v in P.index:
            ra, dec = P.loc[v, "ra"], P.loc[v, "dec"]
            for lab, (a, b) in (("stat", (ra, dec)), ("comov", comoving(ra, dec, t))):
                x, y = w.all_world2pix(a, b, 0)
                xi, yi = int(round(float(x))), int(round(float(y)))
                ok = 0 <= yi < cov.shape[0] and 0 <= xi < cov.shape[1]
                rec[f"{v}_{lab}"] = int(cov[yi, xi]) if ok else -1
        xs, ys = w.all_world2pix(hp.ra.values, hp.dec.values, 0)
        inn = (xs > 10) & (ys > 10) & (xs < cov.shape[1] - 10) & (ys < cov.shape[0] - 10)
        rec["hiPM_covered"] = int(sum(cov[int(y), int(x)] > 0 for x, y in zip(xs[inn], ys[inn])))
        rows.append(rec)
    R = pd.DataFrame(rows).sort_values("epoch")
    R.to_csv(os.path.join(out, "irac_geom.csv"), index=False)
    print(R.to_string(index=False))


if __name__ == "__main__":
    main()
