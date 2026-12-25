"""Bright sources of the Spitzer catalogue of Khan et al. 2015 (J/ApJS/219/42) in the Webb mosaics of December 2026, blurred to Spitzer's resolution (1.7 arcsec): the flux seen by each telescope.
The median difference is the offset used by spitzer_level.py. Same steps as the exploratory script behind blend.txt; written after the second final review so that verify.py can recompute the offset.
usage: spitzer_field.py <data dir with jwst/> <khan2015_field.tsv> <out.csv>"""
import csv, math, sys
from pathlib import Path
import numpy as np
from scipy import ndimage
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mos  # noqa: E402
L = [l.split("\t") for l in open(sys.argv[2], encoding="utf8", errors="replace").read().splitlines() if l and not l.startswith("#")]; h = [q.strip() for q in L[0]]; K = [[q.strip() for q in l] for l in L[3:] if len(l) == len(h)]
col = lambda n: np.array([float(r[h.index(n)]) if r[h.index(n)] else np.nan for r in K])
m33 = np.array([r[h.index("Gal")] == "M33" for r in K]); ra, de = col("RAJ2000"), col("DEJ2000"); out = []
def beamflux(im, m, x, y, fw):
    """Height above the local ring (3-7 arcsec) in the blurred image, times the beam area (Jy)."""
    s = fw / 2.355 / m.scale; q = int(7.5 / m.scale) + int(4 * s); ix, iy = int(round(x)), int(round(y)); x0, y0 = max(ix - q, 0), max(iy - q, 0); c = np.array(im[y0:iy + q + 1, x0:ix + q + 1], float)
    if c.size == 0 or np.isfinite(c).mean() < .95: return np.nan
    c = np.where(np.isfinite(c), c, np.nanmedian(c)); b = ndimage.gaussian_filter(c, s); yy, xx = np.mgrid[:c.shape[0], :c.shape[1]]; r = np.hypot(xx - (x - x0), yy - (y - y0)) * m.scale
    return (b[r < .4].max() - np.median(b[(r > 3) & (r < 7)])) * 2 * math.pi * s * s * m.jy
for name, z, wb in (("3.6mag", 280.9, "f360m"), ("4.5mag", 179.7, "f430m")):
    S = z * 10 ** (-.4 * col(name)) * 1e3
    for t in mos.TILES:
        m = mos.Mosaic(sys.argv[1], t, wb); x, y = m.wcs.all_world2pix(ra, de, 0)
        for i in np.nonzero(m33 & np.isfinite(S) & (S > .3) & (x > 200) & (y > 200) & (x < m.shape[1] - 200) & (y < m.shape[0] - 200))[0]:
            w = beamflux(m.im, m, x[i], y[i], 1.7) * 1e3
            if np.isfinite(w): out.append((name[:3], t, f"{ra[i]:.5f}", f"{de[i]:.5f}", f"{S[i]:.4f}", f"{w:.4f}"))
with open(sys.argv[3], "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow("micron field ra dec spitzer_mJy webb_mJy".split()); w.writerows(out)
for b in ("3.6", "4.5"):
    q = np.array([2.5 * math.log10(float(r[4]) / max(float(r[5]), 1e-4)) for r in out if r[0] == b]); print(b, len(q), "bright sources, median Spitzer/Webb", round(float(np.median(q)), 3), "scatter", round(1.4826 * float(np.median(abs(q - np.median(q)))), 3))
