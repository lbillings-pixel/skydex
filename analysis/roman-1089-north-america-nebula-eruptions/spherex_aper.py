"""second measure of the SPHEREx K brightness, without any fit: light in a 2 pixel (12 arcsec) radius minus a ring of 4 to 7 pixels, star against one steady neighbour in the same exposure.
usage: spherex_aper.py <dir of spherex_k.py for the star> <ra> <dec> <neighbour ra> <neighbour dec> <neighbour K>"""
import sys, glob, csv, numpy as np
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
D = Path(sys.argv[1]); ra, de, ra2, de2, K2 = map(float, sys.argv[2:7]); T = {(r["obs"], r["kind"], round(float(r["k2mass"]), 2)): r for r in csv.DictReader(open(D / "spherex_k.csv"))}; o = []
def ap(im, bad, x, y):
    J, I = np.indices(im.shape); r = np.hypot(I - x, J - y); a = r <= 2; g = (r >= 4) & (r <= 7) & ~bad; return np.nan if bad[a].any() or g.sum() < 40 or not (3 < x < im.shape[1] - 4 and 3 < y < im.shape[0] - 4) else im[a].sum() - a.sum() * np.median(im[g])
for f in sorted(D.glob("*.fits")):
    s = [r for (ob, kd, k), r in T.items() if ob == f.stem and kd == "star" and r.get("K")]; c = [r for (ob, kd, k), r in T.items() if ob == f.stem and kd == "control" and abs(k - K2) < .02 and r.get("K")]
    if not s or not c: continue
    h = fits.open(f); im = h["IMAGE"].data - h["ZODI"].data; fg = h["FLAGS"].data; bad = ~np.isfinite(im) | (fg & ((1 << 1) | (1 << 2) | (1 << 6) | (1 << 7) | (1 << 11)) != 0); w = WCS(h["IMAGE"].header); (x, y), (x2, y2) = w.all_world2pix([[ra, de], [ra2, de2]], 0); a, b = ap(im, bad, x, y), ap(im, bad, x2, y2)
    if np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0: o.append((float(s[0]["year"]), float(s[0]["wl"]), K2 - 2.5 * np.log10(a / b), float(s[0]["K"])))
o = np.array(o); print("exposures with both stars clean:", len(o)); print("aperture K median", round(float(np.median(o[:, 2])), 2), "scatter", round(float(o[:, 2].std(ddof=1)), 2), "| fit K in the same exposures", round(float(np.median(o[:, 3])), 2), "| median difference", round(float(np.median(o[:, 2] - o[:, 3])), 2))
for r in o: print("  %.3f  %.3f micron  aperture %.2f  fit %.2f" % tuple(r))
