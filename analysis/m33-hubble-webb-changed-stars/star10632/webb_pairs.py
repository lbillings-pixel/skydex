"""Star 10632 against its neighbours in Webb images of two dates (program 2128 in August 2022 or 3436 in January 2024, against 9622 in December 2026).
Every star found in a 24 arcsec box in both images is measured with the same aperture; the star's change is taken relative to the median change of stars of like brightness (at least 0.3 times its earlier flux).
If the finder does not see the star itself in one image, it is measured at its own position ("forced").
usage: webb_pairs.py <loop/tools> <data dir with jwst/, l3_hdrs.json> <phatter csv> <old_hdrs.json> <box dir> <out.csv>"""
import csv, json, math, sys, warnings
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mos  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402
from scipy import ndimage  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
warnings.filterwarnings("ignore")
STAR, HALF = 10632, 12.0  # table row, box half-width in arcsec
AP = {"F150W": (.1, .3, .5), "F335M": (.16, .45, .7), "F770W": (.3, .9, 1.4), "F200W": (.1, .3, .5), "F444W": (.16, .45, .7), "F090W": (.1, .3, .5)}
NEW = {"F150W": "f150w", "F335M": "f360m", "F770W": "f770w", "F200W": "f212n", "F444W": "f430m", "F090W": "f090w"}


def find(c, scale):
    t = np.where(np.isfinite(c), c, np.nanmedian(c)); g = ndimage.gaussian_filter(t, 1.0) - ndimage.median_filter(t, int(1.2 / scale) | 1)
    sd = 1.4826 * np.median(abs(g - np.median(g))); v, u = np.nonzero((g == ndimage.maximum_filter(g, 5)) & (g > 10 * sd))
    k = (u > 30) & (v > 30) & (u < c.shape[1] - 30) & (v < c.shape[0] - 30); return u[k].astype(float), v[k].astype(float)


def phot(c, u, v, scale, ap, centre=True):
    out = []; a, i, o = ap; h = int(o / scale) + 2
    for px, py in zip(u, v):
        for _ in range(5 if centre else 0):
            iy, ix = int(round(py)), int(round(px)); s = c[iy - 3:iy + 4, ix - 3:ix + 4]
            if s.shape != (7, 7): break
            yy, xx = np.mgrid[iy - 3:iy + 4, ix - 3:ix + 4]; w = np.nan_to_num(s - np.nanmin(s)) * np.exp(-.5 * ((xx - px) ** 2 + (yy - py) ** 2) / 1.5 ** 2)
            px, py = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
        iy, ix = int(round(py)), int(round(px)); y0, x0 = max(iy - h, 0), max(ix - h, 0); s = c[y0:iy + h + 1, x0:ix + h + 1]
        yy, xx = np.mgrid[y0:y0 + s.shape[0], x0:x0 + s.shape[1]]; r = np.hypot(xx - px, yy - py) * scale; g = (r >= i) & (r < o) & np.isfinite(s)
        w = np.clip((a - r) / scale + .5, 0, 1); out.append((px, py, np.nansum((s - np.median(s[g])) * w) if g.sum() > 30 else np.nan))
    return np.array(out)


D, _, _ = mos.stars(sys.argv[3]); ra, de = float(D["ra"][STAR]), float(D["dec"][STAR]); cs = np.array([math.cos(math.radians(de)), 1]) * 3600; rows = []
for k, h in json.load(open(sys.argv[4])).items():
    f = Path(sys.argv[5]) / f"box_{ra:.4f}_{k.split('/')[-1][:-5]}.npy"
    if "c1001" in k or h["filt"] not in AP or not f.exists(): continue
    i = [j for j in range(0, len(h["hdr"]), 80) if h["hdr"][j:j + 8] == "END     "][0]; s = fits.Header.fromstring(h["hdr"][(i // 2880 + 1) * 2880:]); w = WCS(s, naxis=2); sc = math.sqrt(s["PIXAR_A2"]); jy = s["PIXAR_SR"] * 1e6
    x, y = w.all_world2pix(ra, de, 0); n = int(HALF / sc); x0, y0 = max(int(x) - n, 0), max(int(y) - n, 0); c = np.load(f)
    for t in mos.TILES:
        m = mos.Mosaic(sys.argv[2], t, NEW[h["filt"]]); X, Y = m.wcs.all_world2pix(ra, de, 0); n = int(HALF / m.scale)
        if not (n / 4 < X < m.shape[1] - n / 4 and n / 4 < Y < m.shape[0] - n / 4): continue
        a0, b0 = max(int(Y) - n, 0), max(int(X) - n, 0); C = np.array(m.im[a0:int(Y) + n, b0:int(X) + n], dtype="f4")
        if np.isfinite(C).mean() < .6 or np.isfinite(c).mean() < .6: continue
        P, Q = phot(c, *find(c, sc), sc, AP[h["filt"]]), phot(C, *find(C, m.scale), m.scale, AP[h["filt"]])
        A = (np.array(w.all_pix2world(P[:, 0] + x0, P[:, 1] + y0, 0)).T - [ra, de]) * cs; B = (np.array(m.wcs.all_pix2world(Q[:, 0] + b0, Q[:, 1] + a0, 0)).T - [ra, de]) * cs
        dd = np.concatenate([A[i] - q for q, i in zip(B, cKDTree(A).query_ball_point(B, .5)) if i]); u = cKDTree(dd); sh = dd[np.argmax([len(z) for z in u.query_ball_point(dd, .05)])]
        e, i = cKDTree(A).query(B + sh, distance_upper_bound=.1); g = np.isfinite(e); old, new, pos = P[i[g], 2] * jy * 1e6, Q[g, 2] * m.jy * 1e6, B[g] + sh
        T = np.argmin(np.hypot(*pos.T)); forced = np.hypot(*pos[T]) > .1
        if forced:  # the star itself: at its earlier centre, shifted into the later image
            q0 = P[np.argmin(np.hypot(*A.T))]; p0 = A[np.argmin(np.hypot(*A.T))]; q1 = m.wcs.all_world2pix(ra + (p0 - sh)[0] / cs[0], de + (p0 - sh)[1] / cs[1], 0)
            old = np.append(old, q0[2] * jy * 1e6); new = np.append(new, phot(C, [float(q1[0]) - b0], [float(q1[1]) - a0], m.scale, AP[h["filt"]], centre=False)[0, 2] * m.jy * 1e6); pos = np.vstack([pos, p0]); T = len(old) - 1
        r = 2.5 * np.log10(old / new); ok = np.isfinite(r) & (np.arange(len(r)) != T); sel = ok & (old > .3 * old[T])
        if sel.sum() < 8: sel = ok & (old > np.nanpercentile(old[ok], 60))
        med = np.median(r[sel]); name = f"{h['filt']} {h['mjd']:.0f} to {NEW[h['filt']].upper()} {float(m.primary['EXPSTART']):.0f}"
        print(f"{name} ({t}): {int(sel.sum())} comparison stars, median {med:+.2f}, scatter {1.4826 * np.median(abs(r[sel] - med)):.2f}, largest {np.max(abs(r[sel] - med)):.2f}; star {'(forced) ' if forced else ''}{r[T] - med:+.2f} mag fainter than its neighbours predict, rank {1 + int((abs(r[ok] - med) > abs(r[T] - med)).sum())} of {int(ok.sum()) + 1}")
        for j in np.nonzero(sel | (np.arange(len(r)) == T))[0]: rows.append([h["filt"], round(h["mjd"], 1), NEW[h["filt"]].upper(), round(float(m.primary["EXPSTART"]), 1), t, "star" if j == T else "neighbour", *(round(float(z), 3) for z in pos[j]), f"{old[j]:.4g}", f"{new[j]:.4g}"])
with open(sys.argv[6], "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow("filter_old mjd_old filter_new mjd_new tile role east_arcsec north_arcsec flux_old_uJy flux_new_uJy".split()); w.writerows(rows)
