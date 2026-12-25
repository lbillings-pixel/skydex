"""Source finder for the 9622 mosaics: peaks, then positions and fluxes from a simultaneous fit of the star image to all neighbours.

Fluxes are in units of the 0.10 arcsec aperture (the star image is scaled to unit aperture flux), so magnitudes match mos.photometry.
usage: find.py <run1 data> <out dir> <tile> <band> [processes]
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy import ndimage, sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos

B, PAD, H, STEP, NSIG = 320, 24, 12, 10, 5.0  # block and margin in pixels, half size of the star image, sub-pixel steps, threshold
COLS = ("x", "y", "flux", "err", "resid", "share", "peak", "bg", "moved_px")
G = {}


def star_image(data, tile, band):
    """Median star image of the band, from isolated stars of the earlier run's bright list."""
    m = mos.Mosaic(data, tile, band); z = np.load(f"{data}/proc/m_{band}_{tile}.npz"); f = z["P"][:, 0]; p = z["pred"]; mag = z["mag"]
    sel = (p > 18.2) & (p < 19.8) & (np.abs(mag - p) < 0.2) & (z["P"][:, 4] == 0) & np.isfinite(f); S, fx, fy = m.stamps(z["x"], z["y"])
    c = mos.centroid(S, m.scale); ok = sel & np.isfinite(c).all(1); T, n = mos.psf(m, np.rint(z["x"]) + c[:, 0], np.rint(z["y"]) + c[:, 1], m.jy, p, ok, nmax=600); h = T.shape[0] // 2
    lib = np.empty((STEP + 1, STEP + 1, 2 * H + 1, 2 * H + 1), np.float32)
    for i in range(STEP + 1):
        for j in range(STEP + 1):
            lib[i, j] = ndimage.shift(T, (i / STEP - 0.5, j / STEP - 0.5), order=3, mode="nearest")[h - H: h + H + 1, h - H: h + H + 1]
    return lib, n


def setup(data, tile, band, lib):
    G.update(m=mos.Mosaic(data, tile, band), lib=lib)


def background(s, ok, n=32):
    """Low part of the local sky: 40th percentile in n-pixel squares, smoothed and interpolated."""
    k = int(np.ceil(s.shape[0] / n)); g = np.full((k, k), np.nan)
    for a in range(k):
        for b in range(k):
            c = s[a * n: (a + 1) * n, b * n: (b + 1) * n][ok[a * n: (a + 1) * n, b * n: (b + 1) * n]]
            if c.size > n * n // 4:
                g[a, b] = np.percentile(c, 40)
    if not np.isfinite(g).any():
        return None
    g = np.where(np.isfinite(g), g, np.nanmedian(g)); g = ndimage.median_filter(g, 3, mode="nearest"); y, x = np.mgrid[0: s.shape[0], 0: s.shape[1]]
    return ndimage.map_coordinates(g, [(y + 0.5) / n - 0.5, (x + 0.5) / n - 0.5], order=1, mode="nearest")


def design(x, y, shape):
    """Sparse matrix pixels x sources of unit star images."""
    lib = G["lib"]; n = 2 * H + 1; ix, iy = np.rint(x).astype(int), np.rint(y).astype(int); j, i = np.rint((x - ix + 0.5) * STEP).astype(int), np.rint((y - iy + 0.5) * STEP).astype(int); T = lib[i, j]
    dy, dx = np.mgrid[-H: H + 1, -H: H + 1]; Y, X = iy[:, None, None] + dy, ix[:, None, None] + dx; ok = (Y >= 0) & (X >= 0) & (Y < shape[0]) & (X < shape[1]); c = np.broadcast_to(np.arange(len(x))[:, None, None], T.shape)
    return sparse.csr_matrix((T[ok], ((Y * shape[1] + X)[ok], c[ok])), shape=(shape[0] * shape[1], len(x)))


def fit(d, w, x, y):
    A = design(x, y, d.shape); W = w.ravel(); AW = A.multiply(W[:, None]).tocsr(); N = (A.T @ AW).toarray(); b = AW.T @ d.ravel(); N[np.diag_indices_from(N)] += 1e-6 * np.trace(N) / len(N)
    C = np.linalg.inv(N); return A, C @ b, C


def block(o):
    y0, x0 = o; m = G["m"]; ny, nx = m.shape; n = B + 2 * PAD; a, b = y0 - PAD, x0 - PAD; s = np.full((n, n), np.nan, np.float32); u0, u1, v0, v1 = max(a, 0), min(a + n, ny), max(b, 0), min(b + n, nx)
    s[u0 - a: u1 - a, v0 - b: v1 - b] = m.im[u0:u1, v0:v1]; ok = np.isfinite(s) & (s != 0)
    if ok[PAD:-PAD, PAD:-PAD].mean() < 0.02:
        return None
    bg = background(s, ok)
    if bg is None:
        return None
    d = np.where(ok, s - bg, 0).astype(float); hp = d - ndimage.median_filter(d, 5); sd = 1.4826 * np.median(np.abs(hp[ok])) * 1.05; g = ndimage.gaussian_filter(d, 0.8); sg = sd * 0.35
    pk = (g == ndimage.maximum_filter(g, 3)) & (g > NSIG * sg) & ok; pk[:3] = pk[-3:] = False; pk[:, :3] = pk[:, -3:] = False; y, x = np.nonzero(pk)
    if not len(x):
        return None
    if len(x) > 2500:
        k = np.argsort(-g[y, x])[:2500]; y, x = y[k], x[k]
    x, y = x.astype(float), y.astype(float); sx, sy = x.copy(), y.copy(); w = ok / (sd ** 2 + (0.03 * np.clip(d, 0, None)) ** 2 + 0.02 * sd * np.clip(d, 0, None)); r = 3; dy, dx = np.mgrid[-r: r + 1, -r: r + 1]
    for step in range(4):  # flux, position on the neighbour-subtracted image, flux again
        A, f, C = fit(d, w, x, y); res = d - (A @ f).reshape(d.shape)
        if step == 3:
            break
        ix, iy = np.rint(x).astype(int), np.rint(y).astype(int); T = G["lib"][np.rint((y - iy + 0.5) * STEP).astype(int), np.rint((x - ix + 0.5) * STEP).astype(int)][:, H - r: H + r + 1, H - r: H + r + 1]
        own = res[np.clip(iy[:, None, None] + dy, 0, n - 1), np.clip(ix[:, None, None] + dx, 0, n - 1)] + f[:, None, None] * T; cx, cy = x - ix, y - iy
        for _ in range(5):
            q = np.exp(-0.5 * ((dx - cx[:, None, None]) ** 2 + (dy - cy[:, None, None]) ** 2) / 1.0 ** 2) * own; t = q.sum((1, 2)); t = np.where(t > 0, t, np.inf)
            cx, cy = np.clip(cx + 1.7 * ((q * (dx - cx[:, None, None])).sum((1, 2)) / t), -1.5, 1.5), np.clip(cy + 1.7 * ((q * (dy - cy[:, None, None])).sum((1, 2)) / t), -1.5, 1.5)
        x, y = np.clip(ix + cx, 1, n - 2), np.clip(iy + cy, 1, n - 2)
        good = (f > 0) & (np.hypot(x - sx, y - sy) < 1.6); x, y, sx, sy = x[good], y[good], sx[good], sy[good]
        o2 = np.argsort(-f[good]); keep = np.ones(len(o2), bool); from_tree = __import__("scipy.spatial", fromlist=["cKDTree"]).cKDTree(np.c_[x, y]) if len(x) else None
        if from_tree is not None:
            fg = f[good]
            for p, q2 in from_tree.query_pairs(0.9):
                keep[p if fg[p] < fg[q2] else q2] = False
        x, y, sx, sy = x[keep], y[keep], sx[keep], sy[keep]
        if not len(x):
            return None
    ix, iy = np.rint(x).astype(int), np.rint(y).astype(int); box = lambda im: im[np.clip(iy[:, None, None] + dy, 0, n - 1), np.clip(ix[:, None, None] + dx, 0, n - 1)]; core = np.hypot(dx, dy) < 2.6
    T = G["lib"][np.rint((y - iy + 0.5) * STEP).astype(int), np.rint((x - ix + 0.5) * STEP).astype(int)][:, H - r: H + r + 1, H - r: H + r + 1]; own = f[:, None, None] * T; tot = (box(d) * core).sum((1, 2))
    with np.errstate(all="ignore"):
        out = np.c_[x + b, y + a, f, sd * np.sqrt(np.clip(np.diag(C) / sd ** 2, 0, None)), (np.abs(box(res)) * core).sum((1, 2)) / (own * core).sum((1, 2)), (own * core).sum((1, 2)) / tot, box(np.where(ok, s, 0)).max((1, 2)), bg[iy, ix], np.hypot(x - sx, y - sy)]
    keep = (x >= PAD) & (x < PAD + B) & (y >= PAD) & (y < PAD + B) & (f > 0); return out[keep].astype(np.float64)


def main(data, out, tile, band, procs=10):
    lib, n = star_image(data, tile, band); m = mos.Mosaic(data, tile, band); jobs = [(y, x) for y in range(0, m.shape[0], B) for x in range(0, m.shape[1], B)]
    with Pool(int(procs), setup, (data, tile, band, lib)) as p:
        R = [r for r in p.imap(block, jobs, chunksize=8) if r is not None and len(r)]
    a = np.concatenate(R); m.grid = json.load(open(f"{data}/proc/grid_{band}_{tile}.json")); ra, de = m.sky(a[:, 0], a[:, 1]); mag = 8.90 - 2.5 * np.log10(a[:, 2] * m.jy); Path(out).mkdir(parents=True, exist_ok=True)
    np.savez(f"{out}/src_{band}_{tile}.npz", ra=ra, dec=de, mag=mag, T=a, cols=np.array(COLS), psf=lib[STEP // 2, STEP // 2], scale=m.scale); sn = a[:, 2] / a[:, 3]
    print(band, tile, "stars in the star image", n, "sources", len(a), [(k, int(s.sum()), round(float(np.median(sn[s])), 1), round(float(np.median(a[s, 4])), 2)) for k in np.arange(18, 28, 1.0) for s in [(mag >= k) & (mag < k + 1)] if s.sum() > 5], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
