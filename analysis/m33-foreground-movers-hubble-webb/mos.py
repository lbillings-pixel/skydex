"""Shared code: 9622 mosaics (science layer only), PHATTER bright stars, alignment, stamps, forced aperture photometry.

Used by control.py and later by unblind.py, so planted and real stars go through the same functions.
"""
import json
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

warnings.filterwarnings("ignore")
TILES = ("o009", "o007")
SW = ("f150w", "f212n", "f090w")
RAP, RIN, ROUT, HALF = 0.10, 0.30, 0.50, 24  # arcsec, arcsec, arcsec, pixels
CELL = 60.0  # arcsec


class Mosaic:
    """One band of one tile, as a memory map with its world coordinates and a pixel scale in arcsec."""

    def __init__(self, data, tile, band):
        H = json.load(open(Path(data) / "l3_hdrs.json"))
        k = [k for k in H if f"-{tile}_" in k and (k.endswith(f"clear-{band}_i2d.fits") or k.endswith(f"miri_{band}_i2d.fits"))][0]
        h = H[k]; s = h["hdr"]; i = [j for j in range(0, len(s), 80) if s[j:j + 8] == "END     "][0]
        self.hdr = fits.Header.fromstring(s[(i // 2880 + 1) * 2880:]); self.primary = fits.Header.fromstring(s[: i + 80])
        self.wcs = WCS(self.hdr, naxis=2); self.scale = float(np.sqrt(self.hdr["PIXAR_A2"])); self.shape = (h["ny"], h["nx"])
        self.im = np.memmap(Path(data) / "jwst" / k.split("/")[-1].replace("_i2d.fits", "_sci.bin"), ">f4", "r", shape=self.shape)
        self.jy = float(self.hdr["PIXAR_SR"]) * 1e6  # MJy/sr per pixel -> Jy
        self.tile, self.band = tile, band
        self.grid = None

    def xy(self, ra, de):
        x, y = self.wcs.all_world2pix(ra, de, 0)
        if self.grid is not None:
            dx, dy = self.shift(ra, de); x, y = x + dx, y + dy
        return x, y

    def sky(self, x, y):
        """Pixel to sky on the PHATTER frame."""
        ra, de = self.wcs.all_pix2world(x, y, 0)
        if self.grid is not None:
            dx, dy = self.shift(ra, de); ra, de = self.wcs.all_pix2world(x - dx, y - dy, 0)
        return ra, de

    def shift(self, ra, de):
        g = self.grid; u = (np.asarray(ra) - g["ra0"]) * np.cos(np.radians(g["de0"])) * 3600 / CELL; v = (np.asarray(de) - g["de0"]) * 3600 / CELL
        return tuple(ndimage.map_coordinates(np.array(g[k]), [v, u], order=1, mode="nearest") for k in ("dx", "dy"))

    def stamps(self, x, y, half=HALF):
        """Square cut-outs centred on the nearest pixel; NaN outside the mosaic. Returns the array and the sub-pixel offsets."""
        ix, iy = np.rint(x).astype(int), np.rint(y).astype(int); n = 2 * half + 1; S = np.full((len(ix), n, n), np.nan, np.float32); ny, nx = self.shape
        for j in np.argsort(iy):
            a, b = iy[j] - half, ix[j] - half
            y0, y1, x0, x1 = max(a, 0), min(a + n, ny), max(b, 0), min(b + n, nx)
            if y1 > y0 and x1 > x0:
                S[j, y0 - a: y1 - a, x0 - b: x1 - b] = self.im[y0:y1, x0:x1]
        return S, np.asarray(x) - ix, np.asarray(y) - iy


def photometry(S, fx, fy, scale):
    """Aperture flux (map units x pixels), local background, noise, peak, missing pixels in the core, and flux in a wide aperture (0.25 arcsec, ring 0.5-0.72)."""
    half = S.shape[1] // 2; yy, xx = np.mgrid[-half: half + 1, -half: half + 1]; out = np.full((len(S), 6), np.nan)
    for j in range(len(S)):
        r = np.hypot(xx - fx[j], yy - fy[j]); s = S[j]; ok = np.isfinite(s); ring = (r * scale >= RIN) & (r * scale < ROUT); g = ring & ok
        if g.sum() < 0.7 * ring.sum():
            continue
        bg = np.median(s[g]); sd = 1.4826 * np.median(np.abs(s[g] - bg)); w = np.clip(RAP / scale + 0.5 - r, 0, 1); core = r * scale < 0.06; miss = (core & ~ok).sum()
        use = (w > 0) & ok; wr = (r * scale >= 0.5) & (r * scale < 0.72) & ok; ww = np.clip(0.25 / scale + 0.5 - r, 0, 1) * ok; wide = ((np.where(ok, s, 0) - np.median(s[wr])) * ww).sum() if wr.sum() > 50 else np.nan
        if use.sum() < 0.5 * (w > 0).sum():
            out[j, 1:] = bg, sd, np.nan, miss, wide; continue
        out[j] = ((s[use] - bg) * w[use]).sum() * w.sum() / w[use].sum(), bg, sd * np.sqrt((w ** 2).sum()), np.nanmax(np.where(core, s, np.nan)) - bg, miss, wide
    return out


def centroid(S, scale, box=3):
    """Offset of the brightest nearby peak from the stamp centre, by a Gaussian-weighted centroid."""
    half = S.shape[1] // 2; n = 5; yy, xx = np.mgrid[-half: half + 1, -half: half + 1]; out = np.full((len(S), 2), np.nan)
    for j, s in enumerate(S):
        c = s[half - n: half + n + 1, half - n: half + n + 1]
        if not np.isfinite(c).all():
            continue
        m = np.median(s[np.isfinite(s)]); a, b = np.unravel_index(np.argmax(c), c.shape); cx, cy = b - n, a - n
        for _ in range(6):
            w = np.exp(-0.5 * ((xx - cx) ** 2 + (yy - cy) ** 2) / 1.2 ** 2) * (s - m); w = np.where(np.isfinite(w), w, 0); t = w.sum()
            if t <= 0:
                break
            nx, ny = cx + 2 * ((w * (xx - cx)).sum() / t), cy + 2 * ((w * (yy - cy)).sum() / t)
            if np.hypot(nx - cx, ny - cy) > 2:
                break
            cx, cy = nx, ny
        out[j] = cx, cy
    return out


def align(m, ra, de):
    """Shift per 60 arcsec cell from bright stars: median of (centroid - expected). Stores the grid on the mosaic and returns residuals (arcsec)."""
    m.grid = None; x, y = m.xy(ra, de); S, fx, fy = m.stamps(x, y); c = centroid(S, m.scale); d = c - np.c_[fx, fy]; ok = np.isfinite(d).all(1) & (np.hypot(*d.T) * m.scale < 0.14)
    ra0, de0 = ra.min(), de.min(); u = (ra - ra0) * np.cos(np.radians(de0)) * 3600 / CELL; v = (de - de0) * 3600 / CELL; nu, nv = int(u.max()) + 2, int(v.max()) + 2; G = np.zeros((2, nv, nu)); N = np.zeros((nv, nu), int); med = np.median(d[ok], 0)
    for a in range(nv):
        for b in range(nu):
            s = ok & (np.hypot(u - b, v - a) < 1.0); N[a, b] = s.sum(); G[:, a, b] = np.median(d[s], 0) if s.sum() >= 12 else med
    m.grid = dict(ra0=float(ra0), de0=float(de0), dx=G[0], dy=G[1]); r = d - np.c_[m.shift(ra, de)]
    return r * m.scale, ok, N


def stars(csv):
    """PHATTER bright list with sample flags H and G as pre-registered."""
    D = np.genfromtxt(csv, delimiter=",", names=True)
    q = lambda b: (D[f"{b}_snr"] > 20) & (np.abs(D[f"{b}_sharp"]) < 0.2) & (D[f"{b}_crowd"] < 0.5)
    h, i = D["f160w_vega"], D["f814w_vega"]; ok = D["f160w_snr"] > 10
    H = ok & (((h < 18.0) & q("f160w")) | ((i < 19.5) & q("f814w"))); G = H & (((h < 15.7) & q("f160w")) | ((i < 18.0) & q("f814w")))
    return D, H, G


def running(c, d, use, width=0.08, nmin=40):
    """Running median of d against colour c, from the points in use; ends are held constant. Returns a function."""
    o = np.argsort(c[use]); cu, du = c[use][o], d[use][o]; k = max(nmin, 25); q = np.unique(np.quantile(cu, np.linspace(0.002, 0.998, 80))); X, Y = [], []
    for v in q:
        s = np.abs(cu - v) < width
        if s.sum() < nmin:
            j = np.argsort(np.abs(cu - v))[:k]; s = np.zeros(len(cu), bool); s[j] = True
        X.append(np.median(cu[s])); Y.append(np.median(du[s]))
    X, Y = np.array(X), np.array(Y); j = np.argsort(X)
    return lambda z: np.interp(z, X[j], Y[j])


def predict(D, use, mag, band):
    """Median relation (measured minus Hubble) against Hubble colour, from stars within +-0.5 mag of it (three passes). Returns the predicted magnitude and the mask used."""
    if band == "f090w":
        ref, col, okc = D["f814w_vega"], D["f814w_vega"] - D["f160w_vega"], (D["f814w_snr"] > 10) & (D["f814w_vega"] < 90)
    else:
        ref, col, okc = D["f160w_vega"], D["f110w_vega"] - D["f160w_vega"], (D["f110w_snr"] > 10) & (D["f110w_vega"] < 90)
    d = mag - ref; g = use & okc & np.isfinite(d); med = np.median(d[g]); keep = g & (np.abs(d - med) < 1.0)
    for _ in range(3):
        f = running(col, d, keep); r = d - f(col); keep = g & (np.abs(r) < 0.5)
    p = ref + f(np.where(okc, col, np.median(col[g]))); p[~(ref < 90)] = np.nan
    return p, keep, okc


def change(P, pred, jy):
    """Webb minus predicted magnitude from the aperture flux; a flux below 0.1% of the prediction counts as 7.5 mag fainter. NaN where the mosaic has no data."""
    f = 10 ** (-0.4 * (pred - 8.90)) / jy
    with np.errstate(all="ignore"):
        return np.where(np.isfinite(P[:, 0]), -2.5 * np.log10(np.clip(P[:, 0] / f, 1e-3, None)), np.nan)


def smeared(P, pred, jy, wide_ratio, d):
    """True where the star looks at least 0.5 mag fainter in the small aperture but keeps more than half of that change (in magnitudes) in the wide one: light spread by misaligned exposures, not lost. Not applied to losses of 2.5 mag or more, which spreading cannot cause (they go to the "moved" test)."""
    Q = P.copy(); Q[:, 0] = P[:, 5] / wide_ratio; dw = change(Q, pred, jy)
    with np.errstate(all="ignore"):
        return (d >= 0.5) & (d < 2.5) & (dw < 0.5 * d)


def classify(d150, d212, d090, g, sat150, sat090):
    """Pre-registered classes from the three changes (NaN = band not usable). V here is before the "moved" test. Saturated cores matter only for class S. '' = none."""
    c = np.full(len(d150), "", "U2"); b = np.isfinite(d212)
    with np.errstate(all="ignore"):
        s = (np.abs(d090) >= 0.8) & ~sat090; use = np.isfinite(d150) & ~sat150 & (~b | (np.abs(d212) >= 0.3) & (d212 * d150 > 0)); no150 = ~np.isfinite(d150) | sat150
        c[g & s & use & (np.abs(d150) >= 0.6) & (d150 * d090 > 0)] = "S"; c[g & s & no150 & (np.abs(d212) >= 0.6) & (d212 * d090 > 0)] = "S"
        c[(d150 <= -1.5) & (d212 <= -0.8)] = "B"; c[(d150 >= 1.5) & (d212 >= 0.8)] = "F"; c[(d150 >= 2.5) & (~b | (d212 >= 2.0))] = "V"
    return c


def psf(m, x, y, jy, pred, sel, nmax=400, seed=1):
    """Median star image, centred, scaled to unit aperture flux, from isolated unsaturated stars."""
    j = np.nonzero(sel)[0]; j = np.random.default_rng(seed).permutation(j)[:nmax]; S, fx, fy = m.stamps(x[j], y[j]); P = photometry(S, fx, fy, m.scale); T = []
    for s, a, b, p in zip(S, fx, fy, P):
        if np.isfinite(s).all() and p[0] > 0:
            T.append(ndimage.shift((s - p[1]) / p[0], (-b, -a), order=3, mode="nearest"))
    t = np.median(T, 0); half = t.shape[0] // 2; yy, xx = np.mgrid[-half: half + 1, -half: half + 1]; edge = np.hypot(xx, yy) > half - 3; t = t - np.median(t[edge]); t[np.hypot(xx, yy) > half] = 0
    q = photometry(t[None].astype(np.float32), np.zeros(1), np.zeros(1), m.scale)[0, 0]
    return t / q, len(T)


SAT = dict(f150w=17.0, f090w=16.5, f212n=0.0)  # predicted AB magnitude above which cores are unreliable for changes below 1 mag (amendment A1)
OFF, SCATTER = dict(f150w=0.20, f212n=0.20, f090w=0.25), dict(f150w=0.25, f212n=0.25, f090w=0.40)  # amendment A2


def local_quality(D, H, d, near=15.0, k=10, nmin=6):
    """Median and scatter (1.48 MAD) of the change of the nearest sample stars (the star itself left out), to find places where the mosaic is wrong for every star."""
    from scipy.spatial import cKDTree
    X = np.c_[(D["ra"] - 23.45) * np.cos(np.radians(30.6)), D["dec"] - 30.6] * 3600; g = np.nonzero(H & np.isfinite(d))[0]; med, sca = np.full(len(d), np.nan), np.full(len(d), np.nan)
    q, j = cKDTree(X[g]).query(X, k=k + 1, distance_upper_bound=near)
    for i in np.nonzero(np.isfinite(d))[0]:
        o = [g[b] for a, b in zip(q[i], j[i]) if np.isfinite(a) and g[b] != i][:k]
        if len(o) >= nmin:
            v = d[o]; med[i] = np.median(v); sca[i] = 1.4826 * np.median(np.abs(v - med[i]))
    return med, sca


def tiles(proc, D, H):
    """Per tile and band: d = change corrected by the local median (NaN where not usable), raw = as measured, p = prediction, ok, med = local median, sat, wide = usual wide-to-small flux ratio."""
    T = {}; n = len(D)
    for t in TILES:
        for b in SW:
            z = np.load(f"{proc}/m_{b}_{t}.npz"); i, P, jy = z["idx"], z["P"], float(z["jy"]); raw, p, miss = (np.full(n, np.nan) for _ in range(3)); raw[i] = change(P, z["pred"], jy); p[i] = z["pred"]; miss[i] = P[:, 4]
            c = H[i] & (np.abs(raw[i]) < 0.2); w = float(np.nanmedian(P[c, 5] / P[c, 0])); sm = np.zeros(n, bool); sm[i] = smeared(P, z["pred"], jy, w, raw[i]); med, sca = local_quality(D, H, raw)
            place = np.isfinite(raw) & (np.abs(med) < OFF[b]) & (sca < SCATTER[b]) & (miss == 0); ok = place & ~sm
            T[t, b] = np.where(ok, raw - med, np.nan); T[t, b, "raw"], T[t, b, "p"], T[t, b, "ok"], T[t, b, "place"], T[t, b, "med"], T[t, b, "wide"], T[t, b, "jy"], T[t, b, "sat"] = raw, p, ok, place, med, w, jy, p < SAT[b]
    return T
