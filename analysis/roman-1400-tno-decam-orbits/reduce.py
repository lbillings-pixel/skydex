"""One DECam detector -> a map of PSF-fitted flux at every pixel, tied to Gaia. Planted objects go into the pixels first.
usage: reduce.py <plan.json> <ccd dir> <gaia.csv> <out dir> <n processes> [plants.json]
Output per detector: float32 flux map (AB 31.4 zero point = nJy), its noise, sky->pixel polynomial, star scatter. plants.json: {"md5_hdu": [[ra, dec, AB, trail_x, trail_y], ...]}"""
import json, os, sys, warnings
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from multiprocessing import Pool
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
G = None
def poly(x, y):
    return np.stack([np.ones_like(x), x, y, x * x, x * y, y * y, x**3, x * x * y, x * y * y, y**3], -1)
def load_gaia(f, y0=2016.0):
    z = np.genfromtxt(f, delimiter=",", names=True, filling_values=0.0); return z
def bilin(m, x, y):
    i, j = np.floor(x).astype(int), np.floor(y).astype(int); a, b = x - i, y - j; return m[j, i] * (1 - a) * (1 - b) + m[j, i + 1] * a * (1 - b) + m[j + 1, i] * (1 - a) * b + m[j + 1, i + 1] * a * b
def cut(m, x, y, h):
    """(2h+1)^2 stamp centred on a sub-pixel place (bicubic)"""
    from scipy.ndimage import map_coordinates
    q = h + 6; iy, ix = int(round(float(y))), int(round(float(x))); y0, x0 = max(iy - q, 0), max(ix - q, 0); m = m[y0:iy + q + 1, x0:ix + q + 1]; x, y = x - x0, y - y0  # only the surroundings are spline-filtered
    g = np.arange(-h, h + 1); return map_coordinates(m, np.meshgrid(y + g, x + g, indexing="ij"), order=3, mode="nearest")
def one(a):
    key, utc, filt, src, dst, plants, ctr = a
    if Path(dst).exists(): return key, "ok"
    from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import zoom, median_filter; from scipy.signal import fftconvolve
    try:
        with fits.open(src) as h: d = h[1].data.astype(np.float32); hd = h[1].header; h0 = h[0].header; w = WCS(hd)
        ny, nx = d.shape; zp = float(h0.get("MAGZERO") or hd["MAGZERO"]); bad = ~np.isfinite(d) | (d == 0); med = np.median(d[~bad]); d[bad] = med
        q = 64; my, mx = ny // q, nx // q; c = d[:my * q, :mx * q].reshape(my, q, mx, q).transpose(0, 2, 1, 3).reshape(my, mx, -1); b = np.median(c, -1); b = median_filter(b, 3, mode="nearest")
        yy, xx = (np.arange(ny) + .5) / q - .5, (np.arange(nx) + .5) / q - .5; from scipy.ndimage import map_coordinates
        d -= map_coordinates(b, np.meshgrid(yy, xx, indexing="ij"), order=1, mode="nearest").astype(np.float32); rms = 1.4826 * np.median(abs(d[::3, ::3])); d[bad] = 0
        yr = 2000 + (utc - 51544.5) / 365.25; c0 = w.all_pix2world([[nx / 2, ny / 2]], 0)[0]
        if np.hypot((c0[0] - ctr[0]) * .995, c0[1] - ctr[1]) > 0.01: return key, "WRONG DETECTOR"
        k = (abs(G["dec"] - c0[1]) < .2) & (abs(G["ra"] - c0[0]) < .2) & (abs(G["pmra"]) < 300); s = G[k]; dt = yr - 2016.0
        de = s["dec"] + s["pmdec"] * dt / 3.6e6; ra = s["ra"] + s["pmra"] * dt / 3.6e6 / np.cos(np.radians(s["dec"])); X, Y = w.all_world2pix(ra, de, 0, quiet=True); k = (X > 25) & (X < nx - 25) & (Y > 25) & (Y < ny - 25); s, ra, de, X, Y = s[k], ra[k], de[k], X[k], Y[k]
        if len(s) < 8: return key, "few stars"
        P0, sc = np.c_[X, Y], np.zeros((len(s), 2)); ok = np.zeros(len(s), bool)
        g = np.arange(-7, 8); gy, gx = np.meshgrid(g, g, indexing="ij")
        for i in range(len(s)):  # Gaussian-weighted centroid, iterated
            x, y = X[i], Y[i]
            for it in range(12):
                t = cut(d, x, y, 7) if it > 5 else d[int(round(y)) - 7:int(round(y)) + 8, int(round(x)) - 7:int(round(x)) + 8]
                ox, oy = (0, 0) if it > 5 else (round(x) - x, round(y) - y); W = np.exp(-((gx + ox)**2 + (gy + oy)**2) / (2 * 2.0**2)); f = (W * t).sum()
                if f <= 0: break
                dx, dy = 2 * (W * t * (gx + ox)).sum() / f, 2 * (W * t * (gy + oy)).sum() / f; x, y = x + np.clip(dx, -1, 1), y + np.clip(dy, -1, 1)
                if abs(x - X[i]) > 5 or abs(y - Y[i]) > 5: f = -1; break
            pk = d[int(round(y)) - 2:int(round(y)) + 3, int(round(x)) - 2:int(round(x)) + 3].max() if f > 0 else 0
            if f > 0 and pk > 8 * rms and pk < 25000: ok[i] = True; sc[i] = x - X[i], y - Y[i]
        if ok.sum() < 8: return key, "few stars"
        off = np.median(sc[ok], 0); good = ok.copy(); T = np.c_[np.ones(len(s)), (X - nx / 2) / 1000, (Y - ny / 2) / 2000]; co = np.zeros((3, 2)); co[0] = off
        for _ in range(4):
            r = sc - T @ co; m = 1.4826 * np.median(abs(r[good] - np.median(r[good], 0)), 0); good = ok & (np.hypot(*(r / np.maximum(m, .02)).T) < 3.5)
            if good.sum() < 8: return key, "few stars"
            co = np.linalg.lstsq(T[good], sc[good], rcond=None)[0] if good.sum() >= 15 else np.array([np.median(sc[good], 0), [0, 0], [0, 0]])
        scat = float(1.4826 * np.median(abs((sc - T @ co)[good])) * 0.263)
        if scat > 0.15: return key, "scatter %.2f" % scat
        # empirical PSF, flux scale left to the header zero point and checked on the stars
        i = np.where(good & (s["phot_g_mean_mag"] > 17.5) & (s["phot_g_mean_mag"] < 20.3))[0]
        if len(i) < 8: i = np.where(good)[0]
        S = [cut(d, X[j] + sc[j, 0], Y[j] + sc[j, 1], 10) for j in i]; R2 = np.hypot(*np.meshgrid(np.arange(-10, 11), np.arange(-10, 11))); ap = R2 < 7; S = np.array([(z - np.median(z[R2 > 8.5])) for z in S]); fl = (S * ap).sum((1, 2)); u = fl > 0
        psf = np.median(S[u] / fl[u][:, None, None], 0); psf[R2 > 8.5] = 0; psf = np.maximum(psf, 0); psf /= psf.sum(); fw = 2 * np.sqrt((psf > psf.max() / 2).sum() / np.pi) * 0.263
        if plants:
            from scipy.ndimage import shift
            for pr, pd, ab, tx, ty in plants:
                x, y = w.all_world2pix(pr, pd, 0); t = np.array([1, (x - nx / 2) / 1000, (y - ny / 2) / 2000]) @ co; x, y = x + t[0], y + t[1]
                if not (12 < x < nx - 13 and 12 < y < ny - 13): continue
                f = 10 ** (-.4 * (ab - zp)); iy, ix = int(round(float(y))), int(round(float(x))); st = np.mean([shift(psf, (y - iy + e * ty, x - ix + e * tx), order=3) for e in (-.4, -.2, 0, .2, .4)], 0); d[iy - 10:iy + 11, ix - 10:ix + 11] += (f * st).astype(np.float32)
        n2 = (psf**2).sum(); F = fftconvolve(np.clip(d, -8 * rms, 400 * rms), psf[::-1, ::-1], mode="same") / n2; v = F[20:-20:7, 20:-20:7]; sg = 1.4826 * np.median(abs(v - np.median(v))); F -= np.median(v)
        hot = fftconvolve(bad.astype(np.float32), (R2 < 3.5).astype(np.float32), mode="same") > .5; F[hot] = np.nan; F[:12] = F[-12:] = np.nan; F[:, :12] = F[:, -12:] = np.nan; u = 10 ** (.4 * (31.4 - zp))
        # sky -> pixel polynomial about the detector centre (arcsec), with the Gaia correction
        gx_, gy_ = np.meshgrid(np.linspace(0, nx - 1, 14), np.linspace(0, ny - 1, 22)); gr, gd = w.all_pix2world(gx_.ravel(), gy_.ravel(), 0); ex, ey = (gr - c0[0]) * np.cos(np.radians(c0[1])) * 3.6, (gd - c0[1]) * 3.6
        t = np.c_[np.ones(gx_.size), (gx_.ravel() - nx / 2) / 1000, (gy_.ravel() - ny / 2) / 2000] @ co; Q = np.c_[gx_.ravel(), gy_.ravel()] + t; V = poly(ex, ey); cf = np.linalg.lstsq(V, Q, rcond=None)[0]; er = abs(V @ cf - Q).max()
        np.savez(dst + ".tmp.npz", F=(F * u).astype(np.float32), sig=sg * u, c0=c0, cf=cf, scat=scat, fwhm=fw, nstar=int(good.sum()), zp=zp, polyerr=er, utc=utc, filt=filt); Path(dst + ".tmp.npz").replace(dst); return key, "ok"
    except Exception as e: return key, "ERROR " + repr(e)[:150]
def init(f):
    global G; G = load_gaia(f)
if __name__ == "__main__":
    P = json.load(open(sys.argv[1])); cd, out = Path(sys.argv[2]), Path(sys.argv[4]); out.mkdir(parents=True, exist_ok=True); pl = json.load(open(sys.argv[6])) if len(sys.argv) > 6 else {}; jobs = {}
    for v in P.values():
        for r in v:
            k = f"{r['md5']}_{r['hdu']}"; f = cd / f"{k}.fits.fz"
            if f.exists() and (not pl or k in pl): jobs[k] = (k, r["utc"], r["filt"], str(f), str(out / f"{k}.npz"), pl.get(k), (r["ra0"], r["de0"]))
    from collections import Counter
    with Pool(int(sys.argv[5]), init, (sys.argv[3],)) as p: res = dict(p.imap_unordered(one, jobs.values(), chunksize=2))
    json.dump(res, open(str(out).rstrip("/\\") + "_status.json", "w")); print(len(res), "detectors", Counter(v if v[:3] != "sca" else "scatter" for v in res.values()).most_common(8))
