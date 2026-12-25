"""The "moved" test: is the missing star still there, a few tenths of an arcsec to a few arcsec away?"""
import numpy as np
from scipy import ndimage

import mos


def peaks(m, ra, de, radius):
    """Own source finder on one cut-out (blanked pixels filled with the local maximum): positions on the PHATTER frame and AB magnitudes. Does not use the pipeline catalogue."""
    h = int(radius / m.scale) + 12; x, y = m.xy(np.array([ra]), np.array([de])); S, _, _ = m.stamps(x, y, half=h); s = S[0]; bad = ~np.isfinite(s); med = np.nanmedian(s)
    t = np.where(bad, med, s); near = ndimage.maximum_filter(np.where(bad, -np.inf, s), 7); t = np.where(bad & np.isfinite(near), near, t); g = ndimage.gaussian_filter(t, 1.0); sd = 1.4826 * np.median(np.abs(g - np.median(g)))
    pk = (g == ndimage.maximum_filter(g, 5)) & (g > np.median(g) + 8 * sd); v, u = np.nonzero(pk); X, Y = np.rint(x[0]) + u - h, np.rint(y[0]) + v - h; P = mos.photometry(*m.stamps(X, Y), m.scale)
    with np.errstate(all="ignore"):
        mag = 8.90 - 2.5 * np.log10(P[:, 0] * m.jy)
    a, d = m.sky(X, Y); return a, d, mag


def moved(m150, m212, ra, de, p150, p212, hra, hde, hp150, radius=5.0, tol=0.6, own=0.10):
    """Webb sources within radius that match the predicted F150W and F212N brightness and have no Hubble star of like brightness at their own place.
    hra, hde, hp150: positions and predicted F150W of the Hubble stars. Returns a list of (separation, east, north, F150W - predicted, F212N - predicted)."""
    a, d, mag = peaks(m150, ra, de, radius); c = np.cos(np.radians(de)); e, n = (a - ra) * c * 3600, (d - de) * 3600; r = np.hypot(e, n); out = []
    for i in np.nonzero((r > 0.05) & (r < radius) & (np.abs(mag - p150) < tol))[0]:
        q = np.hypot((hra - a[i]) * c, hde - d[i]) * 3600
        if np.any((q < own) & (np.abs(hp150 - mag[i]) < 0.75)):
            continue
        x, y = m212.xy(a[i: i + 1], d[i: i + 1]); f = mos.photometry(*m212.stamps(x, y), m212.scale)[0, 0]; k = 8.90 - 2.5 * np.log10(max(f, 1e-9) * m212.jy) - p212
        if np.isfinite(p212) and np.isfinite(f) and abs(k) > tol:
            continue
        out.append((round(float(r[i]), 3), round(float(e[i]), 3), round(float(n[i]), 3), round(float(mag[i] - p150), 2), round(float(k), 2)))
    return sorted(out)
