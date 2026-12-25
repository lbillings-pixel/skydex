"""Type labels by colour. Boxes from colours.py (SpeX prism standards M4-T8, Montreal white dwarf models); fixed before any match of Hubble and Webb.
Hubble bands Vega, Webb bands AB. Each limit is widened by the measured colour error of the star, at most 0.30 mag."""
import json
import numpy as np

# (colour, low, high): 5-95% ranges of the standards, rounded outwards by 0.05-0.10
BOX = {
    "T": (("F814W-F110W", 3.25, 9.9), ("F110W-F160W", 0.10, 1.12), ("F090W-F150W", 1.35, 2.35)),                       # T2-T8; F814W may be a lower limit
    "L": (("F814W-F110W", 2.45, 3.70), ("F110W-F160W", 0.80, 1.45), ("F090W-F150W", 1.45, 2.45), ("F150W-F212N", 0.10, 0.95)),  # L0-T1
    "M": (("F814W-F110W", 0.60, 2.65), ("F110W-F160W", 0.45, 1.05)),                                                   # K and M dwarfs and subdwarfs, only counted
}
ORDER = ("T", "L", "M")
# Colour box without any dwarf type (none of the 211 standards lies in it): M33's giant branch redward of the M dwarfs' F110W-F160W at the same F814W-F110W.
# Null sample of gate 4; applied without widening. Faint stars in it are mostly outliers and blends, like M33's stars that stray into the L box.
NULL = (("F814W-F110W", 0.85, 1.45), ("F110W-F160W", 0.90, 1.20))
VMAX = 600.0  # km/s; no bound star near the Sun moves faster across the sky


def inside(col, err, box):
    """All colours that exist lie in the box widened by the error (at most 0.30); a missing colour does not reject. Returns mask and number of colours used."""
    n = len(next(iter(col.values()))); ok = np.ones(n, bool); used = np.zeros(n, int)
    for c, lo, hi in box:
        v = col[c]; e = np.clip(np.nan_to_num(err[c], nan=0.30), 0.0, 0.30); has = np.isfinite(v); used += has; ok &= ~has | (v >= lo - e) & (v <= hi + e)
    return ok, used


def label(col, err, lim814=None):
    """T, L, M or 'other' for red-sample stars. lim814: lower limit on F814W-F110W for stars without F814W (used for T only). F110W-F160W must exist, and F814W-F110W or its limit."""
    n = len(col["F110W-F160W"]); out = np.full(n, "other", "U5"); d = np.full(n, 99.0); mid = {"T": (3.9, 0.6), "L": (2.85, 1.12), "M": (1.6, 0.76)}; have = np.isfinite(col["F110W-F160W"]) & np.isfinite(col["F814W-F110W"])
    for t in ORDER:
        ok, used = inside(col, err, BOX[t]); ok &= have; q = np.hypot((col["F814W-F110W"] - mid[t][0]) / 0.6, (col["F110W-F160W"] - mid[t][1]) / 0.25); s = ok & (q < d); out[s] = t; d[s] = q[s]  # overlaps go to the nearer centre
    if lim814 is not None:
        c = dict(col); c["F814W-F110W"] = np.full(n, np.nan); ok, _ = inside(c, err, BOX["T"]); out[ok & np.isnan(col["F814W-F110W"]) & np.isfinite(col["F110W-F160W"]) & (lim814 >= 3.25)] = "T"
    return out


def tracks(path):
    """White dwarf envelope: lowest and highest F814W-F110W of the DA and DB tracks (log g 7.5-8.5) against F475W-F814W, and M(F814W) for log g 8."""
    W = [e for e in json.load(open(path))["wd"] if e["age"] < 1.2e10]; g = np.arange(-0.6, 2.6, 0.05); lo, hi, M = [], [], []
    c = np.array([e["F475W"] - e["F814W"] for e in W]); r = np.array([e["F814W"] - e["F110W"] for e in W]); lg = np.array([e["logg"] for e in W]); m = np.array([e["F814W"] for e in W])
    for x in g:
        s = (np.abs(c - x) < 0.12) & (lg >= 7.5) & (lg <= 8.5); lo.append(r[s].min() if s.any() else np.nan); hi.append(r[s].max() if s.any() else np.nan); s8 = s & (lg == 8.0); M.append(np.median(m[s8]) if s8.any() else np.nan)
    f = lambda y: (lambda v: np.interp(v, g[np.isfinite(y)], np.array(y)[np.isfinite(y)]))
    return f(np.array(lo)), f(np.array(hi)), f(np.array(M))


def main_sequence_M(c):
    """Faint edge of the metal-poor main sequence in F814W against F475W-F814W: an approximate bound chosen by the author, about 1 mag fainter than the sequence of old metal-poor clusters, so that the speed below is a lower limit."""
    return np.interp(c, (1.0, 1.5), (4.5, 8.5))


def white_dwarf(f814, c475, r110, e110, mu, path):
    """Blue-sample movers. True if either the colours lie in the white dwarf envelope and leave the main sequence by 0.15 mag, or a main-sequence star of this colour would have to cross the sky faster than VMAX.
    mu in arcsec/yr. Returns mask, model distance (pc) and tangential speed (km/s) for a white dwarf of log g 8, and the speed as a main-sequence star."""
    lo, hi, M = tracks(path); d_wd = 10 ** (0.2 * (f814 - M(c475)) + 1); v_wd = 4.74 * mu * d_wd; v_ms = 4.74 * mu * 10 ** (0.2 * (f814 - main_sequence_M(c475)) + 1)
    e = np.clip(np.nan_to_num(e110, nan=0.3), 0, 0.30); colour = np.isfinite(r110) & (c475 > 0.9) & (r110 >= lo(c475) - 0.10 - e) & (r110 <= hi(c475) + 0.05 - e) & (v_ms > 300)
    return (v_ms > VMAX) | colour, d_wd, v_wd, v_ms
