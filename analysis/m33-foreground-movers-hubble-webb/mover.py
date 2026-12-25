"""Matching of PHATTER stars (2017-18) with the own Webb source lists (December 2026) and the rule for "moved" of docs/prereg.md.
All positions are in one plane (arcsec from RA 23.45, Dec +30.6); Webb positions are moved onto the PHATTER frame by local medians of M33 stars."""
import glob
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos

RA0, DE0 = 23.45, 30.6
R_NEAR, NMIN, KMED = 12.0, 15, 40           # local frame: radius (arcsec), least and most number of stars
DMIN, DMAX, NSIG = 0.060, 1.5, 5.0          # rule 1 (DMIN 0.045 before amendment A3)
RANGE = {"T": 1.5, "L": 0.30}                # largest separation kept per type (gate 4, amendment A3)
TOL, STILL_R, STILL_M = 0.40, 0.040, 0.75   # rules 2 and 3
KNOWN_R, KNOWN_M = 0.060, 1.0               # rule 4
SAME_R, SN_SAME = 0.020, 7.0                # rule 5
plane = lambda ra, de: np.c_[(np.asarray(ra) - RA0) * np.cos(np.radians(DE0)) * 3600, (np.asarray(de) - DE0) * 3600]
sky = lambda p: (p[:, 0] / 3600 / np.cos(np.radians(DE0)) + RA0, p[:, 1] / 3600 + DE0)


class Curve:
    """Linear interpolation, constant beyond the ends (a class, so that it can be saved)."""

    def __init__(self, x, y): self.x, self.y = x, y

    def __call__(self, z): return np.interp(z, self.x, self.y)


def running(c, d, use, nbin=60):
    """Running median of d against c in bins of equal number."""
    x, y = c[use], d[use]; e = np.unique(np.quantile(x, np.linspace(0.003, 0.997, nbin + 1))); j = np.clip(np.searchsorted(e, x) - 1, 0, len(e) - 2); X = np.array([np.median(x[j == k]) for k in range(len(e) - 1)]); Y = np.array([np.median(y[j == k]) for k in range(len(e) - 1)])
    return Curve(X, Y)


class Hubble:
    """PHATTER: all rows (for rule 4) and the two samples (indices into all rows)."""

    def __init__(self, folder):
        A = []; cols = ["ra", "dec"] + [f"{b}_{k}" for b in ("f475w", "f814w", "f110w", "f160w") for k in ("vega", "err", "snr", "sharp", "crowd")]
        for f in sorted(glob.glob(f"{folder}/*_trim.npy")):
            a = np.load(f, mmap_mode="r"); k = ((a["f160w_snr"] > 3) & (a["f160w_vega"] < 24.5)) | ((a["f814w_snr"] > 3) & (a["f814w_vega"] < 27)); k &= (a["ra"] > 23.32) & (a["ra"] < 23.59) & (a["dec"] > 30.42) & (a["dec"] < 30.75); A.append({c: np.asarray(a[c][k]) for c in cols})
        D = self.D = {c: np.concatenate([a[c] for a in A]) for c in cols}; self.xy = plane(D["ra"], D["dec"]); self.n = len(D["ra"])
        for b in ("f475w", "f814w", "f110w", "f160w"):
            bad = ~((D[b + "_vega"] < 90) & (D[b + "_snr"] > 0)); D[b + "_vega"] = np.where(bad, np.nan, D[b + "_vega"]); D[b + "_snr"] = np.where(bad, 0, D[b + "_snr"])
        q = lambda b, s: (D[b + "_snr"] >= s) & np.isfinite(D[b + "_vega"]); clean = lambda b: (np.abs(D[b + "_sharp"]) < 0.2) & (D[b + "_crowd"] < 0.6); m = lambda b: D[b + "_vega"]
        self.R = q("f160w", 10) & clean("f160w") & (m("f160w") >= 16.0) & (m("f160w") < 22.5) & (q("f110w", 5) | q("f814w", 5))
        self.B = q("f814w", 10) & clean("f814w") & (m("f814w") >= 19.0) & (m("f814w") < 25.0) & q("f475w", 10) & (m("f475w") - m("f814w") < 1.5)
        self.frame = (q("f160w", 20) & clean("f160w") & (m("f160w") > 16.5) & (m("f160w") < 21.0)) | (q("f814w", 20) & clean("f814w") & (m("f814w") > 18.5) & (m("f814w") < 24.0))
        c = lambda a, b, s=5: np.where(q(a, s) & q(b, s), m(a) - m(b), np.nan); self.col = {"F814W-F110W": c("f814w", "f110w"), "F110W-F160W": c("f110w", "f160w"), "F475W-F814W": c("f475w", "f814w"), "F814W-F160W": c("f814w", "f160w")}
        e = lambda a, b: np.where(np.isfinite(D[a + "_err"]) & np.isfinite(D[b + "_err"]), np.hypot(D[a + "_err"], D[b + "_err"]), np.nan); self.err = {"F814W-F110W": e("f814w", "f110w"), "F110W-F160W": e("f110w", "f160w"), "F475W-F814W": e("f475w", "f814w")}


class Webb:
    """One tile: the three source lists on the PHATTER frame, partners between bands, predicted magnitudes of all Hubble rows."""

    def __init__(self, H, data, src, tile):
        self.tile, self.S, self.info = tile, {}, {}
        for b in ("f150w", "f090w", "f212n"):
            z = np.load(f"{src}/src_{b}_{tile}.npz"); T = z["T"]; s = dict(xy=plane(z["ra"], z["dec"]), mag=z["mag"], sn=T[:, 2] / T[:, 3], resid=T[:, 4], share=T[:, 5]); self.S[b] = s
        self.cover = {b: self._cover(H, data, tile, b) for b in ("f150w", "f090w", "f212n")}; self.ok = self.cover["f150w"] & self.cover["f090w"]
        for b, s in self.S.items():
            s["raw"] = s["xy"].copy(); t = cKDTree(s["xy"]); f = np.nonzero(H.frame & self.cover[b])[0]
            for step in range(2):  # second pass with the local shift applied before matching
                q, j = t.query(H.xy[f] + (0 if step == 0 else c), distance_upper_bound=0.06); g = np.isfinite(q); P, O = H.xy[f[g]], s["xy"][j[g]] - H.xy[f[g]]; tr = cKDTree(P)
                if step == 0:
                    c, _ = local(tr, O, H.xy[f]); c = np.nan_to_num(c)
            s["tr"], s["off"], s["fid"] = tr, O, f[g]; G, n = self._grid(tr, O, s["xy"]); s["shift"], s["nloc"] = G, n; s["xy"] = s["raw"] - G; s["tree"] = cKDTree(np.where(np.isfinite(s["xy"]), s["xy"], 1e6)); self.info[b] = (len(f), int(g.sum()))
        for a in ("f150w", "f090w"):
            for b in ("f150w", "f090w", "f212n"):
                if a != b:
                    q, j = self.S[b]["tree"].query(np.where(np.isfinite(self.S[a]["xy"]), self.S[a]["xy"], -1e6), distance_upper_bound=0.040); self.S[a]["to_" + b] = np.where(np.isfinite(q), j, -1); self.S[a]["d_" + b] = q
        self._predict(H)
        for b in ("f150w", "f090w"):  # rule 4: up to 4 known stars at the place of each Webb source, by row
            s = self.S[b]; o = "f090w" if b == "f150w" else "f150w"; q, j = self.known_tree.query(np.where(np.isfinite(s["xy"]), s["xy"], -1e6), k=4, distance_upper_bound=KNOWN_R); hit = np.isfinite(q); r = np.where(hit, self.known_row[np.minimum(j, len(self.known_row) - 1)], -1)
            p1 = self.pred[b][r]; pm = s["to_" + o]; m2 = np.where(pm >= 0, self.S[o]["mag"][pm], np.nan)[:, None]; p2 = self.pred[o][r]
            with np.errstate(all="ignore"):
                near = np.where(np.isfinite(p1), np.abs(p1 - s["mag"][:, None]) < KNOWN_M, np.where(np.isfinite(p2) & np.isfinite(m2), np.abs(p2 - m2) < KNOWN_M, True))  # no comparable band: counts as known
            s["known"] = np.where(hit & near, r, -1)

    def _cover(self, H, data, tile, b):
        m = mos.Mosaic(data, tile, b); m.grid = json.load(open(f"{data}/proc/grid_{b}_{tile}.json")); x, y = m.xy(H.D["ra"], H.D["dec"]); ix, iy = np.rint(x).astype(int), np.rint(y).astype(int); ny, nx = m.shape; ok = (ix > 14) & (iy > 14) & (ix < nx - 15) & (iy < ny - 15); v = np.zeros(H.n, bool); o = np.nonzero(ok)[0]; o = o[np.argsort(iy[o])]; g = np.ones(len(o), bool)
        for dy, dx in ((0, 0), (-10, 0), (10, 0), (0, -10), (0, 10)):
            w = m.im[iy[o] + dy, ix[o] + dx]; g &= np.isfinite(w) & (w != 0)
        v[o] = g; return v

    def _grid(self, tr, O, xy, step=3.0):
        lo, hi = xy.min(0) - 2 * step, xy.max(0) + 2 * step; n = np.ceil((hi - lo) / step).astype(int) + 1; g = np.stack(np.meshgrid(np.arange(n[0]), np.arange(n[1]), indexing="ij"), -1).reshape(-1, 2) * step + lo; c, k = local(tr, O, g); c = c.reshape(n[0], n[1], 2); k = k.reshape(n)
        u = (xy - lo) / step; i = np.floor(u).astype(int); f = u - i; out = 0
        for a in (0, 1):
            for b in (0, 1):
                out = out + c[i[:, 0] + a, i[:, 1] + b] * (np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]))[:, None]
        return out, k[i[:, 0], i[:, 1]]

    def _predict(self, H):
        """Expected F150W and F090W (AB) of every Hubble row from the running medians of M33's stars, with a correction that depends on magnitude."""
        D = H.D; h, i, j, g = (np.where(D[b + "_snr"] >= 3, D[b + "_vega"], np.nan) for b in ("f160w", "f814w", "f110w", "f475w")); self.pred, self.rel = {}, {}; use = H.R | H.B | H.frame
        for b, ref, c1, c2, sel in (("f150w", h, j - h, i - h, H.R), ("f090w", i, i - h, g - i, H.B | H.R)):
            s = self.S[b]; k = np.nonzero(sel & self.cover[b] & np.isfinite(ref))[0]; q, w = s["tree"].query(H.xy[k], distance_upper_bound=0.025); m = np.full(H.n, np.nan); m[k[np.isfinite(q)]] = s["mag"][w[np.isfinite(q)]]; d = m - ref; med = np.nanmedian(d); p = np.full(H.n, np.nan); fs = []
            for c in (c1, c2):
                ok = np.isfinite(d) & np.isfinite(c) & (np.abs(d - med) < 0.8); f = running(c, d, ok); ok &= np.abs(d - f(c)) < 0.4; f = running(c, d, ok); t = running(ref, d - f(c), ok); v = ref + f(c) + t(ref); p = np.where(np.isfinite(p), p, v); fs.append((f, t))
            self.pred[b], self.rel[b] = p, fs; self.info[b, "resid"] = (int(np.isfinite(m - p).sum()), float(np.nanmedian(m - p)), float(1.4826 * np.nanmedian(np.abs(m - p - np.nanmedian(m - p)))))
        r = np.nonzero(np.isfinite(self.pred["f150w"]) | np.isfinite(self.pred["f090w"]))[0]; self.known_row, self.known_tree = r, cKDTree(H.xy[r])


def local(tr, O, xy, drop=None, chunk=200000):
    """Median offset of the up to KMED nearest frame stars within R_NEAR (at least NMIN), without the star at the place itself if drop is set. Returns shift and number."""
    out, num = np.full((len(xy), 2), np.nan), np.zeros(len(xy), int)
    for a in range(0, len(xy), chunk):
        q, j = tr.query(xy[a: a + chunk], k=KMED + 1, distance_upper_bound=R_NEAR, workers=8); ok = np.isfinite(q)
        if drop is not None:
            ok &= drop[a: a + chunk, None] != np.r_[np.arange(len(O)), -1][np.minimum(j, len(O))]
        v = np.where(ok[..., None], O[np.minimum(j, len(O) - 1)], np.nan); n = ok.sum(1); num[a: a + chunk] = n
        with np.errstate(all="ignore"):
            g = n >= NMIN; r = np.full((len(n), 2), np.nan); r[g] = np.nanmedian(v[g], 1); out[a: a + chunk] = r
    return out, num


def still(W, b, xy, e):
    """Rule 3 negated: a Webb source within 0.040 arcsec with a brightness within 0.75 mag of the expected one."""
    q, j = W.S[b]["tree"].query(xy, k=6, distance_upper_bound=STILL_R, workers=8); m = np.r_[W.S[b]["mag"], np.nan][np.minimum(j, len(W.S[b]["mag"]))]
    with np.errstate(all="ignore"):
        return (np.isfinite(q) & (np.abs(m - e[:, None]) < STILL_M)).any(1)


def pairs(W, b, xy, e, row, sig, dmin=DMIN):
    """All pairs that meet rules 1-5 for places xy (PHATTER frame) with expected magnitude e in band b, own Hubble row, and position error sig. Then rule 6. Returns a structured array."""
    s = W.S[b]; o = "f090w" if b == "f150w" else "f150w"; good = np.isfinite(e) & np.isfinite(xy).all(1) & np.isfinite(sig); k = np.nonzero(good)[0]; k = k[~still(W, b, xy[k], e[k])]; out = []
    for a in range(0, len(k), 20000):
        kk = k[a: a + 20000]; q, j = s["tree"].query(xy[kk], k=160, distance_upper_bound=DMAX, workers=8); m = np.r_[s["mag"], np.nan][np.minimum(j, len(s["mag"]))]
        with np.errstate(all="ignore"):
            g = np.isfinite(q) & (np.abs(m - e[kk][:, None]) < TOL) & (q >= dmin) & (q >= NSIG * sig[kk][:, None])
        x, c = np.nonzero(g); out.append(np.c_[kk[x], j[x, c], q[x, c]])
    P = np.concatenate(out) if out else np.zeros((0, 3)); i, w, d = P[:, 0].astype(int), P[:, 1].astype(int), P[:, 2]
    K = s["known"][w]; other = ((K >= 0) & (K != row[i][:, None])).any(1); p2 = s["to_" + o][w]; sn2 = np.where(p2 >= 0, W.S[o]["sn"][p2], 0); same = (p2 >= 0) & (sn2 >= SN_SAME) & (s["d_" + o][w] < SAME_R); p3 = s["to_f212n"][w]; same |= ~((p2 >= 0) & (sn2 >= SN_SAME)) & (p3 >= 0) & (s["d_f212n"][w] < SAME_R)
    g = ~other & same; i, w, d = i[g], w[g], d[g]; na = np.bincount(i, minlength=len(xy)); nb = np.bincount(w, minlength=len(s["mag"])); r = np.argsort(d, kind="stable"); ui, uw = set(), set(); keep = []
    for t in r:
        if i[t] not in ui and w[t] not in uw:
            keep.append(t); ui.add(i[t]); uw.add(w[t])
    keep = np.array(keep, int); R = np.zeros(len(keep), dtype=[("i", int), ("row", int), ("w", int), ("d", float), ("dx", float), ("dy", float), ("alt", int), ("dm", float)]); i, w, d = i[keep], w[keep], d[keep]
    R["i"], R["row"], R["w"], R["d"], R["alt"], R["dm"] = i, row[i], w, d, na[i] + nb[w] - 2, s["mag"][w] - e[i]; R["dx"], R["dy"] = (s["xy"][w] - xy[i]).T
    return R


class Sigma:
    """Position error per axis from the central offsets of M33's stars, by expected magnitude and crowding (half-magnitude bins, three crowding classes)."""

    def __init__(self, W, b, H, sample, crowd):
        k = np.nonzero(sample & W.ok & np.isfinite(W.pred[b]))[0]; q, j = W.S[b]["tree"].query(H.xy[k], distance_upper_bound=0.045, workers=8); g = np.isfinite(q); m = W.S[b]["mag"][np.minimum(j, len(W.S[b]["mag"]) - 1)]; g &= np.abs(m - W.pred[b][k]) < 0.4; O = W.S[b]["xy"][j[g]] - H.xy[k[g]]; e, c = W.pred[b][k[g]], crowd[k[g]]
        self.edges = np.arange(16.0, 27.01, 0.5); self.c = np.array([0.1, 0.3]); self.T = np.full((len(self.edges) - 1, 3), np.nan); self.N = np.zeros_like(self.T, int); self.med = np.median(O, 0); self.share = float(g.mean())
        for a in range(len(self.edges) - 1):
            for t in range(3):
                s = (e >= self.edges[a]) & (e < self.edges[a + 1]) & (np.searchsorted(self.c, c) == t); self.N[a, t] = s.sum()
                if s.sum() >= 60:
                    self.T[a, t] = max(0.001, 1.4826 * np.median(np.abs(O[s] - np.median(O[s], 0))))
        for t in range(3):
            v = self.T[:, t]; g = np.isfinite(v); self.T[:, t] = np.interp(np.arange(len(v)), np.nonzero(g)[0], v[g]) if g.any() else np.nan

    def __call__(self, e, c):
        a = np.clip(np.searchsorted(self.edges, np.nan_to_num(e, nan=20.0), side="right") - 1, 0, len(self.T) - 1); return np.where(np.isfinite(e), self.T[a, np.searchsorted(self.c, c)], np.nan)
