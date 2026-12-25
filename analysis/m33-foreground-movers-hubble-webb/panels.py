"""Shuffled, unlabelled panels for the blind judge (docs/judge_rule.md): the nine stars of the first count, six still stars and six planted movers. Planted: a still star's light is taken out of the Hubble images and put back
0.065-0.30 arcsec away, so the ticks (at the false place) are right for it. usage: gates.py arguments, then first_count.json, tools dir, cut-out dir, panel dir, key.json"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore"); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, sys.argv[8])
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import gates as G
import mos
import mover as V
from get_head import get, head

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); D = H.D; C = json.load(open(sys.argv[7])); O, OUT = Path(sys.argv[9]), Path(sys.argv[10]); O.mkdir(parents=True, exist_ok=True); OUT.mkdir(parents=True, exist_ok=True); r = np.random.default_rng(77)
BY = {w.tile: w for w in Ws}; HM = {}; U = "https://archive.stsci.edu/hlsps/phatter/hlsp_phatter_hst_"
for b, n in (("F814W", "acs-wfc_m33_f814w"), ("F160W", "wfc3-ir_m33_f160w")): h, off = head(U + n + "_v1_drz.fits"); HM[b] = (U + n + "_v1_drz.fits", h, off, WCS(h, naxis=2))


def hubble(row, b):
    """Cut-out of +-3 arcsec with its WCS shifted so that the PHATTER stars in it sit on their catalogue places."""
    u, h, off, w = HM[b]; sc = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600); nx = h["NAXIS1"]; x, y = (float(v) for v in w.all_world2pix(D["ra"][row], D["dec"][row], 0)); k = int(3.0 / sc); y0, x0 = round(y) - k, round(x) - k; n = 2 * k + 1; f = O / f"j_{row}_{b}.npy"
    if not f.exists():
        A = off + (y0 * nx + x0) * 4; d = np.frombuffer(get(u, A, off + ((y0 + n - 1) * nx + x0 + n) * 4), ">f4"); np.save(f, np.stack([d[j * nx: j * nx + n] for j in range(n)]).astype("f4"))
    im = np.load(f); T = np.array(w.pixel_scale_matrix) * 3600; k = np.array(cKDTree(H.xy).query_ball_point(H.xy[row], 2.6)); m = D[b.lower() + "_vega"]; k = k[(m[k] < m[row] + 2) & (k != row)] if np.isfinite(m[row]) else k[np.argsort(m[k])[:15]]; ra, de = V.sky(H.xy[k]); px, py = w.all_world2pix(ra, de, 0); px, py = px - x0, py - y0; sh = np.zeros(2)
    if len(k) >= 4:
        ix, iy = np.rint(px).astype(int), np.rint(py).astype(int); hh = 8; g = (ix > hh) & (iy > hh) & (ix < n - hh - 1) & (iy < n - hh - 1); S = np.stack([im[j - hh:j + hh + 1, i - hh:i + hh + 1] for i, j in zip(ix[g], iy[g])]) if g.any() else np.zeros((0, 17, 17)); d = mos.centroid(S, sc) - np.c_[px - ix, py - iy][g] if g.any() else np.zeros((0, 2)); d = d[np.isfinite(d).all(1) & (np.hypot(*d.T) * sc < 0.12)]; sh = np.median(d, 0) if len(d) >= 4 else sh
    return im, np.linalg.inv(T), np.array([x - x0, y - y0]) + sh, sc


GRID = np.linspace(-1.5, 1.5, 151)  # arcsec, 0.02 per step
def view(im, J, c, move=(0, 0)):
    """Resampled with north up and east left around the pixel place c; J = arcsec to pixel."""
    E, N = np.meshgrid(-GRID, GRID); p = J @ np.stack([E.ravel() + move[0], N.ravel() + move[1]]); return ndimage.map_coordinates(np.nan_to_num(im), [c[1] + p[1], c[0] + p[0]], order=3, mode="nearest").reshape(E.shape)


def webb(tile, xy):
    W = BY[tile]; s = W.S["f150w"]; j = int(s["tree"].query(xy)[1]); m = mos.Mosaic(a["data"], tile, "f150w"); m.grid = json.load(open(f"{a['data']}/proc/grid_f150w_{tile}.json")); ra, de = V.sky(xy[None] + s["shift"][j]); x, y = m.xy(ra, de); T = np.array(m.wcs.pixel_scale_matrix) * 3600; k = int(3 / m.scale); ix, iy = round(float(x[0])), round(float(y[0])); return np.array(m.im[iy - k:iy + k + 1, ix - k:ix + k + 1]), np.linalg.inv(T), np.array([x[0] - ix + k, y[0] - iy + k]), m.scale


def star_light(im, c, sc, rad=0.33):
    yy, xx = np.mgrid[:im.shape[0], :im.shape[1]]; rr = np.hypot(xx - c[0], yy - c[1]) * sc; bg = np.median(im[(rr > 0.35) & (rr < 0.6)]); return (im - bg) * np.clip((rad - rr) / 0.10, 0, 1)


items = [dict(kind="star", row=c["row"], tile=c["tile"], d=[c["dx"], c["dy"]]) for c in C]; used = set(q["row"] for q in items); W = Ws[0]
for kind in ["still"] * 6 + ["planted"] * 6:  # magnitude of a randomly drawn star of the first count
    c = C[r.integers(len(C))]; W = BY[c["tile"]]; s = W.S["f150w"]; t = cKDTree(H.xy[H.D["f160w_vega"] < c["f160w_vega"] + 1.5]); k = np.nonzero(H.R & W.ok & (np.abs(D["f160w_vega"] - c["f160w_vega"]) < 0.3) & (D["f814w_snr"] > 5) & (np.abs(D["f160w_crowd"] - c["f160w_crowd"]) < 0.2))[0]; k = k[r.permutation(len(k))]
    for row in k:
        q, w = s["tree"].query(H.xy[row]); alone = t.query(H.xy[row], k=2)[0][1] > 0.25
        if q < 0.006 and abs(s["mag"][w] - W.pred["f150w"][row]) < 0.2 and alone and row not in used: break
    used.add(int(row)); d = np.exp(r.uniform(np.log(0.065), np.log(0.30))); th = r.uniform(0, 2 * np.pi); items.append(dict(kind=kind, row=int(row), tile=c["tile"], d=[d * np.cos(th), d * np.sin(th)] if kind == "planted" else [0, 0]))
key = {}
for i, n in enumerate(r.permutation(len(items))):
    q = items[n]; row = q["row"]; xy = H.xy[row].copy(); d = np.array(q["d"]); P = []
    if q["kind"] == "planted": xy = xy - d
    for b in ("F814W", "F160W"):
        im, J, c, sc = hubble(row, b)
        if q["kind"] == "planted":
            L = star_light(im, c, sc); p = J @ (-d); im = im - L + ndimage.shift(L, (p[1], p[0]), order=3, mode="constant"); c = c + p
        P.append(view(im, J, c))
    im, J, c, sc = webb(q["tile"], xy); sharp = view(im, J, c); blur = ndimage.gaussian_filter(sharp, np.sqrt(0.145 ** 2 - 0.05 ** 2) / 2.355 / 0.02); P += [blur, sharp]
    fig, ax = plt.subplots(1, 4, figsize=(14, 3.75))
    for A, v, t in zip(ax, P, ("A Hubble F814W", "B Hubble F160W", "C Webb F150W blurred", "D Webb F150W")):
        lo, hi = np.percentile(v, 8), max(np.percentile(v, 99.7), 1e-9); core = v[60:91, 60:91].max(); hi = min(hi, lo + 1.6 * (core - lo)) if core > lo else hi; A.imshow(np.arcsinh(np.clip((v - lo) / (hi - lo), 0, 1.2) * 3), origin="lower", cmap="gray", extent=(1.5, -1.5, -1.5, 1.5)); A.set_title(t, fontsize=10)
        for x0, y0, x1, y1 in ((.15, 0, .35, 0), (-.15, 0, -.35, 0), (0, .15, 0, .35), (0, -.15, 0, -.35)): A.plot([x0, x1], [y0, y1], color="#ff4040", lw=1.2)
        A.set_xlim(1.5, -1.5); A.set_ylim(-1.5, 1.5); A.set_xticks([-1, 0, 1]); A.set_yticks([-1, 0, 1]); A.tick_params(labelsize=7)
    plt.tight_layout(pad=0.5); plt.savefig(OUT / f"{i + 1:02d}.png", dpi=95); plt.close(); key[f"{i + 1:02d}"] = q
json.dump(key, open(sys.argv[11], "w"), indent=1); print("pictures", len(key))
