"""Position of a star at every Webb date, on the PHATTER frame through the M33 stars of the F150W list of December 2026, with the scatter of M33 stars of similar brightness as the error.
Predicted place at each date: straight line between the Hubble place (2017.9) and the place of December 2026. usage: gates.py arguments, then first_count.json, old_webb.json, tools dir, cut-out dir, out.json, row[,row...]"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore"); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, sys.argv[9])
import fetch
import gates as G
import mos
import mover as V

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); C = {c["row"]: c for c in json.load(open(sys.argv[7]))}; OLD = json.load(open(sys.argv[8])); O = Path(sys.argv[10]); O.mkdir(parents=True, exist_ok=True); BOX = 9.0
yr = lambda mjd: 2000 + (mjd - 51544.5) / 365.25


def old_cut(k, h, row, x, y):
    """Cut-out of +-BOX arcsec by a byte range; saved."""
    s = fits.Header.fromstring(h["hdr"]); sc = float(np.sqrt(s["PIXAR_A2"])); nx, ny = s["NAXIS1"], s["NAXIS2"]; n = int(BOX / sc); x0, x1, y0, y1 = max(int(x) - n, 0), min(int(x) + n, nx), max(int(y) - n, 0), min(int(y) + n, ny); f = O / f"{row}_{k.split('/')[-1][:-9]}.npy"
    if not f.exists():
        A, B = h["off"] + (y0 * nx + x0) * 4, h["off"] + ((y1 - 1) * nx + x1) * 4; d = fetch.get("https://stpubdata.s3.amazonaws.com/" + k, headers={"Range": f"bytes={A}-{B - 1}"}, timeout=600); assert len(d) == B - A; v = np.frombuffer(d, ">f4"); np.save(f, np.stack([v[j * nx: j * nx + x1 - x0] for j in range(y1 - y0)]).astype("f4"))
    return np.load(f), WCS(s, naxis=2), sc, x0, y0, s["PIXAR_SR"] * 1e6


def measure(im, sc, px, py, half=16):
    """Centroid of the peak nearest to each expected pixel place: offset in pixels (NaN if none within 0.10 arcsec), and aperture flux there."""
    n = 2 * half + 1; S = np.full((len(px), n, n), np.nan, np.float32); ix, iy = np.rint(px).astype(int), np.rint(py).astype(int)
    for j in range(len(px)):
        A, B = iy[j] - half, ix[j] - half; y0, y1, x0, x1 = max(A, 0), min(A + n, im.shape[0]), max(B, 0), min(B + n, im.shape[1])
        if y1 > y0 and x1 > x0: S[j, y0 - A: y1 - A, x0 - B: x1 - B] = im[y0:y1, x0:x1]
    S[S == 0] = np.nan; fx, fy = px - ix, py - iy; c = mos.centroid(S, sc) - np.c_[fx, fy]; c[np.hypot(*c.T) * sc > 0.10] = np.nan; return c, mos.photometry(S, fx + np.nan_to_num(c[:, 0]), fy + np.nan_to_num(c[:, 1]), sc)


print("Note added after the red team: this table takes one mean Hubble date, 2017.9, for every star. The infrared date of T star 11342512 is 2017.63, so its 'predicted place' here is about 10 mas off and the agreement within 1.3 mas is a coincidence; the line with the true date is in astrom_T.txt and on the page.")
out = {}
for row in map(int, sys.argv[12].split(",")):
    c = C[row]; W = [w for w in Ws if w.tile == c["tile"]][0]; s = W.S["f150w"]; p0 = H.xy[row]; p1 = p0 + [c["dx"], c["dy"]]; w = int(s["tree"].query(p1)[1]); k = np.array(s["tree"].query_ball_point(p0, BOX * 1.2)); k = k[(k != w) & (np.abs(s["mag"][k] - s["mag"][w]) < 2.0)]
    lone = cKDTree(s["xy"][(s["mag"] < s["mag"][w] + 2.5) & np.isfinite(s["xy"]).all(1)]).query(s["xy"][k], k=2)[0][:, 1] > 0.20; k = k[lone]; out[row] = []
    print("\n%s %d F150W %.2f, M33 comparison stars %d" % (c["type"], row, s["mag"][w], len(k)))
    L = [(q, h, x, y) for q, h in OLD.items() for r, x, y in h["hit"] if r == row and "nircam" in q and "-c1001" not in q]
    for q, h, x, y in sorted(L, key=lambda z: z[1]["mjd"]):
        im, wcs, sc, x0, y0, jy = old_cut(q, h, row, x, y); t = yr(h["mjd"]); name = "%s %s %s" % (h["date"], h["filt"], q.split("/")[-1][:12])
        if np.isfinite(im).mean() < .3 or (im != 0).mean() < .3: print("  ", name, "no data here"); continue
        f = (t - G.T_HST) / (G.T_JWST - G.T_HST); pred = p0 + f * (p1 - p0); xy = np.r_[[pred], [p0], [p1], s["xy"][k]]; ra, de = V.sky(xy); px, py = wcs.all_world2pix(ra, de, 0); px, py = px - x0, py - y0
        for _ in range(4):  # local shift from the comparison stars
            m, P = measure(im, sc, px, py); g = np.isfinite(m[3:]).all(1)
            if g.sum() < 8: break
            sh = np.nanmedian(m[3:][g], 0); px, py = px + sh[0], py + sh[1]
        if g.sum() < 8: print("  ", name, "too few comparison stars", g.sum()); continue
        # pixel to sky directions at the star
        J = np.linalg.inv(np.array(wcs.pixel_scale_matrix)) / 3600; T = np.linalg.inv(J); sky = lambda d: d @ T.T; r = sky(m[3:][g]) * 1000; mg = 8.90 - 2.5 * np.log10(np.clip(P[:, 0], 1e-9, None) * jy); near = np.argsort(np.abs(s["mag"][k][g] - s["mag"][w]))[:40]; sd = 1.4826 * np.median(np.abs(r[near] - np.median(r[near], 0)), 0); d = sky(m[:3]) * 1000
        fl = lambda i: P[i, 0] / P[i, 2] if np.isfinite(P[i, 0]) else np.nan; col = mg[3:][g] - s["mag"][k][g]
        print("  ", name, "%.3f" % t, "stars", g.sum(), "| source at the predicted place: off by (%.1f, %.1f) mas, star-to-star scatter (%.1f, %.1f); S/N %.0f, mag - F150W %.2f (M33 stars %.2f); part of the way covered %.2f +- %.2f, expected %.2f" % (*d[0], *sd, fl(0), mg[0] - s["mag"][w], np.nanmedian(col), f + d[0] @ (p1 - p0) / 1000 / ((p1 - p0) ** 2).sum(), np.hypot(*sd) / 2 ** .5 / 1000 / np.hypot(*(p1 - p0)), f))
        out[row].append(dict(file=q.split("/")[-1], date=h["date"], t=t, filt=h["filt"], pred=pred.tolist(), off=d[0].tolist(), sd=sd.tolist(), pos=(pred + d[0] / 1000).tolist(), mag=float(mg[0]), dcol=float(mg[0] - s["mag"][w]), field=float(np.nanmedian(col)), n=int(g.sum())))
json.dump(out, open(sys.argv[11], "w"), indent=1)
