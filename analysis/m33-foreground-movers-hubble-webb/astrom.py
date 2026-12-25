"""Position, motion and parallax of the T star from its own centroids: Hubble F160W (August 2017), Webb F210M and F430M (January 2024), Webb F150W, F090W, F212N, F360M, F430M (December 2026).
All on the frame of the same M33 stars (F150W list of December 2026). The error of each point is the star-to-star scatter of M33 stars of similar brightness, with a floor added in the fit variants.
usage: gates.py arguments, then first_count.json, tools dir, cut-out dir, epochs_T.json, hst_dates dir, out.json, row"""
import csv
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore"); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, sys.argv[8])
import fetch
import gates as G
import mos
import mover as V

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); row = int(sys.argv[13]); c = {q["row"]: q for q in json.load(open(sys.argv[7]))}[row]; O = Path(sys.argv[9]); O.mkdir(parents=True, exist_ok=True); BOX = 9.0
yr = lambda mjd: 2000 + (mjd - 51544.5) / 365.25; W = [w for w in Ws if w.tile == c["tile"]][0]; s = W.S["f150w"]; p0 = H.xy[row]; p1 = p0 + [c["dx"], c["dy"]]; w = int(s["tree"].query(p1)[1]); fin = np.isfinite(s["xy"]).all(1)


def centroids(im, sc, px, py, half, start):
    n = 2 * half + 1; S = np.full((len(px), n, n), np.nan, np.float32); ix, iy = np.rint(px).astype(int), np.rint(py).astype(int)
    for j in range(len(px)):
        A, B = iy[j] - half, ix[j] - half; y0, y1, x0, x1 = max(A, 0), min(A + n, im.shape[0]), max(B, 0), min(B + n, im.shape[1])
        if y1 > y0 and x1 > x0: S[j, y0 - A: y1 - A, x0 - B: x1 - B] = im[y0:y1, x0:x1]
    S[S == 0] = np.nan; d = mos.centroid(S, sc) - np.c_[px - ix, py - iy]; d[np.hypot(*d.T) * sc > start] = np.nan; return d


def place(im, wcs, sc, x0, y0, guess, dmag, lone, half, start=0.10):
    """Place of the star near guess on the common frame, scatter of the comparison stars, their number."""
    k = np.nonzero(fin & (np.hypot(*(s["xy"] - guess).T) < BOX))[0]; k = k[(k != w) & (np.abs(s["mag"][k] - s["mag"][w]) < dmag)]; t = cKDTree(s["xy"][fin & (s["mag"] < s["mag"][w] + 2.5)]); k = k[t.query(s["xy"][k], k=2)[0][:, 1] > lone]
    ra, de = V.sky(np.r_[[guess], s["xy"][k]]); px, py = wcs.all_world2pix(ra, de, 0); px, py = px - x0, py - y0; T = np.array(wcs.pixel_scale_matrix) * 3600
    for _ in range(5):
        m = centroids(im, sc, px, py, half, start); g = np.isfinite(m[1:]).all(1); sh = np.nanmedian(m[1:][g], 0); px, py = px + sh[0], py + sh[1]
    r = m[1:][g] @ T.T * 1000; r = r - np.median(r, 0); near = np.argsort(np.hypot(*(s["xy"][k][g] - guess).T)); sd = 1.4826 * np.median(np.abs(r), 0); return guess + m[0] @ T.T, sd, int(g.sum())


P = []
# Hubble F160W: a wider cut-out of the PHATTER mosaic
f = O / f"{row}_F160W_wide.npz"
if not f.exists():
    import get_head
    u = "https://archive.stsci.edu/hlsps/phatter/hlsp_phatter_hst_wfc3-ir_m33_f160w_v1_drz.fits"; h, off = get_head.head(u); wc = WCS(h, naxis=2); sc = float(np.sqrt(abs(np.linalg.det(wc.pixel_scale_matrix))) * 3600); nx = h["NAXIS1"]; x, y = (float(v) for v in wc.all_world2pix(c["ra"], c["dec"], 0)); n = int(BOX / sc); x0, y0 = int(x) - n, int(y) - n; A = off + (y0 * nx + x0) * 4; B = off + ((y0 + 2 * n) * nx + x0 + 2 * n + 1) * 4
    v = np.frombuffer(fetch.get(u, headers={"Range": f"bytes={A}-{B - 1}"}, timeout=600), ">f4"); np.savez(f, im=np.stack([v[j * nx: j * nx + 2 * n + 1] for j in range(2 * n + 1)]).astype("f4"), x0=x0, y0=y0, hdr=wc.to_header_string(relax=True))
z = np.load(f); wc = WCS(fits.Header.fromstring(str(z["hdr"]))); sc = float(np.sqrt(abs(np.linalg.det(wc.pixel_scale_matrix))) * 3600)
D = [r for r in csv.DictReader(open(Path(sys.argv[11]) / f"hst_{row}.csv"))]; dt = np.array([float(r["time_bounds_lower"]) for r in D if r["energy_bandpassName"] == "F160W" and r["proposal_id"] == "14610" and r["time_bounds_lower"]]); t160 = yr(np.median(dt)); print("F160W dates", np.unique(yr(dt).round(4)))
for dmag, lone in ((1.0, 0.40), (2.0, 0.40), (2.0, 0.30)):
    q, sd, n = place(z["im"], wc, sc, int(z["x0"]), int(z["y0"]), p0, dmag, lone, 8, 0.15); print("Hubble F160W, stars within %.1f mag, alone within %.2f arcsec: place minus PHATTER (%.1f, %.1f) mas, scatter (%.1f, %.1f), n %d" % (dmag, lone, *((q - p0) * 1000), *sd, n))
    if (dmag, lone) == (2.0, 0.40): P.append(("Hubble F160W", t160, q, sd / 1000, n))
for e in json.load(open(sys.argv[10]))[str(row)]: P.append(("Webb " + e["filt"], e["t"], np.array(e["pos"]), np.array(e["sd"]) / 1000, e["n"]))
HD = json.load(open(Path(a["data"]) / "l3_hdrs.json"))
for b in ("f150w", "f090w", "f212n", "f360m", "f430m"):
    k = [k for k in HD if f"-{W.tile}_" in k and k.endswith(f"clear-{b}_i2d.fits")][0]; m = mos.Mosaic(a["data"], W.tile, b); mjd = [float(m.primary[x]) for x in ("EXPSTART", "EXPMID", "EXPEND") if x in m.primary]; t = yr(np.mean([mjd[0], mjd[-1]])); x, y = m.xy(np.array([c["ra"]]), np.array([c["dec"]])); n = int(BOX / m.scale); x0, y0 = max(int(x[0]) - n, 0), max(int(y[0]) - n, 0); im = np.array(m.im[y0:y0 + 2 * n, x0:x0 + 2 * n], dtype="f4")
    q, sd, n = place(im, m.wcs, m.scale, x0, y0, p1, 2.0, 0.20, 16); P.append(("Webb " + b.upper(), t, q, sd / 1000, n))
print("\nband          year      east      north (arcsec from the Hubble F160W place)   scatter of M33 stars (mas)  n")
for n, t, q, sd, k in P: print("%-13s %.4f  %8.4f %8.4f   %.1f %.1f   %d" % (n, t, *(q - P[0][2]), *(sd * 1000), k))


def factors(t):
    e = get_body_barycentric("earth", Time(t, format="jyear", scale="tdb")).xyz.to_value("au"); ra, de = np.radians(c["ra"]), np.radians(c["dec"]); return np.array([e[0] * np.sin(ra) - e[1] * np.cos(ra), e[0] * np.cos(ra) * np.sin(de) + e[1] * np.sin(ra) * np.sin(de) - e[2] * np.cos(de)])


def fit(P, floor, plx=True):
    """Weighted least squares: 2 places, 2 motions and the parallax. Points of one date are averaged first with the best band's error, since their errors are not independent of the frame."""
    E = {}
    for n, t, q, sd, k in P: E.setdefault(round(t, 1), []).append((t, q, np.hypot(sd, floor)))
    A, y = [], []
    for v in E.values():
        wt = np.array([1 / x[2] ** 2 for x in v]); q = (np.array([x[1] for x in v]) * wt).sum(0) / wt.sum(0); er = np.maximum(1 / np.sqrt(wt.sum(0)), np.min([x[2] for x in v], 0) / 1.0); t = np.mean([x[0] for x in v]); pf = factors(t)
        for i in (0, 1): A.append(np.r_[np.eye(2)[i], np.eye(2)[i] * (t - 2022), pf[i] if plx else 0] / er[i]); y.append((q[i] - p0[i]) / er[i])
    A, y = np.array(A), np.array(y); A = A if plx else A[:, :4]; C = np.linalg.inv(A.T @ A); x = C @ A.T @ y; return x, np.sqrt(np.diag(C)), float(((y - A @ x) ** 2).sum()), len(y) - A.shape[1]


print(); out = dict(points=[dict(band=n, t=t, pos=q.tolist(), err=sd.tolist(), n=k) for n, t, q, sd, k in P])
for n, t, *_ in P[:1] + [p for p in P if "F210M" in p[0]] + P[-5:-4]: print("parallax factors %.3f" % t, factors(t).round(3))
for floor in (0.0, 0.001, 0.002, 0.003):
    x, e, c2, dof = fit(P, floor); _, _, c0, d0 = fit(P, floor, False); print("floor %.0f mas: motion (%.2f +- %.2f, %.2f +- %.2f) mas/yr, parallax %.2f +- %.2f mas, chi2 %.1f for %d; without parallax chi2 %.1f for %d" % (floor * 1000, x[2] * 1000, e[2] * 1000, x[3] * 1000, e[3] * 1000, x[4] * 1000, e[4] * 1000, c2, dof, c0, d0)); out["floor%d" % (floor * 1000)] = dict(x=x.tolist(), e=e.tolist(), chi2=c2, dof=dof, chi2_no_plx=c0)
print("\nwith the PHATTER place (error 2.5 mas, from its scatter against Webb for such stars) instead of the F160W centroid:"); Q = [("PHATTER", t160, p0, np.array([.0025, .0025]), 0)] + P[1:]
for floor in (0.0, 0.002):
    x, e, c2, dof = fit(Q, floor); _, _, c0, d0 = fit(Q, floor, False); print("floor %.0f mas: motion (%.2f +- %.2f, %.2f +- %.2f) mas/yr, parallax %.2f +- %.2f mas, chi2 %.1f for %d; without parallax chi2 %.1f for %d" % (floor * 1000, x[2] * 1000, e[2] * 1000, x[3] * 1000, e[3] * 1000, x[4] * 1000, e[4] * 1000, c2, dof, c0, d0)); out["phatter_floor%d" % (floor * 1000)] = dict(x=x.tolist(), e=e.tolist(), chi2=c2, dof=dof, chi2_no_plx=c0)
json.dump(out, open(sys.argv[12], "w"), indent=1)
