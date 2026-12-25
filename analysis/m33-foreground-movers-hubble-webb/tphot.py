"""T star: (1) F405N (4.05 micron, public level 3 mosaic of program 9622) against F360M and F430M, relative to M33 stars nearby; (2) F814W in the Hubble image, fitted at the place where the star was on the F814W date,
together with all its neighbours at their Webb places (the catalogue measured F814W at the infrared place, half a year earlier). usage: gates.py arguments, then first_count.json, tools dir, cut-out dir, astrom_T.json, hst csv, out.json"""
import csv
import json
import sys
import urllib.parse
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore"); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, sys.argv[8])
import fetch
import gates as G
import mos
import mover as V
from get_head import get, head

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); D = H.D; T = 11342512; O = Path(sys.argv[9]); c = {q["row"]: q for q in json.load(open(sys.argv[7]))}[T]; W = [w for w in Ws if w.tile == c["tile"]][0]; s = W.S["f150w"]; fin = np.isfinite(s["xy"]).all(1); p1 = H.xy[T] + [c["dx"], c["dy"]]; w = int(s["tree"].query(p1)[1]); out = {}
S3 = "https://stpubdata.s3.amazonaws.com/"
# ---- (1)
f = O / "T_F405N.npz"
if not f.exists():
    x = ET.fromstring(fetch.get(S3 + "?" + urllib.parse.urlencode({"list-type": "2", "prefix": "jwst/public/jw09622/L3/t/o007/"}), timeout=60)); ns = {"a": x.tag.split("}")[0][1:]}; K = [k.find("a:Key", ns).text for k in x.findall("a:Contents", ns)]; k = [q for q in K if "f405n" in q and q.endswith("i2d.fits")]; print(k); u = S3 + k[0]; h, off = head(u); wc = WCS(h, naxis=2); nx = h["NAXIS1"]; x, y = (float(v) for v in wc.all_world2pix(c["ra"], c["dec"], 0)); n = int(16 / np.sqrt(h["PIXAR_A2"])); x0, y0 = max(int(x) - n, 0), max(int(y) - n, 0); d = np.frombuffer(get(u, off + (y0 * nx + x0) * 4, off + ((y0 + 2 * n - 1) * nx + x0 + 2 * n) * 4), ">f4")
    np.savez(f, im=np.stack([d[j * nx: j * nx + 2 * n] for j in range(2 * n)]).astype("f4"), x0=x0, y0=y0, hdr=h.tostring(), key=k[0])
z = np.load(f); h = fits.Header.fromstring(str(z["hdr"])); M = {"F405N": (z["im"], WCS(h, naxis=2), float(np.sqrt(h["PIXAR_A2"])), int(z["x0"]), int(z["y0"]), h["PIXAR_SR"] * 1e6)}
for b in ("f360m", "f430m"): m = mos.Mosaic(a["data"], W.tile, b); M[b.upper()] = (m.im, m.wcs, m.scale, 0, 0, m.jy)
k = np.nonzero(fin & (np.hypot(*(s["xy"] - p1).T) < 13) & (np.abs(s["mag"] - 20.8) < 1.3))[0]; k = k[(k != w) & (cKDTree(s["xy"][fin & (s["mag"] < 23.5)]).query(s["xy"][k], k=2)[0][:, 1] > 0.25)]; mag, sn = {}, {}
for b, (im, wc, sc, x0, y0, jy) in M.items():
    ra, de = V.sky(np.r_[[s["xy"][w]], s["xy"][k]]); x, y = wc.all_world2pix(ra, de, 0); x, y = x - x0, y - y0; sh = np.zeros(2); hh = 16
    for _ in range(3):
        ix, iy = np.rint(x + sh[0]).astype(int), np.rint(y + sh[1]).astype(int); g = (ix > hh) & (iy > hh) & (ix < im.shape[1] - hh - 1) & (iy < im.shape[0] - hh - 1); S = np.stack([np.array(im[j - hh:j + hh + 1, i - hh:i + hh + 1]) if q else np.full((2 * hh + 1,) * 2, np.nan) for i, j, q in zip(ix, iy, g)]).astype("f4"); S[S == 0] = np.nan; d = mos.centroid(S, sc) - np.c_[x + sh[0] - ix, y + sh[1] - iy]; q = d[1:][np.hypot(*d[1:].T) * sc < 0.12]; sh = sh + np.nanmedian(q, 0)
    ix, iy = np.rint(x + sh[0]).astype(int), np.rint(y + sh[1]).astype(int); S = np.stack([np.array(im[j - hh:j + hh + 1, i - hh:i + hh + 1]) if q else np.full((2 * hh + 1,) * 2, np.nan) for i, j, q in zip(ix, iy, g)]).astype("f4"); P = mos.photometry(S, x + sh[0] - ix, y + sh[1] - iy, sc); mag[b] = 8.90 - 2.5 * np.log10(np.clip(P[:, 0], 1e-9, None) * jy); sn[b] = P[0, 0] / P[0, 2]
for p, q in (("F360M", "F430M"), ("F360M", "F405N"), ("F405N", "F430M")):
    v = mag[p] - mag[q]; r = v[1:][np.isfinite(v[1:])]; md = np.median(r); sd = 1.4826 * np.median(np.abs(r - md)); er = float(np.hypot(sd, 1.0857 * np.hypot(1 / sn[p], 1 / sn[q]))); print("(1) %s-%s of the T star %.2f, M33 stars nearby %.2f +- %.2f (n %d), difference %.2f +- %.2f; S/N %.0f %.0f" % (p, q, v[0], md, sd, len(r), v[0] - md, er, sn[p], sn[q])); out[p + "-" + q] = dict(star=float(v[0]), field=float(md), sd=float(sd), n=len(r), diff=float(v[0] - md), err=er)
with open(sys.argv[13], "w", newline="") as fo:
    q = csv.writer(fo, lineterminator="\n"); q.writerow(["role", "east_arcsec", "north_arcsec", "f150w_ab_aperture", "f360m_ab_aperture", "f405n_ab_aperture", "f430m_ab_aperture"])
    for i, j in enumerate(np.r_[w, k]):
        if all(np.isfinite(mag[b][i]) for b in mag): q.writerow(["T star" if i == 0 else "M33 star", *("%.3f" % v for v in s["xy"][j] - p1), "%.3f" % s["mag"][j], *("%.3f" % mag[b][i] for b in ("F360M", "F405N", "F430M"))])
# ---- (2)
yr = lambda mjd: 2000 + (mjd - 51544.5) / 365.25; t814 = yr(np.mean([float(r["time_bounds_lower"]) for r in csv.DictReader(open(sys.argv[11])) if r["energy_bandpassName"] == "F814W" and r["proposal_id"] == "14610"])); A = json.load(open(sys.argv[10])); X = A["phatter_floor0"]["x"]; t160 = A["points"][0]["t"]; there = H.xy[T] + np.array(X[2:4]) * (t814 - t160)
u = "https://archive.stsci.edu/hlsps/phatter/hlsp_phatter_hst_acs-wfc_m33_f814w_v1_drz.fits"; f = O / "T_F814W_wide.npz"
if not f.exists():
    h, off = head(u); wc = WCS(h, naxis=2); sc = float(np.sqrt(abs(np.linalg.det(wc.pixel_scale_matrix))) * 3600); nx = h["NAXIS1"]; x, y = (float(v) for v in wc.all_world2pix(c["ra"], c["dec"], 0)); n = int(6 / sc); x0, y0 = int(x) - n, int(y) - n; d = np.frombuffer(get(u, off + (y0 * nx + x0) * 4, off + ((y0 + 2 * n) * nx + x0 + 2 * n + 1) * 4), ">f4"); np.savez(f, im=np.stack([d[j * nx: j * nx + 2 * n + 1] for j in range(2 * n + 1)]).astype("f4"), x0=x0, y0=y0, hdr=wc.to_header_string(relax=True))
z = np.load(f); im = z["im"].astype(float); wc = WCS(fits.Header.fromstring(str(z["hdr"]))); sc = float(np.sqrt(abs(np.linalg.det(wc.pixel_scale_matrix))) * 3600); pix = lambda p: np.array(wc.all_world2pix(*V.sky(np.atleast_2d(p)), 0)).T - [z["x0"], z["y0"]]
m8 = D["f814w_vega"]; j = np.array(cKDTree(H.xy).query_ball_point(H.xy[T], 5.4)); b = j[(m8[j] < 23.5) & (D["f814w_snr"][j] > 20)]; lone = cKDTree(H.xy[m8 < 25]).query(H.xy[b], k=2)[0][:, 1] > 0.28; b = b[lone]; q = pix(H.xy[b]); hh = 10
stamp = lambda x, y: ndimage.map_coordinates(im, np.stack(np.meshgrid(np.arange(-hh, hh + 1) + y, np.arange(-hh, hh + 1) + x, indexing="ij")), order=3); d = mos.centroid(np.stack([stamp(x, y) for x, y in q]).astype("f4"), sc); g = np.hypot(*d.T) * sc < 0.1; sh = np.median(d[g], 0); N = 4
yy, xx = np.mgrid[-hh:hh + 1, -hh:hh + 1]; rr = np.hypot(xx, yy); st = []
for (x, y), m in zip(q, m8[b]):
    v = stamp(x + sh[0], y + sh[1]); bg = np.median(v[(rr > 6) & (rr < 9)]); fl = 10 ** (-.4 * (m - 25)); st.append((v - bg) / fl)
P = np.median(st, 0); P = P * np.clip((8.5 - rr) / 2, 0, 1); print("(2) star image from", len(st), "stars; light of the model at 25 mag within 3 pixels %.3f; scatter of the stars' zero point %.2f mag" % (P[rr < 3].sum(), 1.0857 * 1.4826 * np.median(np.abs([(v * (rr < 3)).sum() / P[rr < 3].sum() - 1 for v in st]))))
ct = pix(there)[0] + sh; R = 14; y0, x0 = int(ct[1]) - R, int(ct[0]) - R; box = im[y0:y0 + 2 * R + 1, x0:x0 + 2 * R + 1]; Y, Xx = np.mgrid[y0:y0 + 2 * R + 1, x0:x0 + 2 * R + 1]
unit = lambda p: ndimage.map_coordinates(P, [Y - p[1] + hh, Xx - p[0] + hh], order=3, mode="constant")
def flux(place, nmag=26.0):
    """F814W flux (25 mag = 1) of a star at the place, with all Webb sources within 0.9 arcsec (the T star's own Webb source left out) free in brightness."""
    n = np.nonzero(fin & (np.hypot(*(s["xy"] - there).T) < 0.95) & (s["mag"] < nmag))[0]; n = n[n != w]; n = n[np.hypot(*(s["xy"][n] - place).T) > 0.02]; L = [unit(pix(place)[0] + sh)] + [unit(p + sh) for p in pix(s["xy"][n])] + [np.ones_like(box)]; A = np.stack([l.ravel() for l in L], 1); use = np.hypot(Y - ct[1], Xx - ct[0]).ravel() < 12; r = 1e-6 * np.eye(A.shape[1]); C = np.linalg.inv(A[use].T @ A[use] + r); x = C @ A[use].T @ box.ravel()[use]; res = box.ravel()[use] - A[use] @ x; sd = 1.4826 * np.median(np.abs(res)); cor = 1.6  # drizzled pixels are correlated
    return x[0], sd * np.sqrt(C[0, 0]) * cor, len(n)
f0, e0, n = flux(there); e = []; rng = np.random.default_rng(3)
for th in rng.uniform(0, 2 * np.pi, 60):  # empty-place test: same fit at random places around
    p = there + rng.uniform(.15, .45) * np.array([np.cos(th), np.sin(th)])
    if np.min(np.hypot(*(s["xy"][fin] - p).T)) > 0.09: e.append(flux(p)[0])
sd = 1.4826 * np.median(np.abs(np.array(e) - np.median(e))); err = max(e0, sd); mg = lambda v: 25 - 2.5 * np.log10(v) if v > 0 else np.nan; m110 = D["f110w_vega"][T]
print("    F814W date %.3f, star %.0f mas from its infrared place; neighbours fitted %d; flux %.3f +- %.3f (fit) or %.3f (scatter of %d empty places), S/N %.1f; F814W %.2f, at least %.2f (2 sigma); catalogue %.2f" % (t814, np.hypot(*(there - H.xy[T])) * 1000, n, f0, e0, sd, len(e), f0 / err, mg(f0), mg(max(f0, 0) + 2 * err), m8[T])); print("    F814W-F110W %.2f, at least %.2f (catalogue %.2f); T2-T8 standards: 3.25 or more, L0-T1: 2.45-3.70" % (mg(f0) - m110, mg(max(f0, 0) + 2 * err) - m110, m8[T] - m110))
out["F814W"] = dict(date=t814, flux=float(f0), err=float(err), mag=float(mg(f0)), faint_limit_2s=float(mg(max(f0, 0) + 2 * err)), catalogue=float(m8[T]), colour=float(mg(f0) - m110), colour_min=float(mg(max(f0, 0) + 2 * err) - m110)); json.dump(out, open(sys.argv[12], "w"), indent=1)
