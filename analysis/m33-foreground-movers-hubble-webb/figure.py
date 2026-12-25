"""Figure of the page: the T star on three dates, and its 3.6-4.3 micron colours against M33 stars and model atmospheres. usage: gates.py arguments, then results dir, cut-out dir, out.webp"""
import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

warnings.filterwarnings("ignore"); sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import gates as G
import mos
import mover as V

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); R, O = Path(sys.argv[7]), Path(sys.argv[8]); T = 11342512; P = [r for r in csv.DictReader(open(R / "page" / "t_star_positions.csv"))]; get = lambda n, y: next(r for r in P if r["measurement"] == n and r["year"].startswith(y)); p0 = H.xy[T]; pos = lambda r: p0 + np.array([float(r["east_mas"]), float(r["north_mas"])]) / 1000
W = [w for w in Ws if w.tile == "o007"][0]; s = W.S["f150w"]; A, B, C = (pos(get(*q)) for q in (("PHATTER catalogue (infrared)", "2017"), ("Webb F210M", "2024"), ("Webb F150W", "2026"))); mid = (A + C) / 2; g = np.linspace(-1.1, 1.1, 221); E, N = np.meshgrid(-g, g); XY = mid + np.c_[E.ravel(), N.ravel()]


def view(im, wcs, x0, y0, sc, hint):
    """Image on the common frame: pixel shift from the M33 stars of the F150W list around the field."""
    near = np.array(s["tree"].query_ball_point(mid, 5.0)); near = near[(s["mag"][near] < 22.3) & (np.hypot(*(s["xy"][near] - C).T) > .3)]; q = np.array(wcs.all_world2pix(*V.sky(s["xy"][near]), 0)).T - [x0, y0]; sh = np.zeros(2); h = 8
    for _ in range(4):
        i = np.rint(q + sh).astype(int); ok = (i > h).all(1) & (i[:, 0] < im.shape[1] - h - 1) & (i[:, 1] < im.shape[0] - h - 1); S = np.stack([im[y - h:y + h + 1, x - h:x + h + 1] for x, y in i[ok]]).astype("f4"); d = mos.centroid(S, sc) - (q + sh - i)[ok]; sh = sh + np.nanmedian(d[np.hypot(*d.T) * sc < .12], 0)
    p = np.array(wcs.all_world2pix(*V.sky(XY), 0)).T - [x0, y0] + sh; return ndimage.map_coordinates(np.nan_to_num(im).astype(float), [p[:, 1], p[:, 0]], order=3).reshape(E.shape)


z = np.load(O / f"{T}_F160W_wide.npz"); w = WCS(fits.Header.fromstring(str(z["hdr"]))); I = [view(z["im"], w, int(z["x0"]), int(z["y0"]), float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600), 0)]
OLD = json.load(open(O / "old_webb.json")); k = [q for q in OLD if "o020" in q and "f210m" in q][0]; h = fits.Header.fromstring(OLD[k]["hdr"]); x, y = [(u, v) for r, u, v in OLD[k]["hit"] if r == T][0]; sc = float(np.sqrt(h["PIXAR_A2"])); n = int(9.0 / sc); I.append(view(np.load(O / "old" / f"{T}_{k.split('/')[-1][:-9]}.npy"), WCS(h, naxis=2), max(int(x) - n, 0), max(int(y) - n, 0), sc, 0))
m = mos.Mosaic(a["data"], "o007", "f150w"); x, y = m.wcs.all_world2pix(*V.sky(mid[None]), 0); x0, y0 = int(x[0]) - 260, int(y[0]) - 260; I.append(view(np.array(m.im[y0:y0 + 520, x0:x0 + 520]), m.wcs, x0, y0, m.scale, 0))
plt.rcParams.update({"font.size": 12, "font.family": "DejaVu Sans"}); fig = plt.figure(figsize=(12, 9.0), facecolor="white"); gs = fig.add_gridspec(2, 3, height_ratios=(1, 1.15), hspace=.10, wspace=.05, left=.07, right=.985, top=.955, bottom=.075); ACC, GRY, BLU, GRN, ORA = "#d1495b", "#8a8f98", "#2b6cb0", "#2f855a", "#b7791f"
for i, (v, t, p) in enumerate(zip(I, ("Hubble 1.6 micron, Aug 2017", "Webb 2.1 micron, Jan 2024", "Webb 1.5 micron, Dec 2026"), (A, B, C))):
    ax = fig.add_subplot(gs[0, i]); lo, hi = np.percentile(v, 5), np.percentile(v, 99.6); ax.imshow(np.arcsinh(np.clip((v - lo) / (hi - lo), 0, 1.1) * 4), origin="lower", cmap="gray", extent=(1.1, -1.1, -1.1, 1.1)); q = p - mid; ax.add_patch(plt.Circle(q, .13, fill=False, color=ACC, lw=2)); ax.set_title(t, fontsize=12.5); ax.set_xticks([]); ax.set_yticks([])
    for o in (A, B, C):
        if o is not p: ax.plot(*(o - mid), "+", color="#f6c453", ms=9, mew=1.5)
    if i == 0: ax.plot([.95, .45], [-.98, -.98], color="white", lw=2.5); ax.text(.70, -.93, "0.5 arcsec", color="white", ha="center", va="bottom", fontsize=11)
ax = fig.add_subplot(gs[1, :]); D = [r for r in csv.DictReader(open(R / "t_star_colours.csv"))]; f = lambda r: (float(r["f360m_ab_aperture"]) - float(r["f405n_ab_aperture"]), float(r["f405n_ab_aperture"]) - float(r["f430m_ab_aperture"])); M = np.array([f(r) for r in D if r["role"] == "M33 star"]); md = np.median(M, 0); t = np.array(f([r for r in D if r["role"] == "T star"][0])) - md; X = json.load(open(R / "models.json")); ref = np.array([X["ref"]["c360_405"], X["ref"]["c405_430"]]); Q = json.load(open(R / "tphot.json"))
ax.plot(*(M - md).T, "o", color=GRY, ms=4.5, alpha=.6, label="M33 stars nearby (%d)" % len(M))
for name, c, lb, lo, hi, lab in (("bt-settl-cifist", GRN, "models of M and L dwarfs, 1800-3800 K", 1800, 3800, (1800, 2400)), ("atmo2020_neq_weak", BLU, "models of L and T dwarfs with vertical mixing, 800-1800 K", 800, 1800, (800, 1000, 1200, 1400, 1600)), ("atmo2020_ceq", ORA, "the same without mixing (equilibrium), 1200-1800 K", 1200, 1800, (1200, 1400, 1600))):
    q = np.array([[r["teff"], r["c360_405"] - ref[0], r["c405_430"] - ref[1]] for r in X["models"] if r["model"] == name and r["logg"] == 5 and lo <= r["teff"] <= hi]); ax.plot(q[:, 1], q[:, 2], "-s", color=c, ms=5, lw=1.8, label=lb)
    for u in q:
        if u[0] in lab: ax.annotate("%d K" % u[0], u[1:], xytext=((0, 9) if name == "atmo2020_ceq" else (0, -17)) if name[0] == "a" else (9, -4), textcoords="offset points", ha="center" if name[0] == "a" else "left", color=c, fontsize=10.5)
ax.errorbar(*t, xerr=Q["F360M-F405N"]["err"], yerr=Q["F405N-F430M"]["err"], fmt="*", color=ACC, ms=19, capsize=4, lw=1.8, zorder=5, label="the moving star"); ax.set_xlabel("F360M - F405N, relative to M33 stars (mag): right = more methane absorption at 3.6 micron"); ax.set_ylabel("F405N - F430M, relative (mag)"); ax.legend(frameon=False, loc="upper right", fontsize=11); ax.grid(color="#e6e8eb", lw=.8); ax.set_axisbelow(True); [ax.spines[k].set_visible(False) for k in ("top", "right")]; ax.set_xlim(-.45, 2.25); ax.set_ylim(-.78, .42)
fig.savefig(sys.argv[9], dpi=110, pil_kwargs=dict(quality=88)) if sys.argv[9].endswith("webp") else fig.savefig(sys.argv[9], dpi=110)
