"""Figure of the page: the lead star in UKIDSS K (2006) and Roman F213 (2026) on one brightness scale, and its light curve.
usage: fig_lead.py <light_curve.csv of lead_star.py> <plan.json> <cut-out dir> <out webp>"""
import csv, json, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
C = [dict(r, year=float(r["year"]), mag=float(r["mag"])) for r in csv.DictReader(open(sys.argv[1], encoding="utf8"))]; P = json.load(open(sys.argv[2])); n = next(k for k, p in enumerate(P) if p["id"] == "N189"); p = P[n]; cd = Path(sys.argv[3])
G = np.arange(-6, 6 + 1e-6, .1); E, N = np.meshgrid(G, G)
new = np.load(cd / f"r{n}.npy") * p["kflux_per_unit"]; hole = ~np.isfinite(new)
with fits.open(cd / f"u{n}_0.fits") as h:   # brightness scale as in images.py panels
    x = next(q for q in h if q.data is not None and getattr(q.data, "ndim", 0) == 2); H = {**dict(h[0].header.items()), **dict(x.header.items())}; w = WCS(x.header); px, py = w.all_world2pix(p["ra"] + E.ravel() / 3600 / np.cos(np.radians(p["dec"])), p["dec"] + N.ravel() / 3600, 0)
    old = map_coordinates(np.asarray(x.data, float), [py, px], order=1, cval=np.nan).reshape(E.shape) / (abs(np.linalg.det(w.pixel_scale_matrix)) * 3600 ** 2) * 10 ** (-.4 * (float(H["MAGZPT"]) + 2.5 * np.log10(float(H["EXP_TIME"])) - float(H.get("EXTINCT", 0)) * ((float(H.get("AMSTART", 1)) + float(H.get("AMEND", 1))) / 2 - 1))); year = 2000 + (float(H["MJD-OBS"]) - 51544.5) / 365.25
assert abs(year - p["year"]) < .02; a, b = old - np.nanmedian(old), new - np.nanmedian(new); top = np.nanmax(a)
fig = plt.figure(figsize=(12.6, 5.4), facecolor="white"); g = fig.add_gridspec(2, 2, width_ratios=[1, 3.6], wspace=.17, hspace=.2, left=.01, right=.988, top=.93, bottom=.115); K, W = "#0b5fa5", "#b4501a"
for k, (im, t) in enumerate(((a, f"UKIDSS K, {int(year)}"), (b, "Roman F213, December 2026"))):
    ax = fig.add_subplot(g[k, 0]); ax.imshow(np.arcsinh(im / top * 12), origin="lower", extent=[-6, 6, -6, 6], cmap="gray_r", vmin=0, vmax=np.arcsinh(12)); ax.set(xlim=(6, -6), xticks=[], yticks=[])   # east to the left
    if k: ax.imshow(np.where(hole, 1., np.nan), origin="lower", extent=[-6, 6, -6, 6], cmap="autumn", vmin=0, vmax=1.6); ax.set(xlim=(6, -6)); ax.text(5.6, -5.5, "orange: too bright to measure", fontsize=8.5)
    ax.set_title(t, fontsize=10.5, loc="left", pad=4)
    if not k: ax.plot([-3.2, -5.2], [-5.2, -5.2], color="black", lw=1.6); ax.text(-4.2, -4.8, "2 arcsec", ha="center", fontsize=9)
ax = fig.add_subplot(g[:, 1]); q = lambda b, s=None: [(r["year"], r["mag"]) for r in C if r["band"] == b and r["source"] != "Roman" and (s is None or r["source"] in s)]
o, s = q("K", ("2MASS", "UKIDSS")), q("K", ("SPHEREx",)); ax.plot(*zip(*o), color=K, lw=1.2, alpha=.5); ax.plot(*zip(*s), color=K, lw=1.2, alpha=.5); ax.plot(*zip(o[-1], s[0]), color=K, lw=1.2, ls=(0, (2, 4)), alpha=.7); ax.scatter(*zip(*(o + s)), color=K, s=46, zorder=3)
v = q("W1"); e, l = [z for z in v if z[0] < 2012], [z for z in v if z[0] > 2012]; [ax.plot(*zip(*z), color=W, lw=1.2, alpha=.5) for z in (e, l)]; ax.plot(*zip(e[-1], l[0]), color=W, lw=1.2, ls=(0, (2, 4)), alpha=.7); ax.scatter(*zip(*v), color=W, marker="s", s=24, zorder=3)
r = next(z for z in C if z["source"] == "Roman"); ax.annotate("", (r["year"], r["mag"] - .7), (r["year"], r["mag"]), arrowprops=dict(arrowstyle="->", color=K, lw=1.4)); ax.plot([r["year"] - .3, r["year"] + .3], [r["mag"]] * 2, color=K, lw=1.6)
T = dict(fontsize=10.5); ax.text(o[0][0] + .5, o[0][1] + .05, "2MASS", **T); [ax.text(z[0], z[1] + .42, "UKIDSS", ha="center", **T) for z in o[1:]]; ax.text(s[0][0] - .4, s[0][1] - .1, "SPHEREx", ha="right", **T); ax.text(r["year"] - .5, r["mag"] + .28, "Roman: at least\nthis bright", ha="right", va="top", **T); ax.text(2018.6, 11.35, "no K data found", ha="left", color="#555555", fontsize=10)
ax.text(2007.2, 11.55, "K (2.2 micron)", color=K, fontsize=12, ha="center"); ax.text(2012.6, 8.0, "W1 (3.4 micron, WISE)", color=W, fontsize=12, ha="center"); ax.set(xlim=(1999, 2028), ylim=(13.9, 7.3), xlabel="Year", ylabel="Magnitude (brighter upwards)"); ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", alpha=.25); ax.set_title("2MASS J20570733+4337043", fontsize=12.5, loc="left")
fig.savefig(sys.argv[4], dpi=125, pil_kwargs=dict(quality=88, method=6)); print("wrote", Path(sys.argv[4]).stat().st_size, "bytes; pixels without value", int(hole.sum()))
