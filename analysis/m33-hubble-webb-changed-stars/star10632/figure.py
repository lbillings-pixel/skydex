"""Figure: star 10632 in three images (2.4 arcsec, north up) and on the K scale from 2003 to 2026.
usage: figure.py <data dir> <old_hdrs.json> <box.npy> <Hubble F160W cut-out.npy> <results dir> <out.webp>"""
import csv, json, math, sys, warnings
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mos  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402
from scipy import ndimage  # noqa: E402
import matplotlib; matplotlib.use("Agg")  # noqa: E402,E702
import matplotlib.pyplot as plt  # noqa: E402
from PIL import Image  # noqa: E402
warnings.filterwarnings("ignore"); RA, DE = 23.47147725823144, 30.64412521542006; R = Path(sys.argv[5])
k, h = [(k, h) for k, h in json.load(open(sys.argv[2])).items() if "jw03436-o001" in k and h["filt"] == "F150W"][0]
i = [j for j in range(0, len(h["hdr"]), 80) if h["hdr"][j:j + 8] == "END     "][0]; s = fits.Header.fromstring(h["hdr"][(i // 2880 + 1) * 2880:]); w0 = WCS(s, naxis=2); sc = math.sqrt(s["PIXAR_A2"])
x, y = w0.all_world2pix(RA, DE, 0); n = int(12.0 / sc); ox, oy = max(int(x) - n, 0), max(int(y) - n, 0); m = mos.Mosaic(sys.argv[1], "o009", "f150w"); X, Y = m.wcs.all_world2pix(RA, DE, 0); n = int(3 / m.scale); nx, ny = int(X) - n, int(Y) - n
g = (np.arange(121) - 60) * .02; E, N = np.meshgrid(-g, g); a, d = RA + E / 3600 / math.cos(math.radians(DE)), DE + N / 3600
def cut(im, w, x0, y0): u, v = w.all_world2pix(a, d, 0); return ndimage.map_coordinates(np.nan_to_num(np.array(im, float)), [v - y0, u - x0], order=1)
old = cut(np.load(sys.argv[3]), w0, ox, oy); new = cut(m.im[ny:ny + 2 * n, nx:nx + 2 * n], m.wcs, nx, ny); H = np.load(sys.argv[4]).astype(float); c = H.shape[0] // 2  # drizzled Hubble mosaic: 0.05 arcsec pixels, star at the centre
yy, xx = np.mgrid[-3:4, -3:4]; q = H[c - 3:c + 4, c - 3:c + 4]; q = q - q.min(); hx, hy = c + (q * xx).sum() / q.sum(), c + (q * yy).sum() / q.sum(); P = float(sys.argv[7]) if len(sys.argv) > 7 else .05
best = {}
for name, (sx, sy) in {"north up, east left": (-1, 1), "east right": (1, 1), "south up": (-1, -1), "south up, east right": (1, -1)}.items():
    z = ndimage.map_coordinates(H, [hy + sy * N / P, hx + sx * E / P], order=1); l = lambda v: np.log(np.clip(v - np.median(v), .02 * np.ptp(v), None)); best[name] = (np.corrcoef(l(z).ravel(), l(ndimage.gaussian_filter(old, 4)).ravel())[0, 1], z)
print("Hubble orientation, correlation with the Webb image of 2024:", {a_: round(v[0], 2) for a_, v in best.items()}); hub = max(best.values(), key=lambda v: v[0])[1]
yr = lambda t: 2000 + (t - 51544.5) / 365.25; F = plt.figure(figsize=(9, 6.6)); T = F.add_gridspec(2, 3, height_ratios=(1.15, 1), hspace=.24, wspace=.05, left=.075, right=.985, top=.95, bottom=.085); top = np.percentile(old, 99.9)
for j, (im, t, hi) in enumerate(((hub, "Hubble 1.6 µm, August 2017", np.percentile(hub, 99.7)), (old, "Webb 1.5 µm, January 2024", top), (new, "Webb 1.5 µm, December 2026", top))):
    A = F.add_subplot(T[0, j]); lo = np.median(im); A.imshow(np.arcsinh((im - lo) / (hi - lo) * 8), origin="lower", cmap="gray", vmin=0, vmax=np.arcsinh(8)); A.set_title(t, fontsize=11); A.set_xticks([]); A.set_yticks([])
    for p, r in (((60, 60), None),): A.plot([72, 82], [60, 60], color="#ffb000", lw=2); A.plot([60, 60], [72, 82], color="#ffb000", lw=2)
    if j == 0: A.plot([8, 33], [8, 8], color="w", lw=2); A.text(20.5, 12, '0.5"', color="w", ha="center", fontsize=10)
A = F.add_subplot(T[1, :]); D = [(yr(float(r["mjd"])), float(r["mag"]), r["source"]) for r in csv.DictReader(open(R / "nearinfrared.csv")) if r["band"] == "K"]; C = json.load(open(R / "kconv.json")); red = json.load(open(R / "kred.json"))["A"]["k_2026"]
A.axhspan(min(v[1] for v in D), max(v[1] for v in D), color="#4477aa", alpha=.13, lw=0); A.text(2011, 15.2, "range of the 13 earlier measurements", ha="center", va="center", fontsize=10, color="#335577")
A.plot([v[0] for v in D], [v[1] for v in D], "o", color="#335577", ms=6); A.text(2004.9, 14.08, "UKIRT 2003-07", fontsize=10, color="#335577", ha="center"); A.text(2018.88, 14.95, "UKIRT\nNov 2018", fontsize=10, color="#335577", ha="center", va="bottom")
lo, hi = red, max([C["k_2026_own_spectrum"], *C["k_2026_field_stars"]]); x2, x6 = yr(59809.8), yr(61395.3)
A.plot([x2], [C["k_2022_own_spectrum"]], "D", color="#cc3311", ms=8); A.plot([x6, x6], [lo, hi], "-", color="#cc3311", lw=7, solid_capstyle="butt"); A.text(x2 - .3, C["k_2022_own_spectrum"], "Webb Aug 2022", ha="right", va="center", fontsize=10, color="#cc3311"); A.text(x6 - .3, (lo + hi) / 2, "Webb Dec 2026 (range of two conversions)", ha="right", va="center", fontsize=10, color="#cc3311")
A.set_ylim(18.4, 13.8); A.set_xlim(2003, 2027.8); A.set_xticks(range(2004, 2028, 4)); A.set_ylabel("K magnitude (2.2 µm)", fontsize=11); A.grid(alpha=.25); A.spines[["top", "right"]].set_visible(False)
F.savefig("fig.tmp.png", dpi=125); im = Image.open("fig.tmp.png").convert("RGB")
for q in (88, 80, 70, 60):
    im.save(sys.argv[6], quality=q, method=6)
    if Path(sys.argv[6]).stat().st_size < 145000: break
im.close(); Path("fig.tmp.png").unlink(); print("quality", q, "bytes", Path(sys.argv[6]).stat().st_size)
