"""Pictures for the blind image judge: star 10632, constant neighbours and planted fades, Webb F150W of January 2024 and December 2026, shuffled, dates in random order (rule: docs/judge_rule.md).
usage: judge_pairs.py <data dir> <old_hdrs.json> <box.npy> <webb_pairs.csv> <picture dir> <key.json (not shown to the judge)> <seed: 20261224 round 1 (older planting), 20261225 round 2>"""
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
warnings.filterwarnings("ignore"); rng = np.random.default_rng(int(sys.argv[7])); RA, DE = 23.47147725823144, 30.64412521542006
k, h = [(k, h) for k, h in json.load(open(sys.argv[2])).items() if "jw03436-o001" in k and h["filt"] == "F150W"][0]
i = [j for j in range(0, len(h["hdr"]), 80) if h["hdr"][j:j + 8] == "END     "][0]; s = fits.Header.fromstring(h["hdr"][(i // 2880 + 1) * 2880:]); w0 = WCS(s, naxis=2); sc = math.sqrt(s["PIXAR_A2"])
x, y = w0.all_world2pix(RA, DE, 0); n = int(12.0 / sc); ox, oy = max(int(x) - n, 0), max(int(y) - n, 0); old = np.load(sys.argv[3]); m = mos.Mosaic(sys.argv[1], "o009", "f150w")
X, Y = m.wcs.all_world2pix(RA, DE, 0); n = int(13.5 / m.scale); nx, ny = int(X) - n, int(Y) - n; new = np.array(m.im[ny:ny + 2 * n, nx:nx + 2 * n], dtype=float)
g = (np.arange(81) - 40) * .03; E, N = np.meshgrid(-g, g)  # arcsec, east to the left
def cut(im, w, x0, y0, e, d):
    a, b = w.all_world2pix(RA + (e + E) / 3600 / math.cos(math.radians(DE)), DE + (d + N) / 3600, 0); return ndimage.map_coordinates(np.nan_to_num(im), [b - y0, a - x0], order=1)
R = [r for r in csv.DictReader(open(sys.argv[4])) if r["filter_old"] == "F150W"]; star = [r for r in R if r["role"] == "star"][0]; F = float(star["flux_old_uJy"])
# neighbours of like brightness, away from the edge of the box and from each other
q = sorted((r for r in R if r["role"] == "neighbour" and max(abs(float(r["east_arcsec"])), abs(float(r["north_arcsec"]))) < 10), key=lambda r: abs(math.log(float(r["flux_old_uJy"]) / F)))[:13]; rng.shuffle(q)
P = {}
for r in [star] + list(q):  # centre both images on the star itself (the pointing differs by some 0.01-0.03 arcsec)
    e, d = float(r["east_arcsec"]), float(r["north_arcsec"]); a = cut(old, w0, ox, oy, e, d); b = cut(new, m.wcs, nx, ny, e, d); P[id(r)] = [a, b]
rr = np.hypot(E, N); bg = lambda c: np.median(c[(rr > .5) & (rr < .9)])
taper = np.clip((.45 - rr) / .15, 0, 1)  # planted fade: the star's own pixels are dimmed within 0.3 arcsec (round 1 subtracted a mean star image, which left ragged remnants)
def dim(c, f):
    sky = c[:, ::-1] if f == 0 else None; out = bg(c) + (c - bg(c)) * (1 - (1 - f) * taper)
    return out if f else out + taper * np.roll(np.where(abs(sky - bg(c)) < 3 * 1.4826 * np.median(abs(sky - bg(c))), sky - bg(c), 0), 27, axis=0)
L = [("star 10632", P[id(star)])]; kinds = ["constant"] * 8 + ["fade 2.15"] * 3 + ["fade 1.0", "erased"]
for kind, r in zip(kinds, q):
    a, b = P[id(r)]; f = {"constant": 1, "fade 2.15": 10 ** (-.4 * 2.15), "fade 1.0": 10 ** -.4, "erased": 0}[kind]; L.append((kind, [a, b if f == 1 else dim(b, f)]))
rng.shuffle(L); O = Path(sys.argv[5]); O.mkdir(parents=True, exist_ok=True); key = []
for j, (kind, (a, b)) in enumerate(L, 1):
    swap = bool(rng.integers(2)); key.append(dict(picture=j, kind=kind, A="later" if swap else "earlier")); two = [b - bg(b), a - bg(a)] if swap else [a - bg(a), b - bg(b)]; top = max(np.percentile(c, 99.8) for c in two)
    fig, ax = plt.subplots(2, 2, figsize=(6, 6.2))
    for u in (0, 1):
        for v, hi in ((0, top), (1, top / 8)):
            A = ax[v, u]; A.imshow(two[u], origin="lower", cmap="gray", vmin=-.05 * hi, vmax=hi); A.set_xticks([40]); A.set_yticks([40]); A.set_xticklabels([]); A.set_yticklabels([]); A.tick_params(length=9, width=2, top=True, right=True)
        ax[0, u].set_title("AB"[u])
    fig.suptitle(f"picture {j}"); plt.tight_layout(); plt.savefig(O / f"{j:02d}.png", dpi=70); plt.close()
json.dump(key, open(sys.argv[6], "w"), indent=1); print(len(key), "pictures written; the key is in a separate file")
