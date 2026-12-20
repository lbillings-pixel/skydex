"""Summed normalised power of the four candidates, and the untouched sectors. usage: make_figure.py <data_dir> <out.webp>"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import gamma
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pixels, search  # noqa: E402
D = Path(sys.argv[1]); P = [("TIC 149850524", 149850524, None), ("TIC 190600952", 190600952, None), ("TIC 190600952, sectors 109-111\n(not used in the search; own pixel photometry)", 190600952, (109, 110, 111)), ("HD 161755", 170902706, None), ("HD 102812", 429182005, None)]
fig, ax = plt.subplots(5, 1, figsize=(8, 10), sharex=True)
for a, (nm, t, u) in zip(ax, P):
    ra, de, fs, S = pixels.STARS[t]; Z = []
    for s in u or S:
        if u:
            with fits.open(D / "cut" / f"{t}_s{s:04d}.fits") as h:
                d = h[1].data; tm = np.array(d["TIME"], float); C = np.array(d["FLUX"], float); q = np.array(d["QUALITY"]); w = WCS(h[2].header)
            x, y = map(float, w.all_world2pix(ra, de, 0)); g = np.isfinite(tm) & (q == 0) & np.isfinite(C).all((1, 2)) & (C.sum((1, 2)) != 0); tm, C = tm[g], C[g]; med = np.median(C, 0); C = C - np.median(C[:, med <= np.quantile(med, .4)], 1)[:, None, None]
            i, j = round(y), round(x); f = C[:, i - 1:i + 2, j - 1:j + 2].sum((1, 2)); k = f > .5 * np.median(f); tm, f = tm[k], f[k]
        else:
            p = D / "lc" / f"hlsp_qlp_tess_ffi_s{s:04d}-{t:016d}_tess_v01_llc.fits"
            if not p.exists():
                continue
            tm, f = search.load(p)
        c = search.clean(tm, f); Z.append(search.norm_power(*c[:2])[0])
    z = np.sum(Z, 0); m = search.F >= 60; a.plot(search.F[m], z[m], lw=.6, color="#1f4e79"); a.axhline(gamma.isf(1e-8, len(Z)), color="#b03a2e", lw=.8, ls="--")
    for v in fs:
        if v > 60:
            a.annotate(f"{v}", (v, z[np.abs(search.F - v) < .06].max()), xytext=(5, -2), textcoords="offset points", fontsize=8)
    a.set_ylim(0, z[m].max() * 1.12); a.text(.99, .93, nm, ha="right", va="top", transform=a.transAxes, fontsize=9); a.set_ylabel("power / noise", fontsize=8)
ax[-1].set_xlabel("Frequency (cycles per day); dashed: search threshold, p = 1e-8"); ax[0].set_xlim(60, 216); fig.tight_layout(); fig.savefig(sys.argv[2], dpi=110)
