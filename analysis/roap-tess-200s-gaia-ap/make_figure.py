"""Summed normalised power of the seven claimed stars (QLP light curves of the searched sectors). usage: make_figure.py <lc_dir> <results_dir> <out.webp>"""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gamma
sys.path.insert(0, str(Path(__file__).resolve().parent)); import search  # noqa: E402
R = Path(sys.argv[2]); J = lambda n: json.load(open(R / n, encoding="utf8")); rules = [r for r in J("rules.json") if r["passes"]]; C = J("classes.json")
order = [82682307] + sorted({r["tic"] for r in rules} - {82682307}, key=lambda t: min(next(c["p"] for c in C if c["tic"] == t), 1)); fig, ax = plt.subplots(7, 1, figsize=(8, 11), sharex=True); m = search.F >= 60
for a, t in zip(ax, order):
    c = next(c for c in C if c["tic"] == t); Z = np.sum([search.norm_power(*search.clean(*search.load(Path(sys.argv[1]) / f"hlsp_qlp_tess_ffi_s{s:04d}-{t:016d}_tess_v01_llc.fits"))[:2])[0] for s in c["sectors"]], 0)
    a.plot(search.F[m], Z[m], lw=.6, color="#1f4e79"); a.axhline(gamma.isf(1e-8, len(c["sectors"])), color="#b03a2e", lw=.8, ls="--"); a.set_ylim(0, Z[m].max() * 1.2); fs = [r["f"] for r in rules if r["tic"] == t]; b = max(fs, key=lambda f: Z[abs(search.F - f) < .06].max())
    a.annotate(f"{b:.2f}", (b, Z[abs(search.F - b) < .06].max()), xytext=(5, -4), textcoords="offset points", fontsize=8); a.set_title(f"{' '.join(c['name'].split())} (TIC {t}), {len(c['sectors'])} sectors", fontsize=9, loc="right", pad=3); a.set_ylabel("power / noise", fontsize=7); a.tick_params(labelsize=7)
ax[-1].set_xlabel("Frequency (cycles per day); dashed: search threshold, p = 1e-8"); ax[0].set_xlim(60, 216); fig.tight_layout(); fig.savefig(sys.argv[3], dpi=100)
