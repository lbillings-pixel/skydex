"""Figure of the entry. The example is the image-checked new object whose magnitude is nearest the median of all new ones (rule, not choice).
usage: figure.py <export dir> <exp.json> <plan.json> <cut-out cache> <out.webp> <example.json>"""
import csv
import json
import sys
from pathlib import Path

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

E = Path(sys.argv[1]); R = list(csv.DictReader(open(E / "objects.csv"))); DET = list(csv.DictReader(open(E / "detections.csv"))); X = json.load(open(sys.argv[2])); P = json.load(open(sys.argv[3])); cache = Path(sys.argv[4])
f = lambda r, k: float(r[k]); new = [r for r in R if r["group"] == "accepted" and r["set"] == "search"]; dev = [r for r in R if r["group"] == "accepted" and r["set"] == "development"]; kn = [r for r in R if r["group"] == "known"]
med = np.median([f(r, "mag_median") for r in new]); best = None
for n, p in enumerate(P):
    if p["kind"] != "real": continue
    o = min(new, key=lambda r: abs(f(r, "ra_deg") - p["id"][0]) + abs(f(r, "dec_deg") - p["id"][1]))
    if abs(f(o, "ra_deg") - p["id"][0]) > 2e-5 or abs(f(o, "dec_deg") - p["id"][1]) > 2e-5: continue
    k = (abs(f(o, "mag_median") - med), n, o, p)
    if best is None or k[:2] < best[:2]: best = k
_, n, o, p = best; tm = {d["exposure"]: f(d, "mjd_utc_mid") for d in DET if d["id"] == o["id"]}; t = [tm[q] for q in p["files"]]
ink, grey = "#222222", "#6b6b6b"; plt.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": ink, "xtick.color": grey, "ytick.color": grey, "axes.edgecolor": "#bbbbbb"})
fig = plt.figure(figsize=(12, 9.2)); g = fig.add_gridspec(2, 4, height_ratios=[1, 1.75], hspace=0.28, wspace=0.08, left=0.06, right=0.95, top=0.95, bottom=0.07)
T = [o["id"], f"{(t[1] - t[0]) * 1440:.0f} minutes later", f"{abs(t[2] - t[0]) * 24:.1f} hours {'after' if t[2] > t[0] else 'before'} the first", "at that time, the first place"]
for q in range(4):
    a = fig.add_subplot(g[0, q]); c = np.load(cache / f"{n}_{q}.npy"); m = np.nanmedian(c); s = 1.4826 * np.nanmedian(abs(c - m)); H = c.shape[0] // 2
    a.imshow(c, origin="lower", cmap="gray_r", vmin=m - 2 * s, vmax=m + 10 * s, interpolation="nearest"); a.set_xticks([]); a.set_yticks([]); a.set_title(T[q], fontsize=10.5, color=ink)
    a.add_patch(plt.Circle((H, H), 5, fill=False, ec="#c2410c", lw=1.4))
a = fig.add_subplot(g[1, :2]); a.add_collection(PolyCollection([e["poly"] for e in X if e["epoch"] == 0], fc="#eeeeee", ec="none"))
sc = a.scatter([f(r, "ra_deg") for r in new], [f(r, "dec_deg") for r in new], c=np.clip([f(r, "dist_best_au") for r in new], 15, 70), cmap="viridis_r", vmin=15, vmax=70, s=26, lw=0.4, ec="white", label=f"candidates, search field ({len(new)})")
a.scatter([f(r, "ra_deg") for r in dev], [f(r, "dec_deg") for r in dev], marker="D", s=20, fc="none", ec=grey, lw=1, label=f"candidates, development strip ({len(dev)})"); a.scatter([f(r, "ra_deg") for r in kn], [f(r, "dec_deg") for r in kn], marker="*", s=130, fc="#c2410c", ec="white", lw=0.5, label=f"known or possibly known ({len(kn)})")
a.axvline(36.6, color=grey, lw=1, ls="--"); a.set_xlim(37.75, 33.75); a.set_ylim(-6.95, -2.15); a.set_aspect(1 / np.cos(np.radians(4.85))); a.set_xlabel("Right ascension (deg)"); a.set_ylabel("Declination (deg)"); a.legend(loc="upper left", fontsize=9, frameon=False); c = fig.colorbar(sc, ax=a, pad=0.02, shrink=0.75); c.set_label("Best distance (au; 70 = 70 or more)"); c.outline.set_visible(False)
hw = round(100 * float(np.median([(f(r, "dist_hi_au") - f(r, "dist_lo_au")) / 2 / f(r, "dist_best_au") for r in new]))); a = fig.add_subplot(g[1, 2:]); b = np.arange(12, 108, 3); a.hist([[f(r, "dist_best_au") for r in new], [f(r, "dist_best_au") for r in dev]], bins=b, stacked=True, color=["#2a6f97", "#c9c9c9"], ec="white", lw=0.8, label=["search field", "development strip"])
a.set_xlabel("Best distance from Roman (au); typical allowed range about {hw} per cent either way".format(hw=hw)); a.yaxis.tick_right(); a.yaxis.set_label_position("right"); a.set_ylabel("New candidates per 3 au"); a.legend(frameon=False); [a.spines[s].set_visible(False) for s in ("top", "left")]
fig.savefig(sys.argv[5], dpi=110); json.dump(dict(id=o["id"], minutes=round((t[1] - t[0]) * 1440), hours=round((t[2] - t[0]) * 24, 1), drawn=dict(new=len(new), development=len(dev), known=len(kn), halfwidth_per_cent=hw)), open(sys.argv[6], "w")); print(o["id"], o["mag_median"], T, len(new), len(dev), len(kn))
