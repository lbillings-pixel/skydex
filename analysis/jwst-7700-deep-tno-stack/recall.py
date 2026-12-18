"""Injection recovery for one detector: single-epoch and linked, against magnitude. Decides the stage A stop rule.

usage: recall.py <proc_dir> <cal_file_for_wcs> <det> [tag]
"""
import json
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore")
proc, cal, det = sys.argv[1:4]
tag = sys.argv[4] if len(sys.argv) > 4 else "_inj"
inj = json.load(open(f"{proc}/{det}{tag.replace('_inj', '_inject')}.json")); tr = json.load(open(f"{proc}/{det}{tag}_tracks.json")); L = json.load(open(f"{proc}/{det}{tag}_links.json"))
pad = json.load(open(f"{proc}/{det}_meta.json"))["pad"]; w = WCS(fits.getheader(cal, "SCI"), naxis=2)
mag = np.array([o["mag"] for o in inj]); n = len(inj)
single = np.zeros((n, 3), bool); match = np.full((n, 3), -1); sn = np.full((n, 3), np.nan); dm = np.full((n, 3), np.nan); dp = np.full((n, 3), np.nan)
zp = json.load(open(f"{proc}/{det}_meta.json"))["zp"]
for k in range(3):
    T = tr["epochs"][k]["tracks"]; X = np.array([[r["x"], r["y"]] for r in T])
    for i, o in enumerate(inj):
        m = np.array(o["mjd"][16 * k:16 * k + 16]); ra = np.interp(m.mean(), m, o["ra"][16 * k:16 * k + 16]); de = np.interp(m.mean(), m, o["dec"][16 * k:16 * k + 16])
        x, y = w.all_world2pix(ra, de, 0); r = np.hypot(X[:, 0] - x - pad, X[:, 1] - y - pad); c = np.nonzero(r < 3)[0]
        if len(c):
            j = c[np.argmax([T[q]["sn"] for q in c])]
            single[i, k] = True; match[i, k] = j; sn[i, k] = T[j]["sn"]; dm[i, k] = zp - 2.5 * np.log10(T[j]["flux"]) - o["mag"]; dp[i, k] = r[j]
good = {tuple(r["idx"]) for r in L if r["joint"] >= 10 and r["dmag"] < 0.75 and min(r["sn"]) >= 5}
linked = np.array([any(tuple(m) == g for g in good) for m in match.tolist()])
dist = {tuple(r["idx"]): r["dist"] for r in L}
rows = []
for a in np.arange(26, 31, 0.5):
    s = (mag >= a) & (mag < a + 0.5)
    rows.append(dict(lo=float(a), hi=float(a + 0.5), n=int(s.sum()), single=single[s].mean(0).round(3).tolist(), all3=float(single[s].all(1).mean().round(3)), linked=float(linked[s].mean().round(3)),
                     sn=float(np.nanmedian(sn[s])) if single[s].any() else None, dmag=float(np.nanmedian(dm[s])) if single[s].any() else None, dpos=float(np.nanmedian(dp[s])) if single[s].any() else None))
    print(rows[-1])
near = (mag > 28.0) & (mag < 29.0)
print("stop-rule value: recovery in all three epochs near 28.5 (28.0-29.0):", round(float(single[near].all(1).mean()), 3), "n", int(near.sum()))
e = [(dist[tuple(match[i])] / inj[i]["dist"]) for i in range(n) if linked[i]]
print("distance ratio pct 16/50/84:", np.percentile(e, [16, 50, 84]).round(3) if e else None)
miss = [i for i in range(n) if mag[i] < 29 and not linked[i]]
print("missed brighter than 29:", [(round(mag[i], 2), round(inj[i]["dist"], 1), single[i].tolist()) for i in miss][:20])
injm = {(k, int(match[i, k])) for i in range(n) for k in range(3) if match[i, k] >= 0}
fake = [g for g in good if not any((k, g[k]) in injm for k in range(3))]
print("accepted links with no injected member:", len(fake))
json.dump(dict(bins=rows, near285=float(single[near].all(1).mean()), mag=mag.tolist(), dist=[o["dist"] for o in inj], linked=linked.tolist(), single=single.tolist(), fakes=len(fake)), open(f"{proc}/{det}{tag}_recall.json", "w"), indent=1)
