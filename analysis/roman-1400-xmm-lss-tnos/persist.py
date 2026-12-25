"""Kill test 3, detector part: for each detection of the listed objects, the brightest catalogued source within 3 pixels of the same detector place
in the exposures of this program that the detector took in the hour before (persistence), and the same at places shifted by 40 pixels (chance).
usage: persist.py <table.npz> <checks.json> <linked cat dir> <out.json>"""
import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

Z = np.load(sys.argv[1]); X = json.load(open(sys.argv[1].replace(".npz", "_exp.json"))); C = [r for r in json.load(open(sys.argv[2])) if r["tier"] in ("accepted", "provisional")]; cat = Path(sys.argv[3])
det = np.array([e["file"].split("_")[2] for e in X]); t = np.array([e["t"] for e in X]); img, xp, yp = Z["img"], Z["x_psf"], Z["y_psf"]


@lru_cache(maxsize=900)
def table(f):
    q = pq.read_table(cat / (f + ".parquet"), columns=["x_psf", "y_psf", "psf_flux", "segment_flux"]); a = [q[k].to_numpy(zero_copy_only=False).astype(float) for k in q.column_names]; return a[0], a[1], np.fmax(a[2], a[3])


rows = sorted({int(q) for r in C for q in r["rows"]}, key=lambda q: (det[img[q]], t[img[q]])); out = {}; ctl = []; npre = []
for q in rows:
    e = img[q]; pre = np.where((det == det[e]) & (t < t[e] - 1e-6) & (t > t[e] - 1 / 24))[0]; npre.append(len(pre)); best = [0.0] * 5
    for p in pre:
        x, y, f = table(X[p]["file"])
        for k, (dx, dy) in enumerate(((0, 0), (40, 0), (-40, 0), (0, 40), (0, -40))):
            m = (np.hypot(x - xp[q] - dx, y - yp[q] - dy) < 3) & np.isfinite(f)
            if m.any(): best[k] = max(best[k], float(f[m].max()))
    ab = [round(float(31.4 - 2.5 * np.log10(b)), 2) if b > 0 else None for b in best]; out[q] = ab[0]; ctl += ab[1:]
json.dump(dict(before={str(k): v for k, v in out.items()}, shifted=ctl, preceding_exposures=npre), open(sys.argv[4], "w")); v = list(out.values())
print("detections", len(v), "with a preceding exposure", sum(n > 0 for n in npre)); [print(f"source brighter than AB {m}: at the place {sum(a is not None and a < m for a in v)} ({100 * np.mean([a is not None and a < m for a in v]):.2f} per cent), shifted {100 * np.mean([a is not None and a < m for a in ctl]):.2f} per cent") for m in (17, 18, 19, 20, 22, 30)]
