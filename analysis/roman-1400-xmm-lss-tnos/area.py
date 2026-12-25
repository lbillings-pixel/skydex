"""Area with two or more exposures in at least 3 (and 4) epochs, development and search sets apart. usage: area.py <exp.json>"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plant import inside  # noqa: E402

X = json.load(open(sys.argv[1])); rng = np.random.default_rng(3); n = 400000; box = (33.7, 37.7, -6.9, -2.8)
ra, de = rng.uniform(box[0], box[1], n), rng.uniform(box[2], box[3], n); C = np.zeros((n, 6), np.int16); o = np.argsort(ra); ra, de = ra[o], de[o]
for e in X:
    P = np.array(e["poly"]); a, b = np.searchsorted(ra, [P[:, 0].min(), P[:, 0].max()]); C[a:b, e["epoch"]] += inside(P, ra[a:b], de[a:b])
w = np.cos(np.radians(de)) * (box[1] - box[0]) * (box[3] - box[2]) / n; k = (C >= 2).sum(1); k5 = (C[:, :5] >= 2).sum(1)
for m, c in (("any epochs", k), ("without F106", k5)):
    for q in (3, 4):
        d, s = w[(c >= q) & (ra >= 36.6)].sum(), w[(c >= q) & (ra < 36.6)].sum(); print(m, f">= {q} epochs: development {d:.2f}, search {s:.2f} sq deg, ratio {s / d:.2f}")
