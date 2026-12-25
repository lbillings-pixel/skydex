"""UHS DR3 K (November 2018) minus UKIRT/WFCAM K (2005-07) for stars within 75 arcsec of star 10632. usage: uhs_offset.py <uhs_detection.csv> <wfcam.tsv> <out.json>"""
import csv, json, sys
import numpy as np
from scipy.spatial import cKDTree
RA, DE = 23.471477, 30.644125; L = [l.rstrip("\n").split("\t") for l in open(sys.argv[2], encoding="utf-8", errors="replace") if l.strip() and not l.startswith("#")]; h = [q.strip() for q in L[0]]; f = lambda v: float(v) if v.strip() else np.nan
c = lambda n: np.array([f(r[h.index(n)]) for r in L[3:]]); xy = lambda a, d: np.c_[(np.asarray(a) - RA) * .8605, np.asarray(d) - DE] * 3600
W, K = xy(np.degrees(c("RAJ2000")), np.degrees(c("DEJ2000"))), c("Kmag"); g = np.isfinite(K) & (abs(W) < 75).all(1) & (K > 14) & (K < 16); W, K = W[g], K[g]
U = [r for r in csv.DictReader(open(sys.argv[1])) if r["filterID"] == "5"]; u = xy([float(r["ra"]) for r in U], [float(r["dec"]) for r in U]); m = np.array([float(r["aperMag3"]) for r in U]); s = np.hypot(*u.T).argmin()
d, j = cKDTree(u).query(W); ok = (d < .5) & (j != s); v = m[j[ok]] - K[ok]; o = float(np.median(v))
out = dict(stars=int(ok.sum()), offset=round(o, 3), scatter=round(float(1.4826 * np.median(abs(v - o))), 3), k_seen=round(float(m[s]), 3), k_on_older_scale=round(float(m[s]) - o, 2)); json.dump(out, open(sys.argv[3], "w"), indent=1); print(out)
