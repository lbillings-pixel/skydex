"""Checks made after unblinding (never used to select): (1) false pairs of the null sample by F160W S/N, and what they predict for the L and T stars; (2) do stars faint in F814W have larger Hubble position errors, and what is the
recall with them; (3) T star: place on 2024-01-27 against the straight line between the other two dates, with the true Hubble date. usage: gates.py arguments, then first_count.json, astrom_T.json, out.json"""
import contextlib
import io
import json
import sys
from math import exp
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gates as G
import mover as V

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); D = H.D; L = G.labels(H); C = {c["row"]: c for c in json.load(open(sys.argv[7]))}; out = {}
sn, m = D["f160w_snr"], D["f160w_vega"]; SB = [10, 20, 40, 80, 1e9]; ME = [16, 19, 20, 21, 22.5]
n0, n1, nt = (np.zeros((len(ME) - 1, len(SB) - 1)) for _ in range(3)); N = G.nullbox(H, H.R)
for W in Ws:
    S = G.sigmas(H, W)["R"]; k = np.nonzero(N & W.ok & np.isfinite(W.pred["f150w"]))[0]; e = W.pred["f150w"][k]; P = V.pairs(W, "f150w", H.xy[k], e, k, S(e, D["f160w_crowd"][k])); P = P[P["d"] < 0.30]; q = P["row"]; n0 += np.histogram2d(m[k], sn[k], (ME, SB))[0]; n1 += np.histogram2d(m[q], sn[q], (ME, SB))[0]; t = np.nonzero(np.isin(L, ("L", "T")) & W.ok & np.isfinite(W.pred["f150w"]))[0]; nt += np.histogram2d(m[t], sn[t], (ME, SB))[0]
with np.errstate(all="ignore"): rate = n1 / n0
print("(1) null sample, shifts 0.06-0.30, by F160W magnitude (rows", ME, ") and F160W S/N (columns", SB[:-1], ")\n stars\n", n0.astype(int), "\n false pairs\n", n1.astype(int), "\n L and T stars\n", nt.astype(int)); ex = np.nansum(rate * nt); up = np.nansum(np.where(n0 > 0, (n1 + 1) / np.maximum(n0, 1), 0) * nt)
print(" expected false pairs of L and T with this split: %.2f (one more in every box: %.2f); boxes with L/T stars but no null star: %d stars" % (ex, up, nt[n0 == 0].sum())); out["null_split"] = dict(expected=ex, plus_one=up); p = lambda mu: 1 - exp(-mu) * (1 + mu); print(" chance of 2 or more false pairs if 0.26 are expected: %.3f; with the split: %.3f" % (p(.26), p(ex))); out["p2_026"] = p(.26); out["p2_split"] = p(ex)
for r in C: g = np.nonzero(H.R & (np.abs(m - m[r]) < 0.25))[0]; v = float((sn[g] < sn[r]).mean()); print("   %s %d F160W %.2f S/N %.0f: lower than %.0f%% of the sample stars this bright" % (C[r]["type"], r, m[r], sn[r], 100 * (1 - v))); out.setdefault("sn_rank", {})[r] = v

print("(2) position error (mas per axis, 1.48 MAD) of M33 stars, Hubble minus Webb F150W, and share beyond 25 mas (of those within 45 mas)")
for lo, hi in ((18, 21), (21, 22.5)):
    for n, f in (("F814W S/N >= 50", lambda x: x >= 50), ("15-50", lambda x: (x >= 15) & (x < 50)), ("5-15", lambda x: (x >= 5) & (x < 15)), ("< 5", lambda x: x < 5)):
        O = []
        for W in Ws:
            s = W.S["f150w"]; k = np.nonzero(H.R & W.ok & (m >= lo) & (m < hi) & f(D["f814w_snr"]))[0]; q, w = s["tree"].query(H.xy[k], distance_upper_bound=0.045); g = np.isfinite(q); O.append(s["xy"][w[g]] - H.xy[k[g]])
        O = np.concatenate(O); v = 1.4826 * np.median(np.abs(O - np.median(O, 0)), 0) * 1000; b = float((np.hypot(*O.T) > .025).mean()); print("   F160W %g-%g, %s: n %d, %.1f %.1f mas, beyond 25 mas %.3f" % (lo, hi, n, len(O), *v, b)); out.setdefault("poserr", []).append([lo, hi, n, len(O), *v.tolist(), b])

A = json.load(open(sys.argv[8]))["points"]; T = [r for r in C if C[r]["type"] == "T"][0]; T = 11342512; g = {q["band"]: q for q in A[::-1]}; h, z = g["Hubble F160W"], g["Webb F150W"]
for n, p0, e0 in (("PHATTER place", H.xy[T], .0025), ("F160W centroid", np.array(h["pos"]), None)):
    e0 = np.array(h["err"]) if e0 is None else np.array([e0, e0]); p1 = np.array(z["pos"])
    for b in ("Webb F210M", "Webb F430M"):
        q = g[b]; f = (q["t"] - h["t"]) / (z["t"] - h["t"]); d = (np.array(q["pos"]) - p0 - f * (p1 - p0)) * 1000; er = np.sqrt(np.array(q["err"]) ** 2 + ((1 - f) * e0) ** 2 + (f * np.array(z["err"])) ** 2) * 1000; print("(3) T star, line from the", n, "%.3f" % h["t"], "to F150W %.3f:" % z["t"], b, "%.3f lies off by (%.1f +- %.1f, %.1f +- %.1f) mas" % (q["t"], d[0], er[0], d[1], er[1])); out.setdefault("T_line", {})[n + " " + b] = dict(off=d.tolist(), err=er.tolist())
print("(4) recall of gate 3 (A2) with an extra Hubble position error of 0, 10 and 20 mas per axis")
for j in (0.0, 0.010, 0.020):
    f = io.StringIO()
    with contextlib.redirect_stdout(f): G.dwarfs(H, Ws, a, jitter=j)
    v = [x for x in f.getvalue().splitlines() if "planted, found" in x]; print("   %2.0f mas:" % (j * 1000), "; ".join(" ".join(x.split()) for x in v)); out.setdefault("recall_jitter", {})["%.0f" % (j * 1000)] = [float(x.split()[-1]) for x in v]
json.dump(out, open(sys.argv[9], "w"), indent=1)
