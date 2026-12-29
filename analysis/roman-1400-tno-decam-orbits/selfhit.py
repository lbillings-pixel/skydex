"""Controls only (already opened): do the strong peaks of the shifted searches in 2024 lie on the object itself? Geometry only, no image is read.
usage: selfhit.py <code dir> <data dir> <results dir> <id> [lowest 2024 score]"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[1]); import orbit as o, grid
D, R, i = Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]; lo = float(sys.argv[5]) if len(sys.argv) > 5 else 6.; assert i in ("R1400-S084", "R1400-K004"), "controls only"
Rf = o.Ref(D / "ref"); F = json.load(open(R / f"{i}_final.json")); q = next(z for z in json.load(open(D / "step1.json"))["objects"] if z["id"] == i); B = np.array(q["B"])
rows = [r for r in json.load(open(D / "plan2024.json"))[i] if (D / "red2024" / f"{r['md5']}_{r['hdu']}.npz").exists()]; t = np.array(sorted(r["utc"] for r in rows)); ut = np.unique(t); ob = Rf.ctio(ut); true = o.path(np.array(F["p"]), np.array(F["B"]), ut, ob, Rf)[0]; hit = []
for r in json.load(open(R / f"{i}_null24.json"))["res"]:
    for c in r["peaks"]:
        d = c["d24"]
        if d["score"] < lo or d.get("u") is None: continue
        p, C = np.array(c["p"]), np.array(c["C"]); M, amp = grid.modes(p, C, B, ut, ob, Rf); act = [k for k in range(6) if 3 * amp[k] > .05] or [0]
        x = o.path(p + M[:, act] @ np.array(d["u"]), B, ut, ob, Rf)[0]; hit.append((d["score"], r["shift"], c["score"], x, d["night"]))
N = {round(z["shift"], 6): z["sh"] for z in json.load(open(R / f"{i}_null25.json"))["res"]}
hit.sort(key=lambda z: -z[0]); near = lambda s: np.hypot(*s.T)
print(i, "exposures", len(ut), "peaks above", lo, len(hit)); far = []
for s, v, s25, x, nt in hit:
    e = near(x + np.array(N[round(v, 6)]) - true); far.append((s, abs(v), e.min(), np.median(e), (e < 1.5).mean()))
for z in far[:12]: print("  2024 score %.2f, shift %.0f, distance from the object itself: smallest %.2f, median %.2f arcsec; exposures within 1.5 arcsec %.0f%%" % (z[0], z[1], z[2], z[3], 100 * z[4]))
a = np.array(far)
for l, h in ((15, 25), (25, 50), (50, 100), (100, 301)):
    k = (a[:, 1] >= l) & (a[:, 1] < h); print("  shifts %d-%d: peaks %d, highest %.2f, on the object (over 20%% of exposures within 1.5 arcsec) %d" % (l, h, k.sum(), a[k, 0].max() if k.any() else 0, (a[k, 4] > .2).sum()))
