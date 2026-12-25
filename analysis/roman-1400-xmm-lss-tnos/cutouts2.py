"""Round 2 of the blind image check: decoys laid along the paths of real cases. usage: cutouts2.py plan <plan.json> <cat dir> <plan2.json>
(then cutouts.py make with plan2.json; the real cases' cut-outs are reused by cutouts2.py reuse <plan.json> <old cache> <plan2.json> <new cache>)"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cutouts import cat, pix  # noqa: E402

if sys.argv[1] == "plan":
    rng = np.random.default_rng(1402); P0 = json.load(open(sys.argv[2])); real = [dict(p, old=i) for i, p in enumerate(P0) if p["kind"] == "real"]; P = list(real)
    todo = [("blank", 12), ("stationary", 12)]; donors = [real[i] for i in rng.permutation(len(real))]; got = {"blank": 0, "stationary": 0}; used = 0
    for p in donors:
        if used == 8: break
        C = [cat(sys.argv[3], f) for f in p["files"]]; c = C[0]; j = np.argmin(np.hypot(c["x_psf"] - p["xy"][0][0], c["y_psf"] - p["xy"][0][1])); s1 = (c["ra_psf"][j], c["dec_psf"][j])
        step2 = np.array(p["xy"][1]) - pix(C[1], *s1); step3 = np.array(p["xy"][2]) - np.array(p["xy"][3]); new = []
        for n in ("blank", "blank", "stationary", "stationary"):
            if got[n] + sum(q["kind"] == n for q in new) >= 12: continue
            for _ in range(400):
                near = np.hypot(c["x_psf"] - p["xy"][0][0], c["y_psf"] - p["xy"][0][1])
                q = np.where((near < 1200) & (near > 40) & (c["psf_gof"] < 1.6) & (c["sharpness"] > 0) & (c["sharpness"] < 1.1) & ((abs(np.log(np.maximum(c["psf_flux"], 1e-9) / p["flux"])) < 0.35) if n == "stationary" else True))[0]
                if not len(q): break
                j = rng.choice(q); ra, de = c["ra_psf"][j], c["dec_psf"][j]
                if n == "blank": ra += rng.uniform(-4, 4) / 3600; de += rng.uniform(-4, 4) / 3600
                a = [pix(z, ra, de) for z in C]; xy = [a[0], (np.array(a[1]) + step2).tolist(), (np.array(a[2]) + step3).tolist(), a[2]]
                if min(min(v) for v in xy) < 45 or max(max(v) for v in xy) > 4040: continue
                d = [np.hypot(z["x_psf"] - v[0], z["y_psf"] - v[1]).min() for z, v in zip((C[0], C[1], C[2], C[2]), xy)]
                if n == "blank" and min(d) < 7: continue
                if n == "stationary" and (d[0] > 1 or d[3] > 1 or d[2] < 7): continue
                new.append(dict(kind=n, files=p["files"], xy=xy)); break
        if new:
            used += 1; P += new
            for q in new: got[q["kind"]] += 1
    json.dump(P, open(sys.argv[4], "w")); print(got, "image sets", used, "images", len({f for p in P if "old" not in p for f in p["files"]}))
else:
    P = json.load(open(sys.argv[4])); new = Path(sys.argv[5]); new.mkdir(parents=True, exist_ok=True)
    for n, p in enumerate(P):
        if "old" in p:
            for q in range(4): shutil.copy(Path(sys.argv[3]) / f"{p['old']}_{q}.npy", new / f"{n}_{q}.npy")
    print("copied", sum("old" in p for p in P))
