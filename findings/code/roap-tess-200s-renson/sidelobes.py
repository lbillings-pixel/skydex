"""Exploratory (A6): rotational side lobes. The main peak is fitted and removed per sector, then the summed normalised power is read at f +- k*frot
(k = 1, 2; within 0.02 /d) and compared with the same reading at 2,000 random offsets of 0.1-5 /d. usage: sidelobes.py <lc_dir> <alias.json> <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pixels, search  # noqa: E402
AL = json.load(open(sys.argv[2])); out = {}
for t in (149850524, 190600952, 170902706, 429182005):
    a = AL[str(t)]; frot = 1 / a["rotation"]["P_days"]
    for k, f in enumerate(pixels.STARS[t][2]):
        if f < 60:
            continue
        Z = []
        for s in pixels.STARS[t][3]:
            p = Path(sys.argv[1]) / f"hlsp_qlp_tess_ffi_s{s:04d}-{t:016d}_tess_v01_llc.fits"
            if not p.exists():
                continue
            tt, y, _ = search.clean(*search.load(p)); y = y - y.mean(); fs = next(q[1] for q in a["freqs"][k]["f"]["per_sector"] if q[0] == s)
            B = np.c_[np.cos(2 * np.pi * fs * tt), np.sin(2 * np.pi * fs * tt)]; Z.append(search.norm_power(tt, y - B @ np.linalg.lstsq(B, y, rcond=None)[0])[0])
        T = np.sum(Z, 0); f0 = a["freqs"][k]["f"]["mean"]; rd = lambda x: float(T[abs(search.F - x) <= 0.02].max()); rng = np.random.default_rng(5)
        R = np.array([rd(f0 + rng.choice([-1, 1]) * rng.uniform(0.1, 5)) for _ in range(2000)]); r = {f"{h:+d}": dict(f=round(f0 + h * frot, 3), power=round(rd(f0 + h * frot), 1), chance=round(float((R >= rd(f0 + h * frot)).mean()), 4)) for h in (-2, -1, 1, 2)}
        out[f"{t}:{f}"] = dict(frot=round(frot, 4), random_median=round(float(np.median(R)), 1), random_max=round(float(R.max()), 1), lobes=r); print(t, f, out[f"{t}:{f}"])
json.dump(out, open(sys.argv[3], "w"), indent=0)
