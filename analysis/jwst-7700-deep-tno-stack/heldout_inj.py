"""Held-out miss of injected objects (same rule as check_links.py): size by omitted epoch, for joint S/N 12-35, and which links pass 0.3 arcsec.

usage: heldout_inj.py <proc_dir> <cal_dir> <out.json> [check]    'check' repeats the real candidates and compares with check_links.py
"""
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import link  # noqa: E402
from link import AS, GM  # noqa: E402

warnings.filterwarnings("ignore")
DET = ["nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"]; G = np.linspace(1 / 1000, 1 / 24, 400)


def misses(r, T, Ji, des, oe):
    u = np.array([link.unit(a, d) for a, d in zip(r["ra"], r["dec"])]); PX = np.stack([u @ oe.e / (u @ oe.n), u @ oe.q / (u @ oe.n)], 1) * AS; tr = [T["epochs"][k]["tracks"][r["idx"][k]] for k in range(3)]; t = oe.t
    RV = np.array([Ji @ (a["vx"], a["vy"]) for a in tr]) * 24; CV = [np.linalg.inv(Ji @ np.array(a["cov"]).reshape(4, 4)[2:, 2:] @ Ji.T + np.eye(2) * 1e-4) / 576 for a in tr]; out = []
    for h in range(3):
        i, j = [k for k in range(3) if k != h]; best = None
        for g, ((dz, px, py), (dz2, px2, py2)) in zip(G, des):
            p, p2 = np.stack([px, py], 1), np.stack([px2, py2], 1); Z = PX * dz[:, None] - p; b = (Z[j] - Z[i]) / (t[j] - t[i]); a = Z[i] - b * t[i]
            if np.hypot(*b) > np.sqrt(2 * GM * g) * g * AS:
                continue
            c2 = 0
            for k in (i, j):
                d = RV[k] - (b + (p2[k] - p[k]) / 0.02 - PX[k] * (dz2[k] - dz[k]) / 0.02) / dz[k]; c2 += d @ CV[k] @ d
            if best is None or c2 < best[0]:
                best = (c2, float(np.hypot(*((a + b * t[h] + p[h]) / dz[h] - PX[h]))))
        out.append(best[1] if best else 99.0)
    return out


def work(a):
    proc, d, tag = a; link.use_headers(proc, tag); T = json.load(open(f"{proc}/{d}{tag}_tracks.json")); Ji = np.linalg.inv(np.array(T["J"])); L = [r for r in json.load(open(f"{proc}/{d}{tag}_links.json")) if r["joint"] >= 12 and r["dmag"] < 0.75 and min(r["sn"]) >= 5]
    if not L:
        return []
    if tag:                                                  # keep links that match an injected object in all epochs (not real tracks or mix-ups)
        I = np.array([[[np.mean(o[c][16 * k:16 * k + 16]) for c in ("ra", "dec")] for k in range(3)] for o in json.load(open(f"{proc}/{d}{tag.replace('_inj', '_inject')}.json"))])
        L = [r for r in L if (np.hypot((I[:, :, 0] - r["ra"]) * np.cos(np.radians(r["dec"])), I[:, :, 1] - r["dec"]).max(1) * 3600 < 0.1).any()]
    r = L[0]; te = np.array(r["t"]); oe, o2 = link.Orbit(te, r["tm"], r["ra0"], r["de0"]), link.Orbit(te + 0.02, r["tm"], r["ra0"], r["de0"]); des = [(oe.design(g), o2.design(g)) for g in G]
    return [dict(det=d, tag=tag, idx=r["idx"], joint=r["joint"], miss=misses(r, T, Ji, des, oe)) for r in L]


if __name__ == "__main__":
    proc, _, out = sys.argv[1:4]
    if len(sys.argv) > 4:
        for d in DET:
            for r in work((proc, d, "")):
                c = [q["miss_arcsec"] for x in json.load(open(f"{proc}/{d}_checks.json")) if abs(x["joint_filter"] - r["joint"]) < 1e-6 for q in x["held"]]; print(d, np.round(r["miss"], 3).tolist(), "check_links", np.round(c, 3).tolist())
    with ProcessPoolExecutor(4) as ex:
        R = sum(ex.map(work, [(proc, d, f"_inj{b}") for d in DET for b in (1, 2)]), [])
    M = np.array([r["miss"] for r in R if r["joint"] < 35]); S = dict(n=len(M), p50=np.median(M, 0).tolist(), p95=np.percentile(M, 95, axis=0).tolist(), frac_pass=float((M < 0.3).all(1).mean()), frac_pass_all=float(np.mean([max(r["miss"]) < 0.3 for r in R])))
    json.dump(dict(summary=S, links=R), open(out, "w")); print(S)
