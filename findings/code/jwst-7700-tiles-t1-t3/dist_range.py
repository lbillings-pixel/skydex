"""Distance interval of each link (chi-square rise of 4 over 1/d, with bound orbits) from the positions and rates of the three epochs.

usage: dist_range.py <proc_dir> <out.json>      position errors from each track's fit, plus 5 mas in quadrature (about 0.16 pixel; alignment scatter is 0.05 pixel)
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orbit import AS, RATE_FLOOR, Orbit, observer, unit, vesc  # noqa: E402

proc, out = sys.argv[1:3]; obs = observer(f"{proc}/jwst_ephem.json"); R = []
for r in json.load(open(f"{proc}/checks.json")):
    t = np.array(r["t"]); o, o2 = (Orbit(obs, t + s, r["tm"], r["ra0"], r["de0"]) for s in (0, 0.02)); u = np.array([unit(a, d) for a, d in zip(r["ra"], r["dec"])]); X = np.stack([u @ o.e / (u @ o.n), u @ o.q / (u @ o.n)], 1) * AS; G = np.linspace(1 / 300, 1 / 20, 3000); chi = np.full(len(G), np.inf); Y, W = [], []
    for k, (d, i) in enumerate(r["who"]):
        T = json.load(open(f"{proc}/{d}_tracks.json")); q = T["epochs"][k]["tracks"][i]; J = np.linalg.inv(np.array(T["J"])); S = np.block([[J, np.zeros((2, 2))], [np.zeros((2, 2)), J * 24]]); C = S @ np.array(q["cov"]).reshape(4, 4) @ S.T + np.diag([0.005 ** 2] * 2 + [(RATE_FLOOR * 24) ** 2] * 2); Y.append(np.r_[X[k], J @ (q["vx"], q["vy"]) * 24]); W.append(np.linalg.inv(C))
    for n, g in enumerate(G):
        dz, px, py = o.design(g); dz2, px2, py2 = o2.design(g); A, b, c0 = np.zeros((4, 4)), np.zeros(4), 0.0
        for k in range(3):                                      # observed = M p + c, p = (ax, bx, ay, by)
            z, dzt = dz[k], (dz2[k] - dz[k]) / 0.02; M = np.array([[1 / z, o.t[k] / z, 0, 0], [0, 0, 1 / z, o.t[k] / z], [-dzt / z ** 2, 1 / z - o.t[k] * dzt / z ** 2, 0, 0], [0, 0, -dzt / z ** 2, 1 / z - o.t[k] * dzt / z ** 2]])
            c = np.array([px[k] / z, py[k] / z, (px2[k] - px[k]) / 0.02 / z - px[k] * dzt / z ** 2, (py2[k] - py[k]) / 0.02 / z - py[k] * dzt / z ** 2]); y = Y[k] - c; A += M.T @ W[k] @ M; b += M.T @ W[k] @ y; c0 += y @ W[k] @ y
        p = np.linalg.solve(A, b)
        if np.hypot(p[1], p[3]) < vesc(g):
            chi[n] = c0 - b @ p
    m = chi.min(); ok = 1 / G[chi < m + 4]; R.append(dict(joint=r["joint"], accepted=r["accepted"], dist=float(1 / G[chi.argmin()]), lo=float(ok.min()), hi=float(ok.max()), chi2=float(m), dof=7)); print(round(r["joint"], 1), "d", round(R[-1]["dist"], 1), "range", round(ok.min(), 1), round(ok.max(), 1), "chi2", round(m, 1), "for 7 dof")
json.dump(R, open(out, "w"), indent=1)
