"""Step 5 of the pre-registration over a whole tile: one track per epoch, tracks of all eight detectors on one tangent plane.

usage: link_tile.py <proc_dir> <cal_dir> <suffix: "" | _shuffle | _flip | _inj1 | _inj2> [offset_seed ...]
Writes links<suffix>[_off<seed>].json. Pairs are found with a k-d tree around the position each epoch 1 track's own rate predicts (5 sigma).
With an offset seed, epoch 2 is displaced by 5-20 arcsec in a random direction (Null 3).
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orbit import AS, CHI_RATE, DET, GM, RATE_FLOOR, RMS_MAX, Orbit, frame, observer, passes, unit  # noqa: E402

warnings.filterwarnings("ignore")
G_GRID = 1 / np.array([25., 30., 35., 40., 45., 50., 60., 80., 120., 300.])


def load(proc, cald, null):
    E = [dict(X=[], Y=[], V=[], C=[], sn=[], mag=[], ra=[], dec=[], who=[], t=[]) for _ in range(3)]
    ra0 = de0 = None
    for d in DET:
        T = json.load(open(f"{proc}/{d}{null}_tracks.json")); m = json.load(open(f"{proc}/{d}_meta.json"))
        w = WCS(fits.getheader(f"{cald}/{m['files'][0]}", "SCI"), naxis=2)
        if ra0 is None:
            ra0, de0 = map(float, w.all_pix2world(1023.5, 1023.5, 0)); n, e, q = frame(ra0, de0)
        Ji = np.linalg.inv(np.array(T["J"]))
        for k, ep in enumerate(T["epochs"]):
            tr = ep["tracks"]
            if not tr:
                continue
            a, b = w.all_pix2world([r["x"] - m["pad"] for r in tr], [r["y"] - m["pad"] for r in tr], 0)
            u = np.array([unit(i, j) for i, j in zip(a, b)])
            E[k]["X"] += list((u @ e) / (u @ n) * AS); E[k]["Y"] += list((u @ q) / (u @ n) * AS)
            E[k]["V"] += [Ji @ (r["vx"], r["vy"]) for r in tr]
            E[k]["C"] += [Ji @ np.array(r["cov"]).reshape(4, 4)[2:, 2:] @ Ji.T + np.eye(2) * RATE_FLOOR ** 2 for r in tr]
            E[k]["sn"] += [r["sn"] for r in tr]; E[k]["mag"] += [m["zp"] - 2.5 * np.log10(r["flux"]) for r in tr]
            E[k]["ra"] += list(a); E[k]["dec"] += list(b); E[k]["who"] += [(d, i) for i in range(len(tr))]; E[k]["t"].append(ep["t0"])
    t = np.array([np.mean(x["t"]) for x in E])
    for x in E:
        assert np.ptp(x["t"]) < 1e-4                        # the eight detectors expose together
        for c in ("X", "Y", "V", "C", "sn", "mag", "ra", "dec"):
            x[c] = np.array(x[c])
    return E, t, ra0, de0


def solve(E, idx, t, gg, des, eps):
    best = None; A = np.vstack([np.ones(3), t]).T; Ap = np.linalg.pinv(A)
    X0 = np.array([E[k]["X"][m] for k, m in enumerate(idx)]); Y0 = np.array([E[k]["Y"][m] for k, m in enumerate(idx)])
    Ci = [np.linalg.inv(E[k]["C"][m]) for k, m in enumerate(idx)]; V = [E[k]["V"][m] for k, m in enumerate(idx)]
    for g, ((dz, px, py), (dz2, px2, py2)) in zip(gg, des):
        X, Y = X0 * dz - px, Y0 * dz - py; cx, cy = Ap @ X, Ap @ Y
        if np.hypot(cx[1], cy[1]) > np.sqrt(2 * GM * g) * g * AS:
            continue
        ss = ((X - A @ cx) ** 2 + (Y - A @ cy) ** 2).sum()
        mx = (cx[1] + (px2 - px) / eps - X0 * (dz2 - dz) / eps) / dz / 24; my = (cy[1] + (py2 - py) / eps - Y0 * (dz2 - dz) / eps) / dz / 24
        ch = [float((V[k] - (mx[k], my[k])) @ Ci[k] @ (V[k] - (mx[k], my[k]))) for k in range(3)]
        c2 = ss / 0.01 ** 2 + sum(ch)
        if best is None or c2 < best[0]:
            best = (c2, g, float(np.sqrt(ss / 3)), ch, cx, cy)
    return best


def link(E, t, ra0, de0, obs, off=None):
    tm = t.mean(); eps = 0.02
    X1, Y1 = E[1]["X"], E[1]["Y"]
    if off is not None:
        rng = np.random.default_rng(off); rr, an = rng.uniform(5, 20), rng.uniform(0, 2 * np.pi); E = [E[0], dict(E[1], X=X1 + rr * np.cos(an), Y=Y1 + rr * np.sin(an)), E[2]]
    orb, orb2 = Orbit(obs, t, tm, ra0, de0), Orbit(obs, t + eps, tm, ra0, de0); seen = set(); I = [np.linalg.inv(x["C"]) for x in E]
    sig0 = np.sqrt(np.array([np.linalg.eigvalsh(c)[-1] for c in E[0]["C"]])) * 24
    for g in G_GRID:
        dz, px, py = orb.design(g); dz2, px2, py2 = orb2.design(g); vmax = np.sqrt(2 * GM * g) * g * AS * 1.05
        L = [np.stack([E[k]["X"] * dz[k] - px[k], E[k]["Y"] * dz[k] - py[k]], 1) for k in range(3)]
        R = [np.stack([E[k]["V"][:, 0] * 24 * dz[k] + E[k]["X"] * (dz2 - dz)[k] / eps - (px2 - px)[k] / eps, E[k]["V"][:, 1] * 24 * dz[k] + E[k]["Y"] * (dz2 - dz)[k] / eps - (py2 - py)[k] / eps], 1) for k in range(3)]
        T1, T2 = cKDTree(L[1]), cKDTree(L[2]); D = t[2] - t[0]; f = (t[1] - t[0]) / D
        for i in range(len(L[0])):
            j = np.array(T2.query_ball_point(L[0][i] + R[0][i] * D, 5 * sig0[i] * D + 0.5), int)
            if not len(j):
                continue
            B = (L[2][j] - L[0][i]) / D; d0, d2 = (R[0][i] - B) / 24, (R[2][j] - B) / 24
            ok = (np.hypot(*B.T) < vmax) & (np.einsum("ij,jk,ik->i", d0, I[0][i], d0) < 25) & (np.einsum("ij,ijk,ik->i", d2, I[2][j], d2) < 25)
            j, B = j[ok], B[ok]
            for jj, b, ks in zip(j, B, T1.query_ball_point(L[0][i] + B * D * f, 0.6) if len(j) else []):
                for k in ks:
                    dv = (R[1][k] - b) / 24
                    if dv @ I[1][k] @ dv <= 25:
                        seen.add((i, int(k), int(jj)))
    gg = np.linspace(1 / 1000, 1 / 24, 240); des = [(orb.design(g), orb2.design(g)) for g in gg]; out = []
    for idx in seen:
        b = solve(E, idx, t - tm, gg, des, eps)
        if b and b[2] < RMS_MAX and max(b[3]) < CHI_RATE:
            sn = [float(E[k]["sn"][m]) for k, m in enumerate(idx)]; mag = [float(E[k]["mag"][m]) for k, m in enumerate(idx)]
            out.append(dict(who=[E[k]["who"][m] for k, m in enumerate(idx)], dist=1 / b[1], rms=b[2], chi2rate=b[3], sn=sn, joint=float(np.sqrt(np.sum(np.square(sn)))), mag=mag, dmag=max(mag) - min(mag),
                            ra=[float(E[k]["ra"][m]) for k, m in enumerate(idx)], dec=[float(E[k]["dec"][m]) for k, m in enumerate(idx)], a=b[4].tolist(), b=b[5].tolist(), t=t.tolist(), tm=float(tm), ra0=ra0, de0=de0))
    keep = []                                                # the same object can be tracked on two overlapping grids: keep its best link
    for r in sorted(out, key=lambda r: -r["joint"]):
        if not any(all(np.hypot((r["ra"][k] - q["ra"][k]) * np.cos(np.radians(r["dec"][k])), r["dec"][k] - q["dec"][k]) * 3600 < 0.15 for k in range(3)) for q in keep):
            keep.append(r)
    return keep


if __name__ == "__main__":
    proc, cald, null = sys.argv[1:4]; E, t, ra0, de0 = load(proc, cald, null); obs = observer(f"{proc}/jwst_ephem.json")
    for off in [None] + [int(s) for s in sys.argv[4:]]:
        if off is None and len(sys.argv) > 4 and Path(f"{proc}/links{null}.json").exists():
            continue
        L = link(E, t, ra0, de0, obs, off); acc = [r for r in L if passes(r)]
        json.dump(L, open(f"{proc}/links{null}{'' if off is None else '_off%d' % off}.json", "w"))
        print("tile" + null, "offset", off, "tracks", [len(x["X"]) for x in E], "links", len(L), "joint>=10:", sum(r["joint"] >= 10 and r["dmag"] < 0.75 for r in L), "accepted", len(acc), flush=True)
        if "_inj" not in null:
            for r in [r for r in L if r["joint"] >= 10][:14]:
                print("  ", r in acc, "joint", round(r["joint"], 1), "S/N", np.round(r["sn"], 1).tolist(), "mag", np.round(r["mag"], 2).tolist(), "d", round(r["dist"], 1), "rms", round(r["rms"], 4), "on", [x[0] for x in r["who"]])
