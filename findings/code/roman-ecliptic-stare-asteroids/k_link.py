"""Stage 2: link orphans into straight-line tracklets inside each filter block.

Usage: python -I k_link.py <orphans.parquet> <out_prefix> [--shuffle SEED]

--shuffle permutes exposure times within each block before linking: positions stay real, but a real
mover no longer lies on a straight line in (t, x, y), so whatever links survive are chance alignments.

Search limits (stated, not tuned on results): 1 <= rate <= 60 arcsec/h; seeds from exposure pairs
1-3 steps apart; a seed must collect >= 5 detections within +-8 exposures before it is followed.
"""
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

VMIN, VMAX, SIG_POS, W, N1 = 1.0, 60.0, 0.08, 8, 5
EDGE = 12  # px: drop detections hugging a detector edge


def fit(t, x, y, quad):
    tm = t.mean()
    A = np.vstack([np.ones_like(t), t - tm] + ([0.5 * (t - tm) ** 2] if quad else [])).T
    cx, *_ = np.linalg.lstsq(A, x, rcond=None)
    cy, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = np.hypot(x - A @ cx, y - A @ cy)
    return tm, cx, cy, float(np.sqrt((res ** 2).mean())), res


def predict(tm, cx, cy, t):
    dt = t - tm
    px = cx[0] + cx[1] * dt + (0.5 * cx[2] * dt * dt if len(cx) > 2 else 0)
    py = cy[0] + cy[1] * dt + (0.5 * cy[2] * dt * dt if len(cy) > 2 else 0)
    return px, py


def link_block(O, times):
    exps = sorted(times, key=lambda e: times[e])
    T = np.array([times[e] for e in exps])
    idx = [np.where(O.iexp.values == e)[0] for e in exps]
    P = O[["x", "y"]].values
    trees = [cKDTree(P[i]) if len(i) else None for i in idx]
    n = len(exps)
    cand = []  # (a_gid, b_gid, i)
    for i in range(n):
        if trees[i] is None:
            continue
        for dj in (1, 2, 3):
            j = i + dj
            if j >= n or trees[j] is None:
                continue
            dt = T[j] - T[i]
            m = trees[i].sparse_distance_matrix(trees[j], VMAX * dt, output_type="ndarray")
            m = m[m["v"] >= VMIN * dt]
            if not len(m):
                continue
            a, b = idx[i][m["i"]], idx[j][m["j"]]
            V = (P[b] - P[a]) / dt
            hits = np.zeros(len(a), int)
            for k in range(max(0, i - W), min(n, j + W + 1)):
                if trees[k] is None:
                    continue
                tol = min(2.0, 0.25 + 2 * 1.414 * SIG_POS * abs(T[k] - T[i]) / dt)
                d, _ = trees[k].query(P[a] + V * (T[k] - T[i]), distance_upper_bound=tol)
                hits += np.isfinite(d)
            keep = hits >= N1
            cand += list(zip(a[keep], b[keep], [i] * int(keep.sum()), [j] * int(keep.sum()), hits[keep]))
    cand.sort(key=lambda c: -c[4])
    tracks, used = [], set()
    for a, b, i, j, _ in cand:
        if (a in used) and (b in used):
            continue
        mem = np.array([a, b])
        quad = False
        for it in range(6):
            t = O.t_use.values[mem]
            tm, cx, cy, rms, _ = fit(t, P[mem, 0], P[mem, 1], quad)
            sfit = max(rms, 0.05)
            sxx = max(((t - tm) ** 2).sum(), 1e-6)
            new = []
            for k in range(n):
                if trees[k] is None:
                    continue
                px, py = predict(tm, cx, cy, T[k])
                spred = sfit * np.sqrt(1 / len(mem) + (T[k] - tm) ** 2 / sxx)
                tol = min(2.0 if len(mem) < 5 else 1.0, 0.25 + 3 * spred)
                d, loc = trees[k].query([px, py], distance_upper_bound=tol)
                if np.isfinite(d):
                    new.append(idx[k][loc])
            new = np.array(sorted(new))
            if len(new) < 3:
                mem = new
                break
            if len(new) == len(mem) and (new == mem).all() and it > 0:
                break
            mem = new
            span = O.t_use.values[mem].max() - O.t_use.values[mem].min()
            quad = len(mem) >= 10 and span > 1.5
        if len(mem) < 5:
            continue
        t = O.t_use.values[mem]
        tm, cx, cy, rms, res = fit(t, P[mem, 0], P[mem, 1], quad)
        speed = float(np.hypot(cx[1], cy[1]))
        if rms > 0.3 or not (VMIN <= speed <= VMAX):
            continue
        tracks.append(dict(mem=mem, n=len(mem), tm=tm, x0=cx[0], y0=cy[0], vx=cx[1], vy=cy[1],
                           ax=cx[2] if quad else 0.0, ay=cy[2] if quad else 0.0, rms=rms, speed=speed,
                           span=float(t.max() - t.min()), nexp=n))
        used.update(mem.tolist())
    tracks.sort(key=lambda r: (-r["n"], r["rms"]))
    kept = []
    for tr in tracks:
        s = set(tr["mem"].tolist())
        if all(len(s & set(q["mem"].tolist())) < 3 for q in kept):
            kept.append(tr)
    return kept


def main():
    inp, prefix = sys.argv[1], sys.argv[2]
    seed = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[3] == "--shuffle" else None
    O = pd.read_parquet(inp)
    O = O[(O.x_centroid > EDGE) & (O.x_centroid < 4088 - EDGE) & (O.y_centroid > EDGE) & (O.y_centroid < 4088 - EDGE)].reset_index(drop=True)
    O["gid"] = np.arange(len(O))
    rng = np.random.default_rng(seed)
    rows, members = [], []
    for blk in sorted(O.block.unique()):
        ob = O[O.block == blk].reset_index(drop=True)
        times = ob.groupby("iexp").t_h.first().to_dict()
        if seed is not None:
            keys = list(times)
            vals = rng.permutation([times[k] for k in keys])
            times = dict(zip(keys, vals))
        ob["t_use"] = ob.iexp.map(times)
        tr = link_block(ob, times)
        for k, r in enumerate(tr):
            tid = f"b{blk}_{k:04d}"
            m = ob.iloc[r.pop("mem")]
            members.append(m.assign(tid=tid))
            rows.append(dict(tid=tid, block=int(blk), **r))
        print("block", blk, "orphans", len(ob), "tracklets", len(tr), flush=True)
    T = pd.DataFrame(rows)
    T.to_parquet(prefix + "_tracklets.parquet")
    pd.concat(members, ignore_index=True).to_parquet(prefix + "_members.parquet")
    print("n-detections histogram by block:")
    print(T.groupby(["block", pd.cut(T.n, [4, 5, 6, 8, 12, 20, 48])]).size().unstack(fill_value=0))


if __name__ == "__main__":
    main()
