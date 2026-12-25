"""Merge all catalogues strip by strip, keep only transient point sources (frozen cuts), and write one small table for linking.
usage: merge.py <cat dir> <work dir> <out.npz> <ra_min> <ra_max> [strip width deg]"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import load  # noqa: E402
from run_search import select  # noqa: E402

M = 0.002  # deg, margin so that counterparts across a strip edge are seen


def nearest(T):
    xy = np.c_[T["x"], T["y"]]; near = np.full(len(xy), 9.0, np.float32)
    for o in np.unique(T["ep"]):
        i = np.where(T["ep"] != o)[0]
        d, _ = cKDTree(xy[T["ep"] == o]).query(xy[i], distance_upper_bound=0.6, workers=-1)
        near[i] = np.minimum(near[i], np.where(np.isfinite(d), d, 9))
    return near


if __name__ == "__main__":
    cat, work, out, lo, hi = sys.argv[1], Path(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
    step = float(sys.argv[6]) if len(sys.argv) > 6 else 0.6
    work.mkdir(parents=True, exist_ok=True); parts, allx, index = [], [], {}
    edges = np.append(np.arange(lo, hi - 1e-9, step), hi)
    for a, b in zip(edges[:-1], edges[1:]):
        f = work / f"strip_{a:.2f}.npz"
        load.main(cat, f, a - M, b + M)
        Z = np.load(f); T = {k: Z[k] for k in Z.files}; X = json.load(open(str(f).replace(".npz", "_exp.json")))
        near = nearest(T); k = select(T, near)
        from load import DE0, tan
        # own strip only: invert by comparing x with the strip edges at each y
        d = np.radians(DE0) + T["y"] / 206264.806
        xa = np.radians(a - load.RA0) * np.cos(d) * 206264.806; xb = np.radians(b - load.RA0) * np.cos(d) * 206264.806
        k &= (T["x"] >= xa) & (T["x"] < xb)
        for e in X:
            if e["file"] not in index:
                index[e["file"]] = len(allx); allx.append(e)
        T["img"] = np.array([index[e["file"]] for e in X], np.int32)[T["img"]]; T["near"] = near
        parts.append({q: v[k] for q, v in T.items()}); print("strip", a, b, "kept", int(k.sum()), "of", len(k), flush=True)
        del T, Z; f.unlink()
    T = {q: np.concatenate([p[q] for p in parts]) for q in parts[0]}
    np.savez(out, **T); np.savez(str(out).replace(".npz", "_near.npz"), near=T["near"])
    json.dump(allx, open(str(out).replace(".npz", "_exp.json"), "w")); print("total", len(T["x"]), "images", len(allx))
