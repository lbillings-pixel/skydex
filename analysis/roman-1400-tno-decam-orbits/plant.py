"""Planted objects for one object and season: allowed orbits moved across the path into empty strips, so the object's own path is never touched.
usage: plant.py <ref dir> <step1.json> <plan.json> <object id> <seed> <n> <extra mag> <plants.json> <truth.json> [first season's truth.json: the same orbits and shifts in the other season]"""
import collections, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o, grid
COL = dict(g=1.45, r=0.70, i=0.40)
def main(ref, step1, planf, oid, seed, n, dm, outp, outt, same=None):
    R = o.Ref(ref); q = next(z for z in json.load(open(step1))["objects"] if z["id"] == oid); rows = sorted(json.load(open(planf))[oid], key=lambda r: r["utc"]); B, p, C = np.array(q["B"]), np.array(q["p"]), np.array(q["cov"]); t = np.array([r["utc"] for r in rows]); ut, inv = np.unique(t, return_inverse=True); ob = R.ctio(ut)
    rng = np.random.default_rng(int(seed)); L = np.linalg.cholesky(C); P = []
    while len(P) < int(n):
        e = rng.normal(size=6)
        if e @ e < 9 and o.energy(p + L @ e, B, R)[0] < 0: P.append(p + L @ e)
    W = o.path(np.array(P), B, ut, ob, R); X = o.path(p + rng.normal(size=(300, 6)) @ L.T, B, ut, ob, R)[:, len(ut) // 2]; ac = np.linalg.eigh(np.cov(X.T))[1][:, 0]
    d = np.concatenate([np.arange(20, 300, 7.0), -np.arange(20, 300, 7.0)]); rng.shuffle(d); d = d[:len(P)]; T1 = json.load(open(same)) if same else None
    if T1: P = [np.array(z["p"]) for z in T1]; d = [z["shift"] for z in T1]; ac = np.array(T1[0]["across"]); W = o.path(np.array(P), B, ut, ob, R)
    out, truth = collections.defaultdict(list), []
    for k, (w, s) in enumerate(zip(W, d)):
        w = w + s * ac; ra, de = o.sky(w, B); truth.append(dict(k=k, p=P[k].tolist(), shift=float(s), across=ac.tolist(), dm=float(dm)))
        for r, j in zip(rows, inv): out[f"{r['md5']}_{r['hdu']}"].append([float(ra[j]), float(de[j]), q["mag146"] + COL[r["filt"]] + float(dm) + float(rng.normal(0, .1)), 0., 0.])
    json.dump(out, open(outp, "w")); json.dump(truth, open(outt, "w"))
if __name__ == "__main__": main(*sys.argv[1:])
