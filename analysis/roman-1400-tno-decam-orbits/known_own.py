"""Second comparison with the Minor Planet Center's orbits (note A25): every entry beyond 25 au on the dates on which it was itself observed, where even a poor orbit gives the right place.
usage: known_own.py <data dir> <results dir> <directory of the files>   -> known_own_dates.json"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import known as k, orbit as o
LO = 47892.  # 1990
def places(X, V, R, times):
    """directions (unit vectors) of the entries from the Earth's centre, each at its own time, for every array of times"""
    a = o.integrate(X, V, LO - 5, R); b = o.integrate(X, V, 61500., R); ts = np.r_[a[0], b[0][1:]]; x = np.concatenate([a[1], b[1][1:]]); v = np.concatenate([a[2], b[2][1:]]); j = np.arange(len(X)); out = []
    def at(t): i = np.clip(np.searchsorted(ts, t) - 1, 0, len(ts) - 2); h = (ts[i + 1] - ts[i])[:, None]; s = ((t - ts[i]) / h[:, 0])[:, None]; return (2 * s**3 - 3 * s**2 + 1) * x[i, j] + (s**3 - 2 * s**2 + s) * h * v[i, j] + (-2 * s**3 + 3 * s**2) * x[i + 1, j] + (s**3 - s**2) * h * v[i + 1, j]
    for t in times:
        t = np.maximum(t, LO); E = R.geo(t); lt = 0.
        for _ in range(3): d = at(t + o.UTC2TDB - lt) - E; r = np.linalg.norm(d, axis=1); lt = r / o.C
        out.append(d / r[:, None])
    return out
def compare(f, Q, R):
    T = k.table(f); ok = (T["e"] < 1) & (T["a"] > 0); far = ok.copy(); far[ok] = np.linalg.norm(k.helio({a: b[ok] for a, b in T.items() if isinstance(b, np.ndarray)}, 61400.)[0], axis=1) > 25; dated = np.char.str_len(T["last"]) == 8; S = {a: b[far & dated] for a, b in T.items() if isinstance(b, np.ndarray)}
    X, V = k.helio(S, None); X, V = k.to_T0(X + R.f["sun"](S["ep"]), V + R.f["sun"].derivative()(S["ep"]), S["ep"], R); y = S["last"].astype(int); last = k.day(y // 10000, y // 100 % 100, y % 100) + .5
    first = last - np.array([float(a.split()[0]) if "day" in a else 30. for a in S["arc"]]); P = places(X, V, R, (first, last)); out = dict(beyond_25_au=int(far.sum()), without_a_date=int((far & ~dated).sum()), last_seen_before_1990=int((last < LO).sum()), targets={})
    for i, q in Q.items():
        s, tol = [], []
        for t, u in zip((first, last), P): a, d = np.radians(q["ra"](t)), np.radians(q["de"](t)); w = np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]; s.append(np.where(t >= max(q["t"][0], LO), np.linalg.norm(u - w, axis=1) * o.AS, np.inf)); tol.append(np.maximum(k.TOL, 3 * q["sig"](t)))
        full = (s[0] <= tol[0]) & (s[1] <= tol[1]); near = np.argsort(s[1])[:3]; row = lambda j: dict(name=str(S["name"][j]), arcsec=[round(float(s[0][j]), 2), round(float(s[1][j]), 2)], last=str(S["last"][j]), arc=str(S["arc"][j]), oppositions=int(S["opp"][j])); out["targets"][i] = dict(compared=int(np.isfinite(s[0]).sum()), match=[row(j) for j in np.where(full)[0]], nearest=[row(j) for j in near])
    return out
if __name__ == "__main__":
    D, OUT, M = map(Path, sys.argv[1:4]); [k.committed(Path(__file__).parent / f) for f in ("known.py", "known_own.py")]; k.committed(OUT / "known_objects.json"); R = k.Long(); ids = sorted(z["id"] for z in json.load(open(OUT / "verdicts.json")) if z["accepted"]) + ["R1400-S084", "R1400-K004"]; Q = k.targets(OUT, ids, R); res = {}
    for f in ("MPCORB.DAT.gz", "Distant.txt", "Unusual.txt"):
        r = res[f] = compare(M / f, Q, R); print(f, {a: b for a, b in r.items() if a != "targets"})
        for i in ids: z = r["targets"][i]; print("  ", i, "compared", z["compared"], "MATCH" if z["match"] else "none", z["match"], "| nearest", z["nearest"][0])
    (OUT / "known_own_dates.json").write_text(json.dumps(res, indent=0) + "\n", newline="\n"); print("wrote known_own_dates.json")
