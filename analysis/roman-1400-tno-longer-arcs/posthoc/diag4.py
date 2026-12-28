"""Post hoc, verdicts are not changed: is there a moving source of the right brightness just outside the search radius? For every object not seen again: unfixed sources within 2.5 arcsec of the predicted path,
S/N 4+, within 0.75 mag, that keep the same offset (0.08 arcsec) in 2+ exposures of one pass. The same at 8 places 60 arcsec away. usage as arcs.py's first arguments + arcs.json"""
import sys, json, numpy as np
code, ref, objf, detf, planf, cutf, arcf = sys.argv[1:]
sys.argv = ["arcs.py", ref, objf, detf, planf, cutf, "1", "x", "x"]; sys.path.insert(0, code); import arcs as a, orbit as o
a.load(); A = {r["id"]: r for r in json.load(open(arcf))["objects"]}
def place(p, B, utc):
    pr = o.path(np.array(p), np.array(B), [utc], a.R.roman([utc]), a.R)[0, 0]; ra, de = o.sky(pr, np.array(B)); return o.tan(np.array([ra]), np.array([de]), a.B0)[0]
def chains(i, dx):
    r = A[i]; L = a.local(i)[1]; P = {}
    for e, t, xy, c in L:
        if e["filt"] == "F213" or t is None: continue
        q = place(r["p"], r["B"], e["utc"]) + dx
        if not a.inside(a.shrink(e), q): continue
        P.setdefault(e["epoch"][:2], []).append([(xy[k] - q, float(a.ZP(c[k, 0])), e) for k in t.query_ball_point(q, 2.5) if c[k, 0] >= 4 * c[k, 1] and abs(a.ZP(c[k, 0]) - r["mag"]) < 0.75 and not any(tt is not None and ee["epoch"][:2] != e["epoch"][:2] and tt.query(xy[k])[0] < 0.3 and a.inside(ee["poly"], xy[k]) for ee, tt, _, _ in L) and a.local(i)[0].query(xy[k])[0] > 0.3])
    out = {}
    for ps, V in P.items():
        best = []
        for z in (z for v in V for z in v):
            g = [min((y for y in v if np.hypot(*(y[0] - z[0])) < 0.08), key=lambda y: np.hypot(*(y[0] - z[0])), default=None) for v in V]; g = [y for y in g if y]
            if len(g) > len(best): best = g
        if len(best) >= 2: out[ps] = (len(best), len(V), np.round(np.mean([y[0] for y in best], 0), 2).tolist(), round(float(np.mean([y[1] for y in best])), 1))
    return out
fs = nf = 0
for i, r in A.items():
    if r["verdict"] == "seen again": continue
    real = chains(i, np.zeros(2)); fk = [chains(i, d) for d in a.RING]; fs += sum(bool(f) for f in fk); nf += 8
    print(i, "%.2f" % r["mag"], r["verdict"], r["matched"], "of", r["covering"], "| pass: (exposures, of, offset, mag)", real or "none", "| 1 sigma at the last pass F146: %.2f" % max([h["rad"] / 3 for h in r["hits"] + r["miss"]] or [0]))
print("shifted places with any such chain:", fs, "of", nf)
