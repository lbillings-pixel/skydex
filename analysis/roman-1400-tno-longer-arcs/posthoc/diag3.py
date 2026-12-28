"""Post hoc checks; verdicts are not changed. (1) S049: do the sources just outside the search radius move with the object? (2) all objects: 'not confirmed' again when exposures with a bright neighbour do not count."""
import sys, json, numpy as np
code, ref, objf, detf, planf, cutf, arcf = sys.argv[1:]
sys.argv = ["arcs.py", ref, objf, detf, planf, cutf, "1", "x", "x"]; sys.path.insert(0, code); import arcs as a, orbit as o
a.load(); A = {r["id"]: r for r in json.load(open(arcf))["objects"]}
def place(p, B, utc):
    pr = o.path(np.array(p), np.array(B), [utc], a.R.roman([utc]), a.R)[0, 0]; ra, de = o.sky(pr, np.array(B)); return o.tan(np.array([ra]), np.array([de]), a.B0)[0]
i = "R1400-S049"; r = A[i]; B = np.array(r["B"]); L = a.local(i)[1]; print(i, "first detections: tag, chi", [(g, round(float(np.sqrt(c)), 1)) for g, c in zip(r["tag"], r["chi_each"])])
cand = []
for e, t, xy, c in L:
    if e["filt"] == "F213" or t is None: continue
    q = place(r["p"], B, e["utc"])
    if not a.inside(a.shrink(e), q): continue
    for k in t.query_ball_point(q, 1.6):
        s = c[k, 0] / c[k, 1]; m = a.ZP(c[k, 0]); f1 = a.local(i)[0].query(xy[k])[0]
        others = [(ee["epoch"], round((ee["utc"] - e["utc"]) * 24, 1), round(float(tt.query(xy[k])[0]), 2)) for ee, tt, _, _ in L if tt is not None and ee["epoch"] != e["epoch"] and tt.query(xy[k])[0] < 0.3 and a.inside(ee["poly"], xy[k])]
        print("  %s %.3f d=(%+.2f,%+.2f) mag %.1f S/N %.0f first-run source at %.2f; also in other epochs (h, arcsec):" % (e["epoch"], e["utc"], *(xy[k] - q), m, s, f1), others[:4])
        if s >= 4 and abs(m - r["mag"]) < 0.75 and f1 > 0.3: cand.append((e, xy[k], c[k]))
print("\ngap in hours between the two pass-73 filters, objects with less than 2 h:")
close = []
for i, r in A.items():
    u = {f: [h["utc"] for h in r["hits"] + r["miss"] if h["epoch"] == f] for f in ("73F129", "73F106")}
    if all(u.values()):
        g = 24 * min(abs(x - y) for x in u["73F129"] for y in u["73F106"])
        if g < 2: close.append((i, round(g, 2), r["verdict"], r["matched"], round(r["expected"], 1)))
print(len(close), "objects;", {v: sum(c[2] == v for c in close) for v in ("seen again", "not confirmed", "not testable")}); [print("  ", c) for c in close if c[2] != "seen again"]
print("\nbright neighbours (this catalogue, or another epoch: a source brighter than the object by 3 mag or more within 2 arcsec) not counted:")
for i, r in A.items():
    if r["verdict"] == "seen again": continue
    LL = {e["file"]: (e, t, xy, c) for e, t, xy, c in a.local(i)[1]}; pr = []; n = 0; nb = 0
    for h in r["hits"] + r["miss"]:
        if h["fixed_there"]: continue
        e = LL[h["file"]][0]; q = place(r["p"], r["B"], e["utc"]); b = False
        for ee, tt, _, cc in LL.values():
            if tt is None or abs(ee["poly"].mean(0) - q).max() > 700: continue
            for k in tt.query_ball_point(q, 2.0): b |= bool(a.ZP(cc[k, 0]) < r["mag"] - 3)
        if b: nb += 1; continue
        pr.append(h["chance"]); n += "off" in h
    print("  ", i, "%.2f" % r["mag"], r["verdict"], "| all: %d of %.1f expected, p %.4f" % (r["matched"], r["expected"], r["p_few"]), "| without %d bright ones: %d of %.1f, p %.4f" % (nb, n, sum(pr), a.atmost(n, pr)))
