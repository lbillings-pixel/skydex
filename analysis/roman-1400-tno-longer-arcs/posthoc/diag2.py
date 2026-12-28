"""Post hoc: what lies at the places where a not-confirmed object should be. Verdicts are not changed. usage: diag2.py <code dir> <ref> <objects> <det> <plan> <cuts> <arcs.json> ids..."""
import sys, json, numpy as np
code, ref, objf, detf, planf, cutf, arcf, *ids = sys.argv[1:]
sys.argv = ["arcs.py", ref, objf, detf, planf, cutf, "1", "x", "x"]; sys.path.insert(0, code); import arcs as a, orbit as o
a.load(); A = {r["id"]: r for r in json.load(open(arcf))["objects"]}
for i in ids:
    r = A[i]; fst, L = a.local(i); p, cov, B = np.array(r["p"]), np.array(r["cov"]), np.array(r["B"]); print("\n", i, r["verdict"], "mag %.2f" % r["mag"], "matched", r["matched"], "of", r["covering"], "expected %.1f" % r["expected"])
    H = {h["file"]: h for h in r["hits"] + r["miss"]}
    for e, t, xy, c in L:
        if e["file"] not in H or e["filt"] == "F213": continue
        h = H[e["file"]]; u = [e["utc"]]; ob = a.R.roman(u); pr = o.path(p, B, u, ob, a.R)[0, 0]; ra, de = o.sky(pr, B); q = o.tan(np.array([ra]), np.array([de]), a.B0)[0]
        J = o.jac(p, B, u, ob, a.R)[0]; sg = np.sqrt(np.linalg.eigvalsh(J @ cov @ J.T)[-1])
        near = sorted((float(np.hypot(*(xy[k] - q))), float(a.ZP(c[k, 0])), float(c[k, 0] / c[k, 1])) for k in (t.query_ball_point(q, 1.5) if t is not None else []))[:3]
        d0 = fst.query(q)[0]; dl = min([(tt.query(q)[0], float(a.ZP(cc[tt.query(q)[1], 0]))) for ee, tt, _, cc in L if tt is not None and ee["epoch"] != e["epoch"] and a.inside(ee["poly"], q)] or [(9, 0)])
        print("  %s %.3f sigma %.2f ch %.2f %s" % (e["epoch"], e["utc"], sg, h["chance"], "HIT " if "off" in h else "miss"), "| in this catalogue (arcsec, mag, S/N):", " ".join("%.2f/%.1f/%.0f" % z for z in near) or "nothing in 1.5", "| nearest fixed: first run %.2f, later %.2f (mag %.1f)" % (d0, *dl))
