"""Ranges of the joint orbits (note A23 of docs/prereg.md): every night left out once, and the errors of the planted objects put on the target's orbit.
  nights  <id>   fits with one night left out -> <id>_nights.json (graphics card)
  read           the ten accepted targets: planted errors, the three ranges, the range on the page and the class -> ranges.json
usage: ranges.py <data dir> <results dir> nights <id> | read"""
import json, sys, time
from pathlib import Path
import numpy as np
D, OUT, stage = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]; assert stage in ("nights", "read"); EL = ("a", "e", "i", "q"); acc = sorted(f.name[:10] for f in OUT.glob("*_open24.json") if json.load(open(f))["accepted"] and f.name[6:10] not in ("S084", "K004")); oid = sys.argv[4] if stage == "nights" else acc[0]; assert oid in acc and len(acc) == 10
sys.argv = ["link.py", str(D), str(OUT), "ranges", oid]; sys.path.insert(0, str(Path(__file__).parent)); import link, orbit as o, grid
def el(p, B): return [float(x[0]) for x in o.elements(np.array(p), np.array(B))]
if stage == "nights":
    t0 = time.time(); link.committed(link.name("open24")); link.committed(link.name("final")); Z = json.load(open(link.name("open24"))); F = json.load(open(link.name("final"))); c = Z["peaks"][Z["kept"]["A17"]]; pj = np.array(F["p"])
    def on(S, u): P = np.einsum("nt,jtp->njp", S.feats(np.array([u], float)), S.pc)[0]; sh = next(m.shape for m in S.S if m is not None); S.ok = S.ok & (P[:, 0] > 2) & (P[:, 0] < sh[1] - 3) & (P[:, 1] > 2) & (P[:, 1] < sh[0] - 3); return S  # as in final.py
    def start(S): return (np.linalg.inv(S.M) @ (pj - S.p))[S.act]
    def without(S, n): a = S.a.copy(); S.a = np.where(S.night == n, 0., a); return a
    A, B = link.season(2025, "red2025"), link.season(2024, "red2024"); on(A, c["u"]).load(); res = []; f25 = {}
    for n in [None, *A.nights]: a = without(A, n); u, p, C, s = A.refine(c["u"]); A.a = a; f25[n] = (p, C, s)
    A.free()  # one season on the card at a time
    B.refocus(c["p"], c["C"]); on(B, c["d24"]["u"]).load()
    X25 = o.path(pj, A.B, A.ut, A.ob, A.R)[0]; X24 = o.path(pj, B.B, B.ut, B.ob, B.R)[0]
    def second(p, C, n, season):
        B.refocus(p, C); a = without(B, n if season == 2024 else None); u, pf, Cf, s = B.refine(start(B)); B.a = a; m = [float(np.hypot(*(o.path(pf, S.B, S.ut, S.ob, S.R)[0] - X).T).max()) for S, X in ((A, X25), (B, X24))]; res.append(dict(season=season, night=n, p=np.array(pf).tolist(), elements=dict(zip(EL, el(pf, A.B))), score24=s, moved=m))
    second(*f25[None][:2], None, None)
    for n in A.nights: second(*f25[n][:2], int(n), 2025)
    for n in B.nights: second(*f25[None][:2], int(n), 2024)
    link.save("nights", dict(id=oid, joint=dict(zip(EL, el(pj, A.B))), all_nights=res[0], res=res[1:])); print(oid, "fits", len(res) - 1, "all nights again: moved %.2f and %.2f arcsec from the joint orbit" % tuple(res[0]["moved"]), "%.0fs" % (time.time() - t0))
else:
    Q = {z["id"]: z for z in json.load(open(D / "step1.json"))["objects"]}; RES = {"2:3": 1.5, "3:5": 5 / 3, "4:7": 1.75, "1:2": 2., "2:5": 2.5, "1:3": 3.}; AN = 30.07; out = []
    for i in acc:
        for s in ("nights", "final"): link.committed(link.name(s, i))
        F = json.load(open(link.name("final", i))); N = json.load(open(link.name("nights", i))); B = np.array(Q[i]["B"]); pj, Cj = np.array(F["p"]), np.array(F["C"]); T = {}
        for y in (2025, 2024): ut = np.unique([r["utc"] for r in json.load(open(D / f"plan{y}.json"))[i] if (D / f"red{y}" / f"{r['md5']}_{r['hdu']}.npz").exists()]); T[y] = (ut, link.Rf.ctio(ut))
        dp, found = [], 0
        for dm in ("0.0", "0.5"):
            tr = {z["k"]: np.array(z["p"], float) for z in json.load(open(D / f"tr25_{i[-4:]}_{dm}.json"))}
            for r in json.load(open(link.name(f"plant24_dm{dm}", i)))["res"]:
                if r["rank"] is None: continue
                c = r["peaks"][r["rank"]]; found += 1
                if c["d24"].get("u") is None: continue
                p, C = np.array(c["p"]), np.array(c["C"]); M, amp = grid.modes(p, C, B, *T[2024], link.Rf); act = [j for j in range(6) if 3 * amp[j] > .05] or [0]; f = p + M[:, act] @ np.array(c["d24"]["u"])
                if max(np.hypot(*(o.path(f, B, *T[y], link.Rf)[0] - o.path(tr[r["k"]], B, *T[y], link.Rf)[0]).T).max() for y in T) <= 2: dp.append(f - tr[r["k"]])
        P = pj + np.array(dp).reshape(-1, 6); ok = o.energy(P, B, link.Rf) < 0 if len(P) else np.zeros(0, bool); E = np.array(o.elements(P[ok], B)).T if ok.any() else np.zeros((0, 4)); X = np.random.default_rng(3).multivariate_normal(pj, Cj, 20000); X = X[o.energy(X, B, link.Rf) < 0]; G = np.array(o.elements(X, B)).T
        L = np.array([[r["elements"][k] for k in EL] for r in N["res"]]); r = dict(id=i, joint=N["joint"], nights_left_out=len(L), moved_over_2_arcsec=sum(max(z["moved"]) > 2 for z in N["res"]), planted_right=len(dp), planted_unbound=int((~ok).sum()), ranges={})
        for n, k in enumerate(EL):
            z = dict(fit95=[float(v) for v in np.quantile(G[:, n], (.025, .975))], nights=[float(L[:, n].min()), float(L[:, n].max())], planted=None if not len(E) else [float(v) for v in ((E[:, n].min(), E[:, n].max()) if len(E) < 40 else np.quantile(E[:, n], (.025, .975)))]); v = [x for x in z.values() if x] + [[N["joint"][k]] * 2]; z["page"] = [min(x[0] for x in v), max(x[1] for x in v)]; r["ranges"][k] = z
        (a0, a1), (e0, e1), (q0, q1) = (r["ranges"][k]["page"] for k in "aeq"); r["cls"] = None
        if e0 > .24: r["cls"] = "scattering or detached, not told apart"
        elif e1 < .24 and q0 > 30.1: r["cls"] = "inner belt" if a1 < 39.4 else "main classical belt" if a0 > 39.4 and a1 < 47.8 else "outer belt" if a0 > 47.8 else None
        r["possible_resonances"] = [k for k, v in RES.items() if a0 <= AN * v ** (2 / 3) <= a1]; out.append(r)
        print(i, "|", " ".join("%s %.3f [%.3f, %.3f]" % (k, N["joint"][k], *r["ranges"][k]["page"]) for k in EL), "|", r["cls"], "| resonances in range", r["possible_resonances"], "| nights left out", len(L), "moved", r["moved_over_2_arcsec"], "| planted right", len(dp), "of", found, "unbound", r["planted_unbound"]); print("     a: fit 95% [{:.3f}, {:.3f}]".format(*r["ranges"]["a"]["fit95"]), "nights [{:.3f}, {:.3f}]".format(*r["ranges"]["a"]["nights"]), "planted", r["ranges"]["a"]["planted"])
    (OUT / "ranges.json").write_text(json.dumps(out, indent=0) + "\n", newline="\n")
