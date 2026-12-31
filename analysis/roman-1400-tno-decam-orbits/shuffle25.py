"""The second check of the chance level: the 2025 nights in shuffled order (note A22 of docs/prereg.md).
On night n every tried orbit keeps the nominal path of that night, but its distance from it is the one it has on another night. The rest (images, grid, 10 best separate peaks, refit, 2024 in true order, all rules) is link.py's.
  run  <id>    20 shuffled searches of one target through both seasons -> <id>_shuffle25.json; restartable; no score is printed
  read         all 17 together: counts of A22 -> shuffle25.json
usage: shuffle25.py <data dir> <results dir> run <id> | read"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
D, OUT, stage = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]; oid = sys.argv[4] if stage == "run" else "R1400-D014"; assert stage in ("run", "read")
sys.argv = ["link.py", str(D), str(OUT), "shuffle", oid]; sys.path.insert(0, str(Path(__file__).parent)); import link, orbit as o
NS, SEED = 20, 20261230
ids = json.load(open(link.name("limits", "R1400-D014")))["ids"]
def orders(i, n):
    """20 random orders of the n nights of target i; no night keeps its own place, no order twice"""
    rng = np.random.default_rng([SEED, ids.index(i)]); out = []
    while len(out) < NS:
        k = rng.permutation(n)
        if (k != np.arange(n)).all() and k.tolist() not in out: out.append(k.tolist())
    return out
def shuffled(S, k, rad=4.2, deg=3):
    """setpoly of search.py with the distances from the nominal path taken from the night k[n]"""
    n = len(S.act); mon = [c for d in range(deg + 1) for c in itertools.combinations_with_replacement(range(n), d)]; rng = np.random.default_rng(5); v = rng.normal(size=(500, n)); v *= rad * rng.random((500, 1)) ** (1 / n) / np.linalg.norm(v, axis=1)[:, None]
    P = o.path(np.r_[S.p[None], S.p + v @ S.M[:, S.act].T], S.B, S.ut, S.ob, S.R); nom, dist = P[0], P[1:] - P[0]; ng = np.array([int(t - 0.2) for t in S.ut]); mid = {m: np.where(ng == m)[0][len(np.where(ng == m)[0]) // 2] for m in S.nights}; src = {S.nights[a]: mid[S.nights[b]] for a, b in enumerate(k)}
    W = np.stack([nom[t] + dist[:, src.get(ng[t], t)] for t in S.ui], 1); S.mon = mon; X = S.feats(v); Q = np.concatenate([S.to_pix(r, W[:, j]) for j, r in enumerate(S.Z)], 1); c = np.linalg.lstsq(X[:350], Q[:350], rcond=None)[0]; e = abs(X[350:] @ c - Q[350:]).max(); S.pc = c.reshape(len(c), -1, 2).transpose(1, 0, 2); S.polyerr = e * .263
    if S.polyerr >= 0.06 and deg < 5: return shuffled(S, k, rad, deg + 1)
    assert S.polyerr < 0.06, S.polyerr
if stage == "run":
    t0 = time.time(); link.committed(OUT.parent / "docs" / "prereg.md"); link.committed(Path(__file__)); link.committed(link.name("limits", "R1400-D014")); A, B = link.seasons2("shuffle"); U = A.grid(); N = json.load(open(link.name("null25"))); assert len(U) == N["orbits"] and len(A.nights) == N["nights"]; true = A.pc.copy()
    def one(k):
        shuffled(A, k); assert A.pc.shape != true.shape or not np.allclose(A.pc, true); pk = link.look25(A, U, (0., 0.)); return dict(order=k, best=link.best25(A, pk, (0., 0.)), peaks=link.both(A, B, U, (0., 0.)))
    res = link.resumed("shuffle25", orders(oid, len(A.nights)), one); assert [r["order"] for r in res] == orders(oid, len(A.nights)); link.save("shuffle25", dict(id=oid, T25=N["T25"], res=res)); print(oid, "shuffled searches", len(res), "%.0fs" % (time.time() - t0))
else:
    from scipy.stats import fisher_exact
    L = json.load(open(link.name("limits", "R1400-D014"))); out, n25, m25, tot = [], 0, 0, {w: dict(kept=0, kept_a19=0, on_object=0, false=0, false_a19=0, ambiguous=0) for w in link.WAYS}
    for i in ids: link.committed(link.name("shuffle25", i))
    for i in ids:
        R = json.load(open(link.name("shuffle25", i))); N = json.load(open(link.name("null25", i))); b = np.array([r["best"] for r in R["res"]]); T = N["T25"]; r = dict(id=i, T25=T, reach_T25=int((b >= T).sum()), median=float(np.median(b)), highest=float(b.max()), T25_shuffled=float(np.quantile(b, .9)), shifted_median=float(np.median(N["best"])), shifted_highest=float(max(N["best"])), kept=[])
        n25 += r["reach_T25"]; m25 += int((np.array([x["best"] for x in N["res"]]) >= T).sum()); V = json.load(open(link.name("open24", i))); S = None
        for w in link.WAYS:
            for j, x in enumerate(R["res"]):
                ok = link.passed(x["peaks"], link.floor25(w, T), L["ways"][w]["T24"])
                if not ok: continue
                if S is None:  # geometry of 2024 only when it is needed
                    link.oid = i; link.q = next(z for z in json.load(open(D / "step1.json"))["objects"] if z["id"] == i); link.p0, link.C0i = np.array(link.q["p"]), np.linalg.inv(np.array(link.q["cov"])); S = link.season(2024, "red2024")
                kp = link.keep(S, x["peaks"], ok)
                if kp is None: tot[w]["ambiguous"] += 1; r["kept"].append(dict(way=w, order=j, ambiguous=ok)); continue
                c = x["peaks"][kp]; pf = link.final24(S, c); far = None
                if link.name("final", i).exists(): F = json.load(open(link.name("final", i))); far = float(np.hypot(*(o.path(pf, S.B, S.ut, S.ob, S.R)[0] - o.path(np.array(F["p"]), S.B, S.ut, S.ob, S.R)[0]).T).max())
                a19 = c["score"] >= T; own = far is not None and far <= 2.0; tot[w]["kept"] += 1; tot[w]["kept_a19"] += a19; tot[w]["on_object"] += own; tot[w]["false"] += not own; tot[w]["false_a19"] += (not own) and a19
                r["kept"].append(dict(way=w, order=j, s25=c["score"], s24=c["d24"]["score"], a19=bool(a19), from_accepted_orbit_2024=far, on_object=bool(own)))
        out.append(r); print(i, "T25 %.2f reached by %d of 20 | best 2025 score median %.2f (shifted %.2f), highest %.2f (%.2f), 90%% level %.2f" % (T, r["reach_T25"], r["median"], r["shifted_median"], r["highest"], r["shifted_highest"], r["T25_shuffled"]), "| kept links", r["kept"], "| accepted" if V["accepted"] else "")
    n = 20 * len(ids); m = 90 * len(ids); p = float(fisher_exact([[n25, n - n25], [m25, m - m25]], alternative="greater")[1]); lim = {w: {k: 23 * link.upper95(tot[w][k]) / (m + n) for k in ("false", "false_a19")} for w in link.WAYS}
    (OUT / "shuffle25.json").write_text(json.dumps(dict(searches=n, reach_T25=n25, shifted_searches=m, shifted_reach_T25=m25, p_one_sided=p, agree=p >= .01, totals=tot, false_links_over_23_upper95=lim, targets=out), indent=0) + "\n", newline="\n")
    print("2025:", n25, "of", n, "reach T25; shifted", m25, "of", m, "| p %.3g" % p, "AGREE" if p >= .01 else "DO NOT AGREE", "| both seasons", tot, "| false links over 23 objects, 95 per cent limit with the shifted searches", lim)
