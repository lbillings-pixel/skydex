"""The linking rules of docs/prereg.md. Stages, in this order; each writes a file and refuses to run before the one it depends on is committed.
  null25  <id> <n>      shifted searches in 2025 (own path never read): best scores and peaks
  plant25 <id> <truth>  planted objects in 2025
  open25  <id>          own path in 2025: the 10 best peaks, each refitted
  null24  <id>          the shifted searches carried into 2024
  plant24 <id> <truth>  planted objects carried into 2024
  judge24 <id> <dm>     rule 7 as amended (A7) on the planted objects of plant24
  open24  <id>          own path in 2024 and the verdict
  limits  <M> <ids...>  T24 from the shifted searches of all those objects together (M = number of objects the limit covers)
  null25_a17, null24_a17  <id>   A17: the eight new shifts of a target, same steps as null25 and null24
For the targets there are two limits (A17): "shifts15", all shifts as registered, and "A17", no shift below 40 arcsec; the verdict follows A17. A link that starts from a 2025 peak below the target's own T25 is only "possible" (A19).
usage: link.py <data dir> <out dir (in the repository)> <stage> <id> [...]"""
import json, subprocess, sys, time
from pathlib import Path
import numpy as np, torch
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o, search
D, OUT, stage, oid = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]; arg = sys.argv[5:]; OUT.mkdir(parents=True, exist_ok=True)
Rf = o.Ref(D / "ref"); q = next(z for z in json.load(open(D / "step1.json"))["objects"] if z["id"] == oid); p0, C0i = np.array(q["p"]), np.linalg.inv(np.array(q["cov"])); CTL = oid in ("R1400-S084", "R1400-K004")
WAYS = ("registered", "changed") if CTL else ("shifts15", "A17")  # A4: the 2025 minimum is dropped for the targets; the controls must pass with it and without it. A17: two limits for the targets, no 2025 minimum in either
def floor25(way, T): return T if way == "registered" else -9.
def name(st, i=oid): return OUT / f"{i}_{st}.json"
def committed(f):
    r = subprocess.run(["git", "-C", str(OUT), "status", "--porcelain", "--", str(f)], capture_output=True, text=True); assert f.exists() and r.returncode == 0 and not r.stdout.strip(), f"{f.name} must exist and be committed first"
def season(y, red):
    P = json.load(open(D / f"plan{y}.json")); X = {(r["md5"], r["hdu"]): dict(r, file=str(D / f"red{y}" / f"{r['md5']}_{r['hdu']}.npz")) for v in P.values() for r in v}
    return search.Season(q, P[oid], D / red, Rf, extra=list(X.values()), store=D / "maps" / f"{oid}_{y}.npy" if red == f"red{y}" else None)
def save(st, d): name(st).write_text(json.dumps(d, indent=0) + "\n", newline="\n"); print("wrote", name(st).name)
def shifts(n):
    v = np.linspace(15, 300, n // 2); return np.concatenate([v, -v])
def shifts_a17():
    """A17: the middles of the registered gaps 8|9, 18|19, 28|29 and 38|39 (counted from 0), both signs; they replace the eight shifts below 40 arcsec"""
    v = shifts(90)[:45]; m = (v[[8, 18, 28, 38]] + v[[9, 19, 29, 39]]) / 2; return np.concatenate([m, -m])
def searches(i, way):
    """2025 minimum and shifted searches that count for one object under one way"""
    N = json.load(open(name("null24", i))); r = N["res"]
    if not CTL:
        assert len(r) == 90 and np.allclose([x["shift"] for x in r], shifts(90)), i
        if way == "A17": n = json.load(open(name("null24_a17", i)))["res"]; assert len(n) == 8 and np.allclose([x["shift"] for x in n], shifts_a17()), i; r = [x for x in r if abs(x["shift"]) >= 40] + n; assert len(r) == 90, i
    return floor25(way, N["T25"]), r
def detail(S, u, sh):
    """score, nights, bands, score without the best night, amplitude (1 = expected flux at the nominal colour)"""
    U = torch.as_tensor(np.array(u, float)[None], device="cuda", dtype=torch.float32); sc, per = S.score(U, sh, full=True); z, b = [per[i, :, 0].cpu().numpy() for i in (0, 1)]; k = b > 0; w = np.sqrt(b[k]); z = z[k]; n = np.array(S.nights)[k]; best = np.argmax(z * w); m = np.arange(len(z)) != best; bands = {}
    for f in "gri":
        a = S.a; S.a = np.where([r["filt"] == f for r in S.Z], a, 0); _, pf = S.score(U, sh, full=True); S.a = a; zf, bf = [pf[i, :, 0].cpu().numpy() for i in (0, 1)]; bands[f] = [float((zf * np.sqrt(bf)).sum()), float(bf.sum())]  # sum and information: seasons add
    return dict(score=float(sc[0]), nights=int(k.sum()), positive=int((z > 0).sum()), without_best=float((z * w)[m].sum() / np.sqrt((w[m] ** 2).sum())), amp=float((z * w).sum() / (w**2).sum()), info=float((w**2).sum()), bands=bands, night=[[int(a), round(float(c), 2)] for a, c in zip(n, z)])
def look25(S, U, sh, npk=10):
    pk = S.peaks(U, S.score(U, sh), n=npk); return pk
def carry(S, u, sh):
    ub, p, C, sc = S.refine(u, sh); d = p - p0; return dict(u=np.array(ub).tolist(), p=p.tolist(), C=C.tolist(), score=sc, roman=float(np.sqrt(d @ C0i @ d)), d25=detail(S, ub, sh))
FAIL = dict(score=-9., nights=0, positive=0, without_best=-9., amp=0., info=0., bands={f: [0., 0.] for f in "gri"}, night=[], u=None, tried=0)
def look24(S, c, sh):
    S.refocus(c["p"], c["C"]); U = S.grid()
    if not len(U): return dict(FAIL)  # no bound orbit in the refitted region: the peak fails
    pk = S.peaks(U, S.score(U, sh), n=1); d = detail(S, pk[0][1], sh); d.update(u=pk[0][1], tried=len(U), region=np.round(3 * S.amp, 2).tolist()); return d
def best25(S, pk, sh):
    """score of the best peak after refinement, as the test in open24 uses it (the 3 highest grid peaks are refined)"""
    return max([S.refine(u, sh)[3] for v, u in pk[:3]], default=-9.)
def seasons2(st):
    committed(name("null25")); committed(name("open25")); a = season(2025, "red2025" if st != "plant" else arg[1]); a.load(); b = season(2024, "red2024" if st != "plant" else arg[2]); b.load(); return a, b
def apart(S, u, v):
    """largest distance (arcsec) between two orbits' paths over the exposures of this season"""
    P = np.einsum("nt,jtp->njp", S.feats(np.array([u, v], float)), S.pc) * .263; return float(np.hypot(*(P[0] - P[1]).T).max())
def distinct(S, U, sh, n=10, sep=2.0):
    """A6: the n best peaks that are still separate (more than sep arcsec apart in at least one exposure) after the refit; of equal ones the highest score is kept"""
    out = []
    for v, u in look25(S, U, sh, 40):
        c = carry(S, u, sh); same = [i for i, k in enumerate(out) if apart(S, k["u"], c["u"]) <= sep]
        if same: out[same[0]] = max(out[same[0]], c, key=lambda k: k["score"])
        elif len(out) < n: out.append(c)
        if len(out) == n: break
    return out
def both(S5, S4, U5, sh):
    """each separate peak carried into 2024"""
    out = []
    for c in distinct(S5, U5, sh):
        a = c["d25"]; dead = a["nights"] < 5 or a["positive"] < .7 * a["nights"] or c["roman"] > 3.0  # rule 2 or 6 has failed already: 2024 cannot change that
        out.append(dict(c, d24=dict(FAIL, skipped=True) if dead else look24(S4, c, sh)))
    return out
def resumed(st, items, f):
    """one result per item, kept on disk as it comes, so that a stopped run goes on where it was"""
    p = D / f"part_{oid}_{st}.jsonl"; got = [json.loads(x) for x in p.read_text().splitlines()] if p.exists() else []; h = open(p, "a", newline="\n")
    for x in items[len(got):]: r = f(x); got.append(r); h.write(json.dumps(r) + "\n"); h.flush()
    h.close(); return json.loads(json.dumps(got))
def passed(pks, T25, T24): return [i for i, c in enumerate(pks) if all(rules(c, c["d24"], T25, T24).values())]
def path24(S, c): S.refocus(c["p"], c["C"]); return np.einsum("nt,jtp->njp", S.feats(np.array([c["d24"]["u"]], float)), S.pc)[0] * .263
def keep(S, pks, w):
    """A7: of the passing peaks w, the one that is kept (None if ambiguous or if none passes): all on one 2024 path (2 arcsec) and a lead of 9 in the sum of squared scores"""
    if len(w) < 2: return w[0] if w else None
    P = [path24(S, pks[i]) for i in w]; j = np.array([pks[i]["score"] ** 2 + pks[i]["d24"]["score"] ** 2 for i in w]); k = np.argsort(-j)
    one = all(np.hypot(*(a - b).T).max() <= 2.0 for a in P for b in P); return int(w[k[0]]) if one and j[k[0]] - j[k[1]] >= 9 else None
def final24(S, c): S.refocus(c["p"], c["C"]); return S.p + S.M[:, S.act] @ np.array(c["d24"]["u"], float)  # the orbit after both seasons
def upper95(n):
    """95 per cent upper limit on a Poisson mean when n are seen"""
    from scipy.stats import chi2; return float(chi2.ppf(.95, 2 * (n + 1)) / 2)
def rules(c, d, T25, T24):
    T24 = np.inf if T24 is None else T24  # limit not met: rules 1 and 4 can't be passed, so there is no link
    a, b = c["d25"], d; A = (a["amp"] * a["info"] + b["amp"] * b["info"]) / (a["info"] + b["info"]); combo = {f: (a["bands"][f][0] + b["bands"][f][0]) / np.sqrt(max(a["bands"][f][1] + b["bands"][f][1], 1e-9)) for f in "gri"}
    r = dict(r1=c["score"] >= T25 and b["score"] >= T24, r2=min(a["nights"], b["nights"]) >= 5 and a["positive"] >= .7 * a["nights"] and b["positive"] >= .7 * b["nights"], r3=sum(v > 1.5 for v in combo.values()) >= 2, r4=b["without_best"] > .7 * T24, r5=.4 * 10**-.2 <= A <= 2.5 * 10**.2, r6=c["roman"] <= 3.0)
    return {k: bool(v) for k, v in r.items()}
if __name__ == "__main__":
    t0 = time.time()
    if stage == "null25":
        S = season(2025, "red2025"); S.load(); U = S.grid(); n = int(arg[0]); res = []
        for v in shifts(n): sh = (S.across * v).tolist(); res.append(dict(shift=float(v), sh=sh, peaks=look25(S, U, sh)))
        for r in res: r["best"] = best25(S, r["peaks"], r["sh"])
        b = np.array([r["best"] for r in res]); T = float(np.quantile(b, .9)); save("null25", dict(id=oid, orbits=len(U), nights=len(S.nights), expect=S.expect, T25=T, best=np.round(b, 3).tolist(), res=res, npeak=10)); print(oid, "orbits", len(U), "expected", round(S.expect, 1), "null best median %.2f, 90%% %.2f, max %.2f" % (np.median(b), T, b.max()), "%.0fs" % (time.time() - t0))
    elif stage == "null25_a17":  # no score is printed (A17: none is read before all searches of all targets are finished)
        assert not CTL or "test" in arg; committed(name("null25")); N = json.load(open(name("null25"))); S = season(2025, "red2025"); S.load(); U = S.grid(); z = N["res"][0]; assert len(U) == N["orbits"] and np.allclose(S.across * z["shift"], z["sh"], atol=1e-6); res = []
        for v in shifts_a17(): sh = (S.across * v).tolist(); pk = look25(S, U, sh); res.append(dict(shift=float(v), sh=sh, peaks=pk, best=best25(S, pk, sh)))
        save(stage, dict(id=oid, orbits=len(U), nights=len(S.nights), expect=S.expect, T25=N["T25"], res=res, npeak=10)); print(oid, "new shifted searches in 2025", len(res), "%.0fs" % (time.time() - t0))
    elif stage == "plant25":
        N = json.load(open(name("null25"))); tr = json.load(open(arg[0])); S = season(2025, arg[1]); S.load(); U = S.grid(); Mi = np.linalg.inv(S.M); res = []
        for z in tr:
            sh = np.array(z["across"]) * z["shift"]; pk = look25(S, U, sh); ut = (Mi @ (np.array(z["p"]) - S.p))[S.act]; st = float(S.score(torch.as_tensor(ut[None], device="cuda", dtype=torch.float32), sh)[0]); hit = None
            for i, (v, u) in enumerate(pk):
                P = np.einsum("nt,jtp->njp", S.feats(np.array([u, ut])), S.pc) * .263
                if np.hypot(*(P[0] - P[1]).T).max() < 1.0: hit = i; break
            res.append(dict(k=z["k"], shift=z["shift"], dm=z["dm"], truth=st, rank=hit, score=S.refine(pk[hit][1], sh)[3] if hit is not None else None, sh=sh.tolist(), peaks=pk))
        save("plant25_dm%s" % tr[0]["dm"], dict(id=oid, res=res)); print(oid, "dm", tr[0]["dm"], "planted", len(res), "score at the true path: median %.1f" % np.median([r["truth"] for r in res]), "| among the 10 best", sum(r["rank"] is not None for r in res), "| best", sum(r["rank"] == 0 for r in res), "| and above T25", sum(r["rank"] is not None and r["score"] >= N["T25"] for r in res), "%.0fs" % (time.time() - t0))
    elif stage == "open25":
        committed(name("null25")); N = json.load(open(name("null25"))); S = season(2025, "red2025"); S.load(); U = S.grid(); res = distinct(S, U, (0., 0.)); save("open25", dict(id=oid, T25=N["T25"], peaks=res)); print(oid, "T25 %.2f" % N["T25"], "peaks", [round(r["score"], 2) for r in res])
    elif stage in ("null24", "null24_a17"):  # no score is printed (A17)
        f = name(stage.replace("24", "25")); committed(f); N = json.load(open(f)); A, B = seasons2("null"); U = A.grid(); res = resumed(stage, N["res"], lambda r: dict(shift=r["shift"], peaks=both(A, B, U, r["sh"]))); save(stage, dict(id=oid, T25=N["T25"], res=res)); print(oid, stage, "shifted searches", len(res), "%.0fs" % (time.time() - t0))
    elif stage == "limits":
        M = int(arg[0]); ids = arg[1:]; L = {}; assert oid in ids and all((i in ("R1400-S084", "R1400-K004")) == CTL for i in ids)
        if not CTL: miss = [name(s, i).name for i in ids for s in ("null24", "null24_a17") if not name(s, i).exists()]; assert len(set(ids)) == len(ids) == 17 and not miss, f"A17: no target's shifted scores are read before all 1,530 registered and 136 new searches of the 17 are finished; missing: {miss}"
        for way in WAYS:
            X = [searches(i, way) for i in ids]; n = sum(len(R) for _, R in X); out = []
            for T in np.arange(5.5, 12, .1):
                k = sum(bool(passed(r["peaks"], t, T)) for t, R in X for r in R); out.append((round(float(T), 2), k, M * upper95(k) / n))
                if out[-1][2] <= 0.05: break
            ok = out[-1][2] <= 0.05; L[way] = dict(scan=out, T24=out[-1][0] if ok else None, false_upper95=out[-1][2]); print(way, "searches", n, "T24", out[-1], "met" if ok else "NOT MET")
        save("limits", dict(ids=ids, objects=M, searches=n, ways=L))
    elif stage == "plant24":
        L = json.load(open(name("limits", arg[3]))); P = json.load(open(arg[0])); A, B = seasons2("plant"); U = A.grid(); res = []
        T25 = json.load(open(name("null25")))["T25"]
        for r in P["res"]:
            pks = both(A, B, U, r["sh"]); hit = None if r["rank"] is None else next((i for i, c in enumerate(pks) if apart(A, c["u"], A.refine(r["peaks"][r["rank"]][1], r["sh"])[0]) <= 2.0), None)
            w = {y: passed(pks, floor25(y, T25), L["ways"][y]["T24"]) for y in WAYS}; res.append(dict(k=r["k"], dm=r["dm"], rank=hit, passed=w, linked={y: len(v) == 1 and v[0] == hit for y, v in w.items()}, wrong={y: [i for i in v if i != hit] for y, v in w.items()}, peaks=pks))
        save("plant24_dm%s" % P["res"][0]["dm"], dict(id=oid, T24={y: L["ways"][y]["T24"] for y in WAYS}, res=res)); print(oid, "planted", len(res), {y: ("linked", sum(r["linked"][y] for r in res), "wrong peak passes", sum(bool(r["wrong"][y]) for r in res)) for y in WAYS}, "%.0fs" % (time.time() - t0))
    elif stage == "judge24":
        f = name("plant24_dm%s" % arg[0]); R = json.load(open(f)); A, B = season(2025, "red2025"), season(2024, "red2024"); tr = {z["k"]: np.array(z["p"], float) for z in json.load(open(D / f"tr25_{oid[-4:]}_{arg[0]}.json"))}
        for r in R["res"]:
            r["kept"] = {y: keep(B, r["peaks"], v) for y, v in r["passed"].items()}; r["off"] = {}
            for y, i in r["kept"].items():  # largest distance (arcsec) of the linked orbit from the planted one, 2025 and 2024
                if i is not None: pf = final24(B, r["peaks"][i]); r["off"][y] = [float(np.hypot(*(o.path(pf, S.B, S.ut, S.ob, S.R)[0] - o.path(tr[r["k"]], S.B, S.ut, S.ob, S.R)[0]).T).max()) for S in (A, B)]
        save("judge24_dm%s" % arg[0], dict(id=oid, T24=R["T24"], res=[{k: r[k] for k in ("k", "dm", "rank", "passed", "kept", "off")} for r in R["res"]]))
        for y in WAYS:
            v = [max(r["off"][y]) for r in R["res"] if y in r["off"]]; print(oid, "dm", arg[0], y, "planted", len(R["res"]), "linked with the planted orbit (2 arcsec in every exposure)", sum(x <= 2 for x in v), "with another orbit", sum(x > 2 for x in v), "largest distance", round(max(v, default=0), 2), "ambiguous", sum(bool(r["passed"][y]) and r["kept"][y] is None for r in R["res"]), "| linked from a peak that was not the planted one in 2025", sum(r["kept"][y] is not None and r["kept"][y] != r["rank"] for r in R["res"]))
    elif stage == "open24":
        committed(name("limits", arg[0])); L = json.load(open(name("limits", arg[0]))); assert oid in L["ids"] and set(L["ways"]) == set(WAYS) and (not CTL or all(L["ways"][y]["T24"] for y in WAYS)); T25 = json.load(open(name("null25")))["T25"]; A, B = seasons2("open"); O = json.load(open(name("open25"))); pks = []
        for c in O["peaks"]: pks.append(dict(c, d24=look24(B, c, (0., 0.))))
        T4 = {y: L["ways"][y]["T24"] for y in WAYS}; w = {y: passed(pks, floor25(y, T25), T4[y]) for y in WAYS}; kp = {y: keep(B, pks, x) for y, x in w.items()}; v = {y: "limit not met" if T4[y] is None else "linked" if kp[y] is not None else "ambiguous" if x else "not linked" for y, x in w.items()}; every = all(x == "linked" for x in v.values()) and len(set(kp.values())) == 1
        differs = len({(v[y], kp[y]) for y in WAYS}) > 1; more = {}
        if not CTL:  # A17: the verdict follows the new limit; whether the registered one gives another result is written down. A19: a kept link whose 2025 score is below the target's own T25 is only "possible"
            before = v; v = {y: "possible" if x == "linked" and pks[kp[y]]["score"] < T25 else x for y, x in before.items()}; every = v["A17"] == "linked"; more = dict(verdict_before_a19=before, differs_before_a19=differs); differs = len({(v[y], kp[y]) for y in WAYS}) > 1; more["differs"] = differs
        save("open24", dict(id=oid, T25=T25, T24=T4, verdict=v, **more, accepted=every, passed=w, kept=kp, rules={y: [rules(c, c["d24"], floor25(y, T25), T4[y]) for c in pks] for y in WAYS}, peaks=pks)); print(oid, v, "ACCEPTED" if every else "NOT ACCEPTED", "| the two limits give", "DIFFERENT results" if differs else "the same result", w, [(round(c["score"], 1), round(c["d24"]["score"], 1)) for c in pks])
