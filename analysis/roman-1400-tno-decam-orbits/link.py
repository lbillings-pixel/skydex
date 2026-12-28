"""The linking rules of docs/prereg.md. Stages, in this order; each writes a file and refuses to run before the one it depends on is committed.
  null25  <id> <n>      shifted searches in 2025 (own path never read): best scores and peaks
  plant25 <id> <truth>  planted objects in 2025
  open25  <id>          own path in 2025: the 10 best peaks, each refitted
  null24  <id>          the shifted searches carried into 2024
  plant24 <id> <truth>  planted objects carried into 2024
  open24  <id>          own path in 2024 and the verdict
usage: link.py <data dir> <out dir (in the repository)> <stage> <id> [...]"""
import json, subprocess, sys, time
from pathlib import Path
import numpy as np, torch
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o, search
D, OUT, stage, oid = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]; arg = sys.argv[5:]; OUT.mkdir(parents=True, exist_ok=True)
Rf = o.Ref(D / "ref"); q = next(z for z in json.load(open(D / "step1.json"))["objects"] if z["id"] == oid); p0, C0i = np.array(q["p"]), np.linalg.inv(np.array(q["cov"])); CTL = oid in ("R1400-S084", "R1400-K004")
def name(st, i=oid): return OUT / f"{i}_{st}.json"
def committed(f):
    r = subprocess.run(["git", "-C", str(OUT), "status", "--porcelain", "--", str(f)], capture_output=True, text=True); assert f.exists() and r.returncode == 0 and not r.stdout.strip(), f"{f.name} must exist and be committed first"
def season(y, red): return search.Season(q, json.load(open(D / f"plan{y}.json"))[oid], D / red, Rf)
def save(st, d): name(st).write_text(json.dumps(d, indent=0) + "\n", newline="\n"); print("wrote", name(st).name)
def shifts(n):
    v = np.linspace(15, 300, n // 2); return np.concatenate([v, -v])
def detail(S, u, sh):
    """score, nights, bands, score without the best night, amplitude (1 = expected flux at the nominal colour)"""
    U = torch.as_tensor(np.array(u, float)[None], device="cuda", dtype=torch.float32); sc, per = S.score(U, sh, full=True); z, b = [per[:, i, 0].cpu().numpy() for i in (0, 1)]; k = b > 0; w = np.sqrt(b[k]); z = z[k]; n = np.array(S.nights)[k]; best = np.argmax(z * w); m = np.arange(len(z)) != best; bands = {}
    for f in "gri":
        a = S.a; S.a = np.where([r["filt"] == f for r in S.Z], a, 0); _, pf = S.score(U, sh, full=True); S.a = a; zf, bf = [pf[:, i, 0].cpu().numpy() for i in (0, 1)]; bands[f] = float((zf * np.sqrt(bf)).sum() / np.sqrt(max(bf.sum(), 1e-9)))
    return dict(score=float(sc[0]), nights=int(k.sum()), positive=int((z > 0).sum()), without_best=float((z * w)[m].sum() / np.sqrt((w[m] ** 2).sum())), amp=float((z * w).sum() / (w**2).sum()), info=float((w**2).sum()), bands=bands, night=[[int(a), round(float(c), 2)] for a, c in zip(n, z)])
def look25(S, U, sh, npk=10):
    pk = S.peaks(U, S.score(U, sh), n=npk); return pk
def carry(S, u, sh):
    ub, p, C, sc = S.refine(u, sh); d = p - p0; return dict(u=np.array(ub).tolist(), p=p.tolist(), C=C.tolist(), score=sc, roman=float(np.sqrt(d @ C0i @ d)), d25=detail(S, ub, sh))
def look24(S, c, sh):
    S.refocus(c["p"], c["C"]); U = S.grid(); pk = S.peaks(U, S.score(U, sh), n=1); d = detail(S, pk[0][1], sh); d.update(u=pk[0][1], tried=len(U), region=np.round(3 * S.amp, 2).tolist()); return d
def rules(c, d, T25, T24):
    a, b = c["d25"], d; A = (a["amp"] * a["info"] + b["amp"] * b["info"]) / (a["info"] + b["info"]); combo = {f: (a["bands"][f] + b["bands"][f]) / np.sqrt(2) for f in "gri"}
    r = dict(r1=c["score"] >= T25 and b["score"] >= T24, r2=min(a["nights"], b["nights"]) >= 5 and a["positive"] >= .7 * a["nights"] and b["positive"] >= .7 * b["nights"], r3=sum(v > 1.5 for v in combo.values()) >= 2, r4=b["without_best"] > .7 * T24, r5=.4 * 10**-.2 <= A <= 2.5 * 10**.2, r6=c["roman"] <= 3.5)
    return {k: bool(v) for k, v in r.items()}
if __name__ == "__main__":
    t0 = time.time()
    if stage == "null25":
        S = season(2025, "red2025"); S.load(); U = S.grid(); n = int(arg[0]); res = []
        for v in shifts(n): sh = (S.across * v).tolist(); res.append(dict(shift=float(v), sh=sh, peaks=look25(S, U, sh)))
        b = np.array([r["peaks"][0][0] if r["peaks"] else -9 for r in res]); T = float(np.quantile(b, .9)); save("null25", dict(id=oid, orbits=len(U), nights=len(S.nights), expect=S.expect, T25=T, best=np.round(b, 3).tolist(), res=res, npeak=10)); print(oid, "orbits", len(U), "expected", round(S.expect, 1), "null best median %.2f, 90%% %.2f, max %.2f" % (np.median(b), T, b.max()), "%.0fs" % (time.time() - t0))
    elif stage == "plant25":
        N = json.load(open(name("null25"))); tr = json.load(open(arg[0])); S = season(2025, arg[1]); S.load(); U = S.grid(); Mi = np.linalg.inv(S.M); res = []
        for z in tr:
            sh = np.array(z["across"]) * z["shift"]; pk = look25(S, U, sh); ut = (Mi @ (np.array(z["p"]) - S.p))[S.act]; st = float(S.score(torch.as_tensor(ut[None], device="cuda", dtype=torch.float32), sh)[0]); hit = None
            for i, (v, u) in enumerate(pk):
                P = np.einsum("nt,jtp->njp", S.feats(np.array([u, ut])), S.pc) * .263
                if np.hypot(*(P[0] - P[1]).T).max() < 1.0: hit = i; break
            res.append(dict(k=z["k"], shift=z["shift"], dm=z["dm"], truth=st, rank=hit, score=pk[hit][0] if hit is not None else None, sh=sh.tolist(), peaks=pk))
        save("plant25_dm%s" % tr[0]["dm"], dict(id=oid, res=res)); print(oid, "dm", tr[0]["dm"], "planted", len(res), "score at the true path: median %.1f" % np.median([r["truth"] for r in res]), "| among the 10 best", sum(r["rank"] is not None for r in res), "| best", sum(r["rank"] == 0 for r in res), "| and above T25", sum(r["rank"] is not None and r["score"] >= N["T25"] for r in res), "%.0fs" % (time.time() - t0))
    elif stage == "open25":
        committed(name("null25")); N = json.load(open(name("null25"))); S = season(2025, "red2025"); S.load(); U = S.grid(); pk = look25(S, U, (0., 0.)); res = [carry(S, u, (0., 0.)) for v, u in pk]; save("open25", dict(id=oid, T25=N["T25"], peaks=res)); print(oid, "T25 %.2f" % N["T25"], "peaks", [round(r["score"], 2) for r in res])
