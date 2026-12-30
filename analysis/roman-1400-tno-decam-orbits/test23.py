"""The 2023 test of the joint orbits, as fixed in note A21 of docs/prereg.md. Stages, in this order; "own" refuses to run before the shifted searches (and, if made, the planted ones) are committed.
  shifts <id>              the 90 shifted searches of A17 in 2023; the own path is never read       -> <id>_shift23.json
  plant  <id> <truth> <reduced dir>  planted objects of the link's own brightness on shifted paths  -> <id>_plant23.json
  own    <id>              the own path in 2023 and the outcome                                     -> <id>_test23.json
  trial  <id> <2024|2025>  the same code on a season that is already open: the own score must repeat the one of final.py; nothing is written
Detectors: the object's own ones and those sky detectors that its own path or one of the 90 shifted paths crosses (geometry only). With the own ones alone the shifted paths would lose up to 75 per cent of
their exposures at the detector edges and the chance level would come out too low. All other sky detectors serve as templates.
usage: test23.py <data dir> <results dir> <stage> <id> [...]"""
import json, subprocess, sys, time
from pathlib import Path
import numpy as np
D, OUT, stage, oid = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]; arg = sys.argv[5:]; assert stage in ("shifts", "plant", "own", "trial")
sys.argv = ["link.py", str(D), str(OUT), "test23", oid]; sys.path.insert(0, str(Path(__file__).parent)); import link, orbit as o, search
link.committed(link.name("final")); F = json.load(open(link.name("final"))); q = next(z for z in json.load(open(D / "step23.json"))["objects"] if z["id"] == oid); assert q["p"] == F["p"] and q["cov"] == F["C"] and np.allclose(q["B"], F["B"], atol=0)
HX, HY = 4094 * .263 / 2, 2046 * .263 / 2  # half a detector, arcsec, in RA and Dec
v = link.shifts(90); SH = np.concatenate([v[abs(v) >= 40], link.shifts_a17()]); assert len(SH) == 90 and abs(SH).min() > 40
def crossed(rows, across):
    """which detectors the own path or a shifted one can touch (10 arcsec margin)"""
    B, p = np.array(q["B"]), np.array(q["p"]); t = np.array([r["utc"] for r in rows]); ut, i = np.unique(t, return_inverse=True); X = o.path(p, B, ut, link.Rf.ctio(ut), link.Rf)[0][i]; a, d = np.array([r["ra0"] for r in rows]), np.array([r["de0"] for r in rows]); k = np.zeros(len(rows), bool)
    for s in [0., *SH]: ra, de = o.sky(X + s * across, B); k |= (abs(ra - a) * np.cos(np.radians(d)) * 3600 < HX + 10) & (abs(de - d) * 3600 < HY + 10)
    return k
def season23(red, store=True):
    A = json.load(open(D / "plan2023_sky.json"))[oid]; own = [r for r in A if r["own"]]; have = lambda r: (D / red / f"{r['md5']}_{r['hdu']}.npz").exists()
    t = np.unique([r["utc"] for r in own]); ob = link.Rf.ctio(t); M, amp = search.grid.modes(np.array(q["p"]), np.array(q["cov"]), np.array(q["B"]), t, ob, link.Rf)
    W = o.path(np.array(q["p"]) + np.random.default_rng(5).normal(size=(500, 6)) @ M.T, np.array(q["B"]), t, ob, link.Rf)[:, len(t) // 2]; ac = np.linalg.eigh(np.cov(W.T))[1][:, 0]; k = crossed(A, ac)
    rows = [r for r, c in zip(A, k) if c or r["own"]]; print(oid, "detectors listed", len(A), "own", len(own), "searched", len(rows), "| reduced", sum(map(have, A)), "of them own", sum(map(have, own)))
    return search.Season(q, rows, D / red, link.Rf, extra=[dict(r, file=str(D / red / f"{r['md5']}_{r['hdu']}.npz")) for r in A], store=D / "maps" / f"{oid}_2023.npy" if store else None)
def look(S, U, sh):
    """the best score inside the 3-sigma region, as look24 of link.py takes it"""
    u = S.peaks(U, S.score(U, sh), n=1)[0][1]; return dict(link.detail(S, u, sh), u=u)
def ratio():
    """flux of the link in 2025 and 2024 together against the expected one (as amp24.py)"""
    link.committed(link.name("open24")); Z = json.load(open(link.name("open24"))); c = Z["peaks"][Z["kept"]["A17"]]; a, b = c["d25"], c["d24"]; return (a["amp"] * a["info"] + b["amp"] * b["info"]) / (a["info"] + b["info"])
def shifted(S, U): return [dict(shift=float(s), sh=(S.across * s).tolist(), **{k: d[k] for k in ("score", "nights", "positive", "amp", "info")}) for s in SH for d in [look(S, U, (S.across * s).tolist())]]
def tell(r):
    b = np.array([x["score"] for x in r]); print(oid, "shifted searches", len(b), "best score median %.2f, 90%% %.2f, highest %.2f" % (np.median(b), np.quantile(b, .9), b.max()), "| under 5 nights", int((b <= -9).sum()), "| nights", min(x["nights"] for x in r), "to", max(x["nights"] for x in r), "| expected score on these paths, median %.1f" % (ratio() * np.median([np.sqrt(x["info"]) for x in r])))
t0 = time.time()
if stage == "trial":
    y = int(arg[0]); assert y in (2024, 2025); S = link.season(y, f"red{y}"); S.refocus(F["p"], F["C"]); S.load(); U = S.grid(); d = look(S, U, (0., 0.)); f = F[f"s{y}"]; print(oid, y, "tried orbits", len(U), "region", np.round(3 * S.amp, 2).tolist(), "own score %.2f, final.py %.2f; nights %d and %d; amplitude %.2f and %.2f; expected %.1f" % (d["score"], f["score"], d["nights"], f["nights"], d["amp"], f["amp"], ratio() * np.sqrt(d["info"]))); tell(shifted(S, U))
elif stage == "shifts":
    S = season23("red2023"); S.load(); U = S.grid(); r = shifted(S, U); link.save("shift23", dict(id=oid, orbits=len(U), region=np.round(3 * S.amp, 2).tolist(), across=S.across.tolist(), detectors=len(S.Z), with_template=int(S.ok.sum()), res=r)); tell(r)
elif stage == "plant":
    tr = json.load(open(arg[0])); N = json.load(open(link.name("shift23"))); top = max(x["score"] for x in N["res"]); S = season23(arg[1], store=False); S.load(); U = S.grid(); r = []
    for z in tr: d = look(S, U, (np.array(z["across"]) * z["shift"]).tolist()); r.append(dict(k=z["k"], shift=z["shift"], dm=z["dm"], expected=float(10 ** (-.4 * z["dm"]) * np.sqrt(d["info"])), **{k: d[k] for k in ("score", "nights", "positive", "amp")}))
    link.save("plant23", dict(id=oid, highest_shifted=top, res=r)); s = np.array([x["score"] for x in r]); e = np.array([x["expected"] for x in r]); print(oid, "planted", len(r), "score median %.2f (expected %.2f), lowest %.2f" % (np.median(s), np.median(e), s.min()), "| above all shifted ones (%.2f) and 4.0:" % top, int((s > max(top, 4 - 1e-9)).sum()), "| more than 3 below the expected score:", int((s < e - 3).sum()))
elif stage == "own":
    link.committed(link.name("shift23")); assert not link.name("test23").exists(), "opened already: no second try"; N = json.load(open(link.name("shift23"))); assert len(N["res"]) == 90 and np.allclose([x["shift"] for x in N["res"]], SH)
    if link.name("plant23").exists(): link.committed(link.name("plant23"))
    S = season23("red2023"); S.load(); U = S.grid(); assert len(U) == N["orbits"]; d = look(S, U, (0., 0.)); g = ratio(); e = float(g * np.sqrt(d["info"])); top = max(x["score"] for x in N["res"]); seen = d["score"] > top and d["score"] >= 4.0; out = "seen again in 2023" if seen else "contradicted by 2023" if d["score"] < e - 3 else "undecided"
    link.save("test23", dict(id=oid, outcome=out, own=d, expected=e, flux_ratio=g, highest_shifted=top, shifted_at_or_above_own=sum(x["score"] >= d["score"] for x in N["res"]))); print(oid, out.upper(), "| own score %.2f, expected %.2f (flux ratio %.2f), highest of 90 shifted %.2f | nights %d, positive %d | amplitude %.2f | without the best night %.2f" % (d["score"], e, g, top, d["nights"], d["positive"], d["amp"], d["without_best"]))
print("%.0fs" % (time.time() - t0))
