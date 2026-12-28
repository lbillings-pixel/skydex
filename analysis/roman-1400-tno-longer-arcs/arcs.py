"""Follow each object into the later passes: in time order, refit after each exposure group; the same for eight paths shifted by 60 arcsec; then the verdicts.
usage: arcs.py <ref dir> <objects.csv> <detections.csv> <plan.json> <cuts.pkl> <processes> <out.json> <sel names, comma separated> [noshift]"""
import csv, json, pickle, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import beta, binom
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
ref, objf, detf, planf, cutf, NP, outf, who = sys.argv[1:9]; SHIFT = [] if "noshift" in sys.argv else list(range(8))
RA0, DE0 = 35.65, -4.85; B0 = o.basis(RA0, DE0); FLOOR = 0.009; ZP = lambda f: 31.4 - 2.5 * np.log10(f); FAINT = 2.5 * np.log10(1 / 0.75); BIN = lambda m: "<25" if m < 25 else "25-26" if m < 26 else ">=26"
RING = 60 * np.c_[np.cos(np.arange(8) * np.pi / 4), np.sin(np.arange(8) * np.pi / 4)]
def load():
    global R, O, D, C, IDX, col, LN
    R = o.Ref(ref); O = {r["id"]: r for r in csv.DictReader(open(objf))}; D = {}
    for r in csv.DictReader(open(detf)): D.setdefault(r["id"], []).append(r)
    C = pickle.load(open(cutf, "rb")); IDX = {i: k for k, i in enumerate(C["ids"])}; LN = {}
    acc = [r for r in O.values() if r["group"] == "accepted" and not r["known"]]; col = {f: float(np.median([float(r["mag_" + f]) - float(r["mag_median"]) for r in acc if r["mag_" + f] and r["mag_median"]])) for f in ("F146", "F129", "F106")}
def inside(P, p):
    x, y = P[:, 0], P[:, 1]; x2, y2 = np.roll(x, -1), np.roll(y, -1); s = (x2 - x) * (p[1] - y) - (y2 - y) * (p[0] - x); return (s > 0).all() or (s < 0).all()
def shrink(e): return e["poly"].mean(0) + (e["poly"] - e["poly"].mean(0)) * 0.985
def local(i):
    if i not in LN:
        k = IDX[i]; LN.clear(); LN[i] = (cKDTree(C["first"][k]), sorted(((C["E"][j], cKDTree(xy) if len(xy) else None, xy, c) for j, xy, c in C["later"][k]), key=lambda z: z[0]["utc"]))
    return LN[i]
def fixed(p, ep, i):
    a, L = local(i)
    return a.query(p)[0] < 0.3 or any(t is not None and e["epoch"] != ep and t.query(p)[0] < 0.3 and inside(e["poly"], p) for e, t, _, _ in L)
def look(z, pred, rad, mag, dm, i):
    e, t, xy, c = z; k = [q for q in (t.query_ball_point(pred, rad) if t is not None else []) if np.hypot(*(xy[q] - pred)) < rad and c[q, 0] >= 4 * c[q, 1] and abs(ZP(c[q, 0]) - mag) < dm]; return [q for q in k if not fixed(xy[q], e["epoch"], i)]
def chance(e, mag, dm):
    """share of fixed point-like sources with the object's flux times 0.75 that this catalogue shows under the object's cuts; 0 if fewer than 10 are known"""
    v = C["complete"].get(e["file"], np.empty((0, 3)))
    for w in (0.25, 0.5, 0.75):
        k = abs(v[:, 0] - mag - FAINT) < w
        if k.sum() >= 30: break
    return float(((v[k, 2] >= 4) & (abs(v[k, 1] - mag) < dm)).mean()) if k.sum() >= 10 else 0.0
def run(job):
    i, cf, dm213, sh = job; q = O[i]; det = sorted(D[i], key=lambda r: float(r["mjd_utc_mid"])); B = o.basis(float(q["ra_deg"]), float(q["dec_deg"])); L = local(i)[1]; dx = np.zeros(2) if sh is None else RING[sh]
    t = [float(r["mjd_utc_mid"]) for r in det]; xy = list(o.tan(np.array([float(r["ra_deg"]) for r in det]), np.array([float(r["dec_deg"]) for r in det]), B) + dx); s = [float(np.hypot(float(r["err_mas"]) / 1000, FLOOR)) for r in det]; tag = [r["exposure"][8:11] for r in det]
    n0 = len(t); fa = [0, 0]; hits, miss = [], []; skip = 0; mm = float(q["mag_median"]); f146 = float(q["mag_F146"] or mm); fitnow = lambda: o.fit(t, xy, s, R.roman(t), B, R, r0=float(q["dist_best_au"])); f = fitnow(); chi0, d0, g0 = f[2], 1 / f[0][2], float(np.sqrt(f[1][2][2]) / f[0][2] ** 2); groups = {}
    for z in L: groups.setdefault((z[0]["epoch"], int(z[0]["utc"] * 24 / 3)), []).append(z)
    for key in sorted(groups, key=lambda k: groups[k][0][0]["utc"]):
        new = []
        for z in groups[key]:
            e = z[0]; u = [e["utc"]]; ob = R.roman(u); pr = o.path(f[0], B, u, ob, R)[0, 0]; ra, de = o.sky(pr, B); p0 = o.tan(np.array([ra]), np.array([de]), B0)[0]; S = shrink(e)
            if not inside(S, p0): continue
            J = o.jac(f[0], B, u, ob, R)[0]; w = np.linalg.eigvalsh(J @ f[1] @ J.T)[-1]; F2 = e["filt"] == "F213"; mag = f146 - cf if F2 else mm + col[e["filt"]]; dm = dm213 if F2 else 0.75
            rad = float(np.clip(3 * np.sqrt(w + 0.03**2 + 0.015**2), 0.10, 1.5)); k = look(z, p0, rad, mag, dm, i); on = bool(fixed(p0, e["epoch"], i)); skip += on
            if sh is None:
                for a in RING:
                    if inside(S, p0 + a) and not fixed(p0 + a, e["epoch"], i): fa[1] += 1; fa[0] += len(look(z, p0 + a, rad, mag, dm, i)) == 1
            r = dict(file=e["file"], epoch=e["epoch"], group=f"{key[0]}_{key[1]}", utc=e["utc"], fixed_there=on, rad=rad)
            if sh is None: r["chance"] = chance(e, mag, dm)
            if len(k) == 1:
                k = k[0]; ra, de = o.sky(z[2][k], B0); c = z[3][k]; er = float(np.sqrt((np.hypot(c[2], c[3]) / np.sqrt(2)) ** 2 + FLOOR**2 + (e["scat"] / np.sqrt(e["nst"])) ** 2)); new.append((e["utc"], o.tan(np.array([ra]), np.array([de]), B)[0], er, e["epoch"][:2]))
                hits.append({**r, "ra": float(ra), "dec": float(de), "err": er, "mag": float(ZP(c[0])), "snr": float(c[0] / c[1]), "off": float(np.hypot(*(z[2][k] - p0)))})
            else: miss.append({**r, "n": len(k)})
        for z in new: t.append(z[0]); xy.append(z[1]); s.append(z[2]); tag.append("0" + z[3])
        if new: f = fitnow()
    N = sum(not h["fixed_there"] for h in hits); M = sum(not h["fixed_there"] for h in miss); G = len({h["group"] for h in hits if not h["fixed_there"]}); r = dict(id=i, shift=sh, matched=N, covering=N + M, groups=G, skipped=skip, bin=BIN(mm), mag=mm, dist_first=d0, sig_first=g0)
    if sh is not None: return r
    sun = lambda p: float(np.linalg.norm(o.state(p, B)[0][0] - R.f["sun"](o.T0))); hel = sun(f[0]) - 1 / f[0][2]; g, sg = f[0][2], float(np.sqrt(f[1][2][2])); lo = {}
    for ps in sorted(set(tag)):
        k = [j for j in range(len(t)) if tag[j] != ps]
        if len(k) < 4: continue
        a = o.fit([t[j] for j in k], [xy[j] for j in k], [s[j] for j in k], R.roman([t[j] for j in k]), B, R, r0=1 / g); lo[ps] = [sun(a[0]), float(np.sqrt(a[1][2][2]) / a[0][2] ** 2), float(np.ptp([t[j] for j in k]))]
    r.update(B=B.tolist(), t=t, xy=np.array(xy).tolist(), s=s, tag=tag, n_old=n0, hits=hits, miss=miss, false=fa, p=f[0].tolist(), cov=f[1].tolist(), chi2=f[2], chi2_old=chi0, chi_each=f[3].tolist(), mag146=f146, dist=sun(f[0]), dist95=[1 / (g + 1.96 * sg) + hel, 1 / (g - 1.96 * sg) + hel], sig=sg / g**2, leave_one_pass_out=lo, arc=float(np.ptp(t)), arc_first=float(np.ptp(t[:n0]))); return r
def atmost(k, p):
    """chance of k or fewer successes in independent trials with chances p"""
    d = np.array([1.0])
    for q in p: d = np.convolve(d, [1 - q, q])
    return float(d[:k + 1].sum())
if __name__ == "__main__":
    t0 = time.time(); P = json.load(open(planf)); ids = sorted({i for k in who.split(",") for i in P["sel"][k]}); load()
    with Pool(int(NP), initializer=load) as pool:
        one = pool.map(run, [(i, 0.0, 1.2, None) for i in ids], chunksize=2); dc = [r["mag146"] - h["mag"] for r in one for h in r["hits"] if h["epoch"].endswith("F213")]; cf = float(np.median(dc)); print("F213: %d matches in the first pass, median F146-F213 = %.3f, scatter %.2f" % (len(dc), cf, 1.4826 * np.median(abs(np.array(dc) - cf))), flush=True)
        out = pool.map(run, [(i, cf, 0.75, None) for i in ids], chunksize=2); sh = pool.map(run, [(i, cf, 0.75, k) for i in ids for k in SHIFT], chunksize=8)
    B = {}
    for b in ("<25", "25-26", ">=26"):
        n, N = np.sum([r["false"] for r in out if r["bin"] == b] or [[0, 0]], 0); B[b] = dict(false=int(n), places=int(N), rate=float(n / max(N, 1)), upper95=float(beta.ppf(0.95, n + 1, N - n)) if N else 1.0)
    def verdict(r):
        u = B[r["bin"]]["upper95"]; r["p_false"] = float(binom.sf(r["matched"] - 1, r["covering"], u)) if r["matched"] else 1.0; r["seen"] = bool(r["groups"] >= 2 and r["p_false"] < 1e-4 and u < 0.03)
    for r in out + sh: verdict(r)
    for b in B: S = [r for r in sh if r["bin"] == b]; B[b].update(shifted_paths=len(S), shifted_seen=sum(r["seen"] for r in S))
    for r in out:
        p = [h["chance"] for h in r["hits"] + r["miss"] if not h["fixed_there"]]; r["expected"] = float(sum(p)); r["p_few"] = atmost(r["matched"], p); r["verdict"] = "seen again" if r["seen"] else "not confirmed" if r["expected"] >= 3 and r["p_few"] < 0.01 else "not testable"
    json.dump(dict(colour_F146_F213=cf, colours=col, bins=B, objects=out, shifted=sh), open(outf, "w")); print("bins", json.dumps(B)); print("%.0f s" % (time.time() - t0))
    for r in out: print(r["id"], "%.2f" % r["mag"], "old", r["n_old"], "matched", r["matched"], "of", r["covering"], "expected %.1f" % r["expected"], "groups", r["groups"], r["verdict"], "p %.0e" % r["p_false"], "arc %.2f d" % r["arc"], "chi2 %.0f for %d" % (r["chi2"], 2 * len(r["t"])), "dist %.2f+-%.2f -> %.2f+-%.2f" % (r["dist_first"], r["sig_first"], r["dist"], r["sig"]), "worst %.1f" % np.sqrt(max(r["chi_each"])))
