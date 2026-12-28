"""Step 1: add detections from the later Roman passes to the 25 objects, in time order, refitting after each exposure group.
usage: extend.py <ref dir> <objects.csv> <detections.csv> <first run's all.npz> <newcats_plan.json> <new cat dir> <old held-out cat dir> <first run's catalogue dir> <out.json>"""
import csv, json, sys
from pathlib import Path
import numpy as np, pyarrow.parquet as pq
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
ref, objf, detf, allf, planf, newd, oldd, catd, outf = sys.argv[1:]; R = o.Ref(ref); RA0, DE0 = 35.65, -4.85; B0 = o.basis(RA0, DE0); FLOOR = 0.009
ZP = lambda f: 31.4 - 2.5 * np.log10(f); mjd = lambda s: (np.datetime64(s[:23], "ms") - np.datetime64("1858-11-17T00:00:00", "ms")).astype(float) / 86400000.0
O = {r["id"]: r for r in csv.DictReader(open(objf))}; D = {}
for r in csv.DictReader(open(detf)): D.setdefault(r["id"], []).append(r)
plan = json.load(open(planf)); ids = sorted({i for v in plan.values() for i in v}); acc = [r for r in O.values() if r["group"] == "accepted" and not r["known"]]
col = {f: float(np.median([float(r["mag_" + f]) - float(r["mag_median"]) for r in acc if r["mag_" + f] and r["mag_median"]])) for f in ("F146", "F129", "F106")}
X = json.load(open(allf.replace(".npz", "_exp.json"))); old = {e["file"] for e in X}
# all.npz holds only sources WITHOUT a fixed counterpart: the reference stars and fixed sources come from the first run's full catalogues, with its alignment
near = np.array([o.tan(np.array([float(O[i]["ra_deg"])]), np.array([float(O[i]["dec_deg"])]), B0)[0] for i in ids]); px, pb, pe = [], [], []
for e in X:
    q = np.array(e["poly"]); c0 = o.tan(q[:, 0], q[:, 1], B0).mean(0)
    if np.hypot(*(near - c0).T).min() > 900: continue
    t = pq.read_table(Path(catd) / (e["file"] + ".parquet"), columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "psf_gof"]); v = [t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names]
    ok = np.isfinite(v[0] + v[1]); px.append(o.tan(v[0][ok], v[1][ok], B0) - np.array(e["off_mas"]) / 1000); pb.append(((v[2] > 20 * v[3]) & (abs(v[4]) < 3))[ok]); pe.append(np.full(ok.sum(), len(pe)))
px, pb = np.concatenate(px), np.concatenate(pb); ALL = cKDTree(px); print("first run: %d catalogues near the objects, %d sources, %d reference stars" % (len(pe), len(px), pb.sum()), flush=True)
BR = cKDTree(px[pb])
E = []
for n in sorted(plan):
    if n in old: continue
    f = Path(newd) / f"{n}.parquet"; f = f if f.exists() else Path(oldd) / f"{n}.parquet"; m = {k.decode(): v.decode() for k, v in pq.read_schema(f).metadata.items() if k.startswith(b"roman.meta")}; g = lambda k: m["roman.meta." + k]
    t = pq.read_table(f); c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in ("ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "psf_flux", "psf_flux_err", "psf_gof", "x_psf", "y_psf")}
    ok = np.isfinite(c["ra_psf"] + c["dec_psf"]) & (c["psf_flux"] > 0) & (c["psf_flux_err"] > 0); c = {k: v[ok] for k, v in c.items()}; xy = o.tan(c["ra_psf"], c["dec_psf"], B0); s = (c["psf_flux"] > 20 * c["psf_flux_err"]) & (abs(c["psf_gof"]) < 3); off = np.zeros(2)
    for _ in range(3):
        d, j = BR.query(xy[s] - off, distance_upper_bound=0.08); k = np.isfinite(d); off = off + np.median((xy[s] - off)[k] - BR.data[j[k]], 0) if k.sum() >= 8 else off
    scat = 1.4826 * np.median(abs((xy[s] - off)[k] - BR.data[j[k]])) if k.sum() >= 8 else np.nan
    P = np.array(g("wcsinfo.s_region").split()[2:], float).reshape(-1, 2)
    E.append(dict(file=n, epoch=g("observation.pass") + g("instrument.optical_element"), filt=g("instrument.optical_element"), utc=(mjd(g("exposure.start_time")) + mjd(g("exposure.end_time"))) / 2, off=off, nst=int(k.sum()), scat=scat, xy=xy - off, c=c, poly=o.tan(P[:, 0], P[:, 1], B0)))
print("exposures", len(E), "aligned", sum(e["nst"] >= 8 for e in E), "median |offset| mas", np.round(1000 * np.median([abs(e["off"]) for e in E if e["nst"] >= 8], 0), 1), "scatter", round(1000 * np.nanmedian([e["scat"] for e in E]), 1), flush=True)
E = [e for e in E if e["nst"] >= 8]; E.sort(key=lambda e: e["utc"])
def inside(P, p):
    x, y = P[:, 0], P[:, 1]; x2, y2 = np.roll(x, -1), np.roll(y, -1); s = (x2 - x) * (p[1] - y) - (y2 - y) * (p[0] - x); return (s > 0).all() or (s < 0).all()
def fixed(p, ep):
    if ALL.query(p)[0] < 0.3: return True
    return any(e["epoch"] != ep and inside(e["poly"], p) and np.hypot(*(e["xy"] - p).T).min() < 0.3 for e in E if np.hypot(*(e["poly"].mean(0) - p)) < 500)
def look(e, pred, rad, mag, dm): 
    d = np.hypot(*(e["xy"] - pred).T); k = np.where((d < rad) & (e["c"]["psf_flux"] >= 4 * e["c"]["psf_flux_err"]) & (abs(ZP(e["c"]["psf_flux"]) - mag) < dm))[0]; return [q for q in k if not fixed(e["xy"][q], e["epoch"])]
def run(i, cf, dm213):
    q = O[i]; det = sorted(D[i], key=lambda r: float(r["mjd_utc_mid"])); B = o.basis(float(q["ra_deg"]), float(q["dec_deg"]))
    t = [float(r["mjd_utc_mid"]) for r in det]; xy = list(o.tan(np.array([float(r["ra_deg"]) for r in det]), np.array([float(r["dec_deg"]) for r in det]), B)); s = [float(np.hypot(float(r["err_mas"]) / 1000, FLOOR)) for r in det]
    n0 = len(t); fa = [0, 0]; hits, miss = [], []; mm = float(q["mag_median"]); f146 = float(q["mag_F146"] or mm)
    fitnow = lambda: o.fit(t, xy, s, R.roman(t), B, R, r0=float(q["dist_best_au"])); f = fitnow(); chi0 = f[2]; groups = {}
    for e in E: groups.setdefault((e["epoch"], int(e["utc"] * 24 / 3)), []).append(e)
    for G in sorted(groups.values(), key=lambda g: g[0]["utc"]):
        new = []
        for e in G:
            u = [e["utc"]]; ob = R.roman(u); pr = o.path(f[0], B, u, ob, R)[0, 0]; ra, de = o.sky(pr, B); p0 = o.tan(np.array([ra]), np.array([de]), B0)[0]
            if not inside(e["poly"].mean(0) + (e["poly"] - e["poly"].mean(0)) * 0.985, p0): continue
            J = o.jac(f[0], B, u, ob, R)[0]; w = np.linalg.eigvalsh(J @ f[1] @ J.T)[-1]; mag = f146 - cf if e["filt"] == "F213" else mm + col[e["filt"]]; dm = dm213 if e["filt"] == "F213" else 0.75
            rad = float(np.clip(3 * np.sqrt(w + 0.03**2 + 0.015**2), 0.10, 1.5)); k = look(e, p0, rad, mag, dm)
            for a in np.arange(8) * np.pi / 4: fa[1] += 1; fa[0] += bool(look(e, p0 + 60 * np.array([np.cos(a), np.sin(a)]), rad, mag, dm))
            if len(k) == 1:
                k = k[0]; ra, de = o.sky(e["xy"][k], B0) ; z = o.sky(e["xy"][k], B0); er = float(np.hypot(e["c"]["ra_psf_err"][k], e["c"]["dec_psf_err"][k]) / np.sqrt(2)); er = float(np.sqrt(er**2 + FLOOR**2 + (e["scat"] / np.sqrt(e["nst"]))**2))
                new.append((e["utc"], o.tan(np.array([z[0]]), np.array([z[1]]), B)[0], er)); hits.append(dict(file=e["file"], epoch=e["epoch"], utc=e["utc"], ra=float(z[0]), dec=float(z[1]), err=er, mag=float(ZP(e["c"]["psf_flux"][k])), off=float(np.hypot(*(e["xy"][k] - p0))), rad=rad))
            else: miss.append(dict(file=e["file"], epoch=e["epoch"], n=len(k), rad=rad))
        for z in new: t.append(z[0]); xy.append(z[1]); s.append(z[2])
        if new: f = fitnow()
    return dict(id=i, B=B.tolist(), t=t, xy=np.array(xy).tolist(), s=s, n_old=n0, hits=hits, miss=miss, false=fa, p=f[0].tolist(), cov=f[1].tolist(), chi2=f[2], chi2_old=chi0, chi_each=f[3].tolist(), mag=mm, mag146=f146)
one = [run(i, 0.0, 1.2) for i in ids]; dc = [r["mag146"] - h["mag"] for r in one for h in r["hits"] if h["epoch"].endswith("F213")]; cf = float(np.median(dc)); print("F213: %d matches in the first pass, median F146-F213 = %.2f, scatter %.2f" % (len(dc), cf, 1.4826 * np.median(abs(np.array(dc) - cf))), flush=True)
out = [run(i, cf, 0.75) for i in ids]; fa = np.sum([r["false"] for r in out], 0); print("false places: %d of %d exposures (%.2f per cent; limit 1)" % (fa[0], fa[1], 100 * fa[0] / fa[1]))
for r in out: print(r["id"], r["mag"], "old", r["n_old"], "new", len(r["hits"]), "missed", len(r["miss"]), "arc %.2f d" % np.ptp(r["t"]), "chi2 %.0f -> %.0f for %d" % (r["chi2_old"], r["chi2"], 2 * len(r["t"])), "dist %.2f +- %.2f" % (1 / r["p"][2], np.sqrt(r["cov"][2][2]) / r["p"][2] ** 2), "worst %.1f sigma" % np.sqrt(max(r["chi_each"])), sorted({h["epoch"] for h in r["hits"]}))
json.dump(dict(colour_F146_F213=cf, colours=col, false=fa.tolist(), objects=out), open(outf, "w"))
