"""Prepare what the matching needs: align every later exposure on the first run's stars, cut out the sources near each object's path, and measure
how completely each later catalogue shows fixed point-like sources known from other epochs in the same filter.
usage: cut.py <plan.json> <first run's catalogue dir> <first run's all_exp.json> <out.pkl> <processes> <objects: all | sel names, comma separated> <later catalogue dir> [another ...]
Only the exposures planned for the chosen objects are opened."""
import functools, json, pickle, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pyarrow.parquet as pq
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
planf, catd, expf, outf, NP, who = sys.argv[1:7]; dirs = [Path(d) for d in sys.argv[7:]]; RA0, DE0 = 35.65, -4.85; B0 = o.basis(RA0, DE0); TUBE = 75.0
LISTED = {"072f106", "073f129", "073f106", "063f146", "075f213", "076f213"}  # the passes named in the plan
EP = ["61F087", "61F146", "62F087", "62F146", "72F129", "72F106"]; mjd = lambda s: (np.datetime64(s[:23], "ms") - np.datetime64("1858-11-17T00:00:00", "ms")).astype(float) / 86400000.0
P = json.load(open(planf)); ids = sorted({i for k, v in P["sel"].items() if who == "all" or k in who.split(",") for i in v}); X = json.load(open(expf))
line = [o.tan(np.array(P["path"][i][0]), np.array(P["path"][i][1]), B0) for i in ids]; seg = []
for k, q in enumerate(line):  # path points every 5 arcsec or less
    n = max(2, int(np.hypot(*np.diff(q, axis=0).T).sum() / 5) + 2); u = np.linspace(0, len(q) - 1, n); seg.append(np.c_[np.interp(u, range(len(q)), q[:, 0]), np.interp(u, range(len(q)), q[:, 1]), np.full(n, k)])
seg = np.concatenate(seg); T = cKDTree(seg[:, :2])
def near(xy):
    """(object, source) pairs within TUBE of the object's path; paths of different objects may overlap"""
    if not len(xy): return np.empty((0, 2), int)
    c = xy.mean(0); rad = np.hypot(*(xy - c).T).max() + TUBE; s = T.query_ball_point(c, rad); r = []
    for k in np.unique(seg[s, 2]).astype(int) if s else []:
        d = cKDTree(seg[seg[:, 2] == k][:, :2]).query(xy, distance_upper_bound=TUBE)[0]; j = np.where(np.isfinite(d))[0]; r.append(np.c_[np.full(len(j), k), j])
    return np.concatenate(r) if r else np.empty((0, 2), int)
def grow(P, f): m = P.mean(0); return m + f * (P - m)
def inside(P, p):
    x, y = P[:, 0], P[:, 1]; x2, y2 = np.roll(x, -1), np.roll(y, -1); s = (x2 - x) * (p[..., 1:2] - y) - (y2 - y) * (p[..., 0:1] - x); return (s > 0).all(-1) | (s < 0).all(-1)
def first(e):
    t = pq.read_table(Path(catd) / (e["file"] + ".parquet"), columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "psf_gof"]); v = [t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names]
    ok = np.isfinite(v[0] + v[1]); xy = o.tan(v[0][ok], v[1][ok], B0) - np.array(e["off_mas"]) / 1000; b = ((v[2] > 20 * v[3]) & (abs(v[4]) < 3))[ok]; r = near(xy); return xy[b], r[:, 0], xy[r[:, 1]]
def where(n): return next(d / f"{n}.parquet" for d in dirs if (d / f"{n}.parquet").exists())
COL = ("ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "psf_flux", "psf_flux_err", "psf_gof")
def later(n):
    f = where(n); m = {k.decode(): v.decode() for k, v in pq.read_schema(f).metadata.items() if k.startswith(b"roman.meta")}; g = lambda k: m["roman.meta." + k]; t = pq.read_table(f, columns=list(COL)); c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in COL}
    ok = np.isfinite(c["ra_psf"] + c["dec_psf"]) & (c["psf_flux"] > 0) & (c["psf_flux_err"] > 0); c = {k: v[ok] for k, v in c.items()}; xy = o.tan(c["ra_psf"], c["dec_psf"], B0); s = (c["psf_flux"] > 20 * c["psf_flux_err"]) & (abs(c["psf_gof"]) < 3)
    q = np.array(g("wcsinfo.s_region").split()[2:], float).reshape(-1, 2); return dict(file=n, epoch=g("observation.pass") + g("instrument.optical_element"), filt=g("instrument.optical_element"), utc=(mjd(g("exposure.start_time")) + mjd(g("exposure.end_time"))) / 2, poly=o.tan(q[:, 0], q[:, 1], B0)), c, xy, s
@functools.lru_cache(maxsize=48)
def faint(n, off, dirn):
    f = Path(dirn) / f"{n}.parquet"; t = pq.read_table(f, columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "is_extended"]); v = [t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names]
    ok = np.isfinite(v[0] + v[1]) & (v[2] > 0) & (v[3] > 0); return o.tan(v[0][ok], v[1][ok], B0) - np.array(off), v[2][ok], v[3][ok], v[4][ok]
def complete(job):
    """fixed point-like sources of other epochs in the same filter (2 or more exposures, nothing else within 0.4 arcsec): mean magnitude, magnitude in this exposure (nan if absent), its S/N"""
    e, others = job; xy, fl, er, _ = faint(e["file"], tuple(e["off"]), str(where(e["file"]).parent)); Q = [faint(n, tuple(f), d) for n, f, d in others]
    if not Q: return e["file"], np.empty((0, 3), np.float32)
    a = np.concatenate([q[0] for q in Q]); b = np.concatenate([q[1] for q in Q]); x = np.concatenate([q[3] for q in Q]); w = np.concatenate([np.full(len(q[1]), k) for k, q in enumerate(Q)]); k = inside(grow(np.array(e["poly"]), 0.985), a); a, b, x, w = a[k], b[k], x[k], w[k]
    if len(a) < 2: return e["file"], np.empty((0, 3), np.float32)
    t = cKDTree(a); out = []; n1 = t.query_ball_point(a, 0.1); n4 = t.query_ball_point(a, 0.4, return_length=True); d, j = cKDTree(xy).query(a, distance_upper_bound=0.1)
    for i, m in enumerate(n1):
        if min(m) != i or len(m) != n4[i] or len(set(w[m])) < 2 or x[m].mean() >= 0.5: continue
        hit = np.isfinite(d[i]); out.append((31.4 - 2.5 * np.log10(b[m].mean()), 31.4 - 2.5 * np.log10(fl[j[i]]) if hit else np.nan, fl[j[i]] / er[j[i]] if hit else 0))
    return e["file"], np.array(out, np.float32).reshape(-1, 3)
if __name__ == "__main__":
    t0 = time.time(); say = lambda *a: print("%5.0f s" % (time.time() - t0), *a, flush=True); names = sorted(n for n, v in P["want"].items() if set(v) & set(ids) and n[8:11] + n[-4:] in LISTED); miss = [n for n in names if not any((d / f"{n}.parquet").exists() for d in dirs)]
    say(len(ids), "objects,", len(names), "later catalogues planned,", len(miss), "not here"); names = [n for n in names if n not in set(miss)]
    with Pool(int(NP)) as pool:
        br, ko, kx = [], [], []
        for b, k, xy in pool.imap_unordered(first, X, chunksize=20): br.append(b); ko.append(k); kx.append(xy)
        br, ko, kx = np.concatenate(br), np.concatenate(ko), np.concatenate(kx); BR = cKDTree(br); s = np.argsort(ko, kind="stable"); ko, kx = ko[s], kx[s]; cut = np.searchsorted(ko, np.arange(len(ids) + 1)); say("first run:", len(X), "catalogues,", len(br), "reference stars,", len(kx), "sources near the paths")
        E, near_ = [], [[] for _ in ids]
        for e, c, xy, s in pool.imap(later, names, chunksize=4):
            off = np.zeros(2)
            for _ in range(3):
                d, j = BR.query(xy[s] - off, distance_upper_bound=0.08); k = np.isfinite(d); off = off + np.median((xy[s] - off)[k] - BR.data[j[k]], 0) if k.sum() >= 8 else off
            e.update(off=off.tolist(), nst=int(k.sum()), scat=float(1.4826 * np.median(abs((xy[s] - off)[k] - BR.data[j[k]]))) if k.sum() >= 8 else None); xy = xy - off; E.append(e)
            if e["nst"] < 8: continue
            r = near(xy)
            for q in np.unique(r[:, 0]): j = r[r[:, 0] == q, 1]; near_[q].append((len(E) - 1, xy[j], np.c_[c["psf_flux"][j], c["psf_flux_err"][j], c["ra_psf_err"][j], c["dec_psf_err"][j]]))
        good = [e for e in E if e["nst"] >= 8]; say("later:", len(E), "exposures,", len(good), "aligned; median |offset| mas", np.round(1000 * np.median([np.abs(e["off"]) for e in good], 0), 1), "scatter", round(1000 * np.median([e["scat"] for e in good]), 1))
        pool_ = [(e["file"], (np.array(e["off_mas"]) / 1000).tolist(), catd, EP[e["epoch"]], o.tan(*np.array(e["poly"]).T, B0).mean(0)) for e in X] + [(e["file"], e["off"], str(where(e["file"]).parent), e["epoch"], e["poly"].mean(0)) for e in good]
        F = {}
        for z in pool_: F.setdefault(z[3][2:], []).append(z)
        TF = {f: (cKDTree(np.array([z[4] for z in v])), v) for f, v in F.items()}; jobs = []
        for e in sorted(good, key=lambda e: (round(e["poly"].mean(0)[0] / 400), e["poly"].mean(0)[1])):
            tr, v = TF[e["filt"]]; jobs.append((dict(file=e["file"], off=e["off"], poly=e["poly"].tolist()), [v[k][:3] for k in tr.query_ball_point(e["poly"].mean(0), 560) if v[k][3] != e["epoch"]]))
        C = dict(pool.imap_unordered(complete, jobs, chunksize=12)); say("completeness:", len(C), "exposures, median", int(np.median([len(v) for v in C.values()])), "fixed point-like sources each")
    pickle.dump(dict(ids=ids, E=E, first=[kx[cut[k]:cut[k + 1]] for k in range(len(ids))], later=near_, complete=C, missing=miss), open(outf, "wb")); say("wrote", outf)
