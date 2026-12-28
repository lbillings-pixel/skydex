"""Which later catalogues cover the predicted place of any object. Reads no catalogue: only the objects' published detections and MAST's file list.
usage: plan.py <ref dir> <objects.csv> <detections.csv> <first run's all_exp.json> <inventory.json> <earlier plan.json> <out plan.json>"""
import csv, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
ref, objf, detf, expf, invf, oldf, outf = sys.argv[1:]; R = o.Ref(ref); FLOOR = 0.009
mjd = lambda s: (np.datetime64(s[:23], "ms") - np.datetime64("1858-11-17T00:00:00", "ms")).astype(float) / 86400000.0
O = {r["id"]: r for r in csv.DictReader(open(objf))}; D = {}
for r in csv.DictReader(open(detf)): D.setdefault(r["id"], []).append(r)
earlier = json.load(open(oldf)); c25 = sorted({i for v in earlier.values() for i in v})
sel = {"search": [i for i, r in O.items() if r["set"] == "search" and r["group"] == "accepted" and not r["known"]],
       "provisional": [i for i, r in O.items() if r["set"] == "search" and r["group"] == "provisional"],
       "known": [i for i, r in O.items() if r["known"]], "c25": c25}
assert [len(sel[k]) for k in ("search", "provisional", "known", "c25")] == [164, 14, 7, 25], {k: len(v) for k, v in sel.items()}
ids = sorted({i for v in sel.values() for i in v}); old = {e["file"] for e in json.load(open(expf))}
inv = [r for r in json.load(open(invf)) if r["program"] == 1400 and r["detector"] and r["fileSetName"] not in old and r["exposure_start_time"]]
t = np.array([mjd(r["exposure_start_time"]) + (r["exposure_time"] or 0) / 172800 for r in inv]); print(len(ids), "objects;", len(inv), "later file sets, MJD %.3f to %.3f" % (t.min(), t.max()))
print("without outline", sum(not r["s_region"] for r in inv)); cen = np.array([[r["ra"], r["dec"]] for r in inv]); P = [np.array(r["s_region"].split()[2:], float).reshape(-1, 2) if r["s_region"] else None for r in inv]
def inside(P, p):
    x, y = P[:, 0], P[:, 1]; x2, y2 = np.roll(x, -1), np.roll(y, -1); s = (x2 - x) * (p[1] - y) - (y2 - y) * (p[0] - x); return (s > 0).all() or (s < 0).all()
want, path, big = {n: [] for n in earlier}, {}, []
grid = np.arange(np.floor(min(float(r["mjd_utc_mid"]) for r in csv.DictReader(open(detf)))), t.max() + 0.1, 1 / 24)
for i in ids:
    q = O[i]; det = sorted(D[i], key=lambda r: float(r["mjd_utc_mid"])); B = o.basis(float(q["ra_deg"]), float(q["dec_deg"])); u = [float(r["mjd_utc_mid"]) for r in det]
    xy = o.tan(np.array([float(r["ra_deg"]) for r in det]), np.array([float(r["dec_deg"]) for r in det]), B); s = [float(np.hypot(float(r["err_mas"]) / 1000, FLOOR)) for r in det]
    f = o.fit(u, xy, s, R.roman(u), B, R, r0=float(q["dist_best_au"])); g = o.path(f[0], B, grid, R.roman(grid), R)[0]; ra, de = o.sky(g, B); path[i] = [ra.tolist(), de.tolist()]
    J = o.jac(f[0], B, [t.max()], R.roman([t.max()]), R)[0]; big.append(3 * np.sqrt(np.linalg.eigvalsh(J @ f[1] @ J.T)[-1])); n = 0
    pr, pd = np.interp(t, grid, ra), np.interp(t, grid, de); c = np.cos(np.radians(float(q["dec_deg"])))
    for k in np.where(np.hypot((cen[:, 0] - pr) * c, cen[:, 1] - pd) < 0.12)[0]:
        if P[k] is None: ok = np.hypot((cen[k, 0] - pr[k]) * c, cen[k, 1] - pd[k]) < 0.10
        else: m = P[k].mean(0); ok = inside(m + 1.07 * (P[k] - m), np.array([pr[k], pd[k]]))
        if ok: want.setdefault(inv[k]["fileSetName"], []).append(i); n += 1
    path[i].append(n)
by = {k: sorted(path[i][2] for i in v) for k, v in sel.items()}; print({k: dict(objects=len(v), covered=sum(x > 0 for x in v), four_or_more=sum(x >= 4 for x in v), median=float(np.median(v))) for k, v in by.items()})
print("3-sigma error of the prediction at the last exposure, arcsec: median %.2f, 90 per cent %.2f, largest %.2f" % (np.median(big), np.percentile(big, 90), max(big)))
json.dump(dict(sel=sel, want=want, grid=[float(grid[0]), len(grid)], path=path), open(outf, "w")); print(len(want), "catalogues")
