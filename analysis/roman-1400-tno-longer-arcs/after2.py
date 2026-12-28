"""More numbers found after the opening (none changes a verdict): what lies next to the places where the 'not confirmed' objects should be; the source that moves along with R1400-S049; how far the poorly fitted objects move during an exposure;
our distances against longer arcs published by others. usage: after2.py <ref> <objects> <detections> <plan> <cuts> <arcs_178.json> <after.json> <98au astrometry.csv> <s084 follow-up.md> <s107 follow-up.md> <s049.csv> <out.json> <catalogue dir> [...]"""
import csv, json, re, sys
from pathlib import Path
import numpy as np, pyarrow.parquet as pq
ref, objf, detf, planf, cutf, arcf, aftf, p59, f84, f107, out49, outf, *dirs = sys.argv[1:]; sys.argv = ["arcs.py", ref, objf, detf, planf, cutf, "1", "x", "x"]
sys.path.insert(0, str(Path(__file__).parent)); import arcs as a, orbit as o
a.load(); A = {r["id"]: r for r in json.load(open(arcf))["objects"]}; P = json.load(open(aftf)); res = dict(next_to={}, s049={}, motion={}, others={})
def place(r, u): pr = o.path(np.array(r["p"]), np.array(r["B"]), [u], a.R.roman([u]), a.R)[0, 0]; ra, de = o.sky(pr, np.array(r["B"])); return o.tan(np.array([ra]), np.array([de]), a.B0)[0]
def mj(s): return (np.datetime64(s[:23], "ms") - np.datetime64("1858-11-17T00:00:00", "ms")).astype(float) / 86400000.0
# 1. the nearest source at least 3 magnitudes brighter than the object within 2 arcsec, in this or any other of the later catalogues; misses in F129, F106 and F146 (the ones that count: F213 is too shallow for most)
for r in A.values():
    if r["verdict"] != "not confirmed": continue
    L = {z[0]["file"]: z for z in a.local(r["id"])[1]}; q = []
    for h in sorted(r["miss"], key=lambda h: h["utc"]):
        if h["fixed_there"] or h["epoch"].endswith("F213"): continue
        g = place(r, h["utc"]); n = sorted((float(np.hypot(*(xy[k] - g))), float(a.ZP(c[k, 0]))) for e, t, xy, c in L.values() if t is not None and a.inside(e["poly"], g) for k in t.query_ball_point(g, 2.0) if a.ZP(c[k, 0]) < r["mag"] - 3); q.append(dict(epoch=h["epoch"], chance=round(h["chance"], 2), bright=[round(n[0][0], 2), round(n[0][1], 1)] if n else None))
    res["next_to"][r["id"]] = dict(misses=len(q), beside_bright=sum(x["bright"] is not None for x in q), nearest=min((x["bright"][0] for x in q if x["bright"]), default=None), farthest=max((x["bright"][0] for x in q if x["bright"]), default=None), faintest_neighbour=max((x["bright"][1] for x in q if x["bright"]), default=None), clear_expected=round(sum(x["chance"] for x in q if not x["bright"]), 2), list=q)
# 2. S049: the unfixed source of its magnitude that keeps one offset in every exposure of a pass (posthoc/diag4.py), as a table
r = A["R1400-S049"]; rows = []
for ps, want in (("73", None), ("63", None)):
    V = []
    for e, t, xy, c in a.local(r["id"])[1]:
        if e["epoch"][:2] != ps or t is None: continue
        g = place(r, e["utc"])
        if not a.inside(a.shrink(e), g): continue
        V.append([(xy[k] - g, k, e, xy, c) for k in t.query_ball_point(g, 2.5) if c[k, 0] >= 4 * c[k, 1] and abs(a.ZP(c[k, 0]) - r["mag"]) < 0.75 and a.local(r["id"])[0].query(xy[k])[0] > 0.3 and not any(tt is not None and ee["epoch"][:2] != ps and tt.query(xy[k])[0] < 0.3 and a.inside(ee["poly"], xy[k]) for ee, tt, _, _ in a.local(r["id"])[1])])
    best = max(([y for v in V for y in v if np.hypot(*(y[0] - z[0])) < 0.08] for v in V for z in v), key=len)
    for d, k, e, xy, c in sorted(best, key=lambda y: y[2]["utc"]): ra, de = o.sky(xy[k], a.B0); rows.append(dict(pass_=ps, exposure=e["file"], mjd_utc_mid=round(e["utc"], 7), ra_deg=round(float(ra), 8), dec_deg=round(float(de), 8), mag_ab=round(float(a.ZP(c[k, 0])), 2), snr=round(float(c[k, 0] / c[k, 1]), 1), off_ra_arcsec=round(float(d[0]), 3), off_dec_arcsec=round(float(d[1]), 3), err_mas=round(1000 * float(np.sqrt((np.hypot(c[k, 2], c[k, 3]) / np.sqrt(2)) ** 2 + a.FLOOR**2 + (e["scat"] / np.sqrt(e["nst"])) ** 2)), 1)))
    res["s049"][ps] = dict(found=len(best), exposures=len(V), offset=round(float(np.hypot(*np.mean([y[0] for y in best], 0))), 2))
B = np.array(r["B"]); n0 = r["n_old"]; t = np.r_[r["t"][:n0], [q["mjd_utc_mid"] for q in rows]]; xy = np.r_[np.array(r["xy"])[:n0], o.tan(np.array([q["ra_deg"] for q in rows]), np.array([q["dec_deg"] for q in rows]), B)]; s = np.r_[r["s"][:n0], [q["err_mas"] / 1000 for q in rows]]
f = o.fit(t, xy, s, a.R.roman(t), B, a.R, r0=r["dist"]); res["s049"]["joint_fit"] = dict(chi2=round(f[2], 1), dof=2 * len(t) - 6, chi2_first=round(r["chi2_old"], 1), dof_first=2 * n0 - 6, dist=round(1 / f[0][2], 1), sigma=round(float(np.sqrt(f[1][2][2]) / f[0][2] ** 2), 2), worst_sigma=round(float(np.sqrt(max(f[3]))), 1), dist_first=round(r["dist_first"], 1), sigma_first=round(r["sig_first"], 1))
alt = []
for j in range(n0):
    k = np.arange(len(t)) != j; g = o.fit(t[k], xy[k], s[k], a.R.roman(t[k]), B, a.R, r0=f[0][2] ** -1); alt.append((float(g[2]), j, g))
c2, j, g = min(alt, key=lambda z: z[0]); res["s049"]["without_one_first_detection"] = dict(left_out_mjd=float(t[j]), chi2=round(c2, 1), dof=2 * len(t) - 8, next_best_chi2=round(sorted(alt, key=lambda z: z[0])[1][0], 1), dist=round(1 / g[0][2], 1), sigma=round(float(np.sqrt(g[1][2][2]) / g[0][2] ** 2), 2), worst_sigma=round(float(np.sqrt(max(g[3]))), 1), off_arcsec=round(float(np.hypot(*(xy[j] - o.path(g[0], B, t[[j]], a.R.roman(t[[j]]), a.R)[0, 0]))), 2))
with open(out49, "w", newline="\n") as h: w = csv.DictWriter(h, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
# 3. motion during an exposure
rate = {i: float(np.hypot(*np.diff(o.path(np.array(r["p"]), np.array(r["B"]), np.array([o.T0, o.T0 + 1 / 24]), a.R.roman(np.array([o.T0, o.T0 + 1 / 24])), a.R)[0], axis=0)[0])) for i, r in A.items()}
order = sorted(rate, key=lambda i: -rate[i]); lens = []
for i in P["poor"]:
    for h in A[i]["hits"]:
        f_ = next((Path(d) / (h["file"] + ".parquet") for d in dirs if (Path(d) / (h["file"] + ".parquet")).exists()), None); m = {k.decode(): v.decode() for k, v in pq.read_schema(f_).metadata.items()}; lens.append((mj(m["roman.meta.exposure.end_time"]) - mj(m["roman.meta.exposure.start_time"])) * 86400)
res["motion"] = dict(exposure_s=[round(min(lens)), round(max(lens))], poor={i: dict(rate=round(float(rate[i]), 2), rank=order.index(i) + 1, moves_arcsec=round(float(rate[i]) * max(lens) / 3600, 2)) for i in P["poor"]}, fastest=order[:6], median_rate=round(float(np.median(list(rate.values()))), 2))
# 4. longer arcs of others: their numbers read from their pages
bary = lambda r: float(np.linalg.norm(o.state(np.array(r["p"]), np.array(r["B"]))[0]))
for i, f_, rx in (("R1400-S084", f84, r"Barycentric distance ([\d.]+) au"), ("R1400-S107", f107, r"fitted barycentric distance is ([\d.]+) au")):
    r = A[i]; res["others"][i] = dict(published=float(re.search(rx, Path(f_).read_text("utf8"))[1]), ours_barycentric=round(bary(r), 2), sigma=round(r["sig"], 2), first=round(r["dist_first"], 1), sigma_first=round(r["sig_first"], 1), matches=r["matched"], verdict=r["verdict"])
json.dump(res, open(outf, "w"), indent=1); print(json.dumps(res, indent=1))
