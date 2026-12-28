"""Every number of the result, from the matching output. usage: summary.py <ref dir> <objects.csv> <arcs.json> <out.json> <out.csv>"""
import csv, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
ref, objf, arcf, outj, outc = sys.argv[1:]; R = o.Ref(ref); O = {r["id"]: r for r in csv.DictReader(open(objf))}; Z = json.load(open(arcf)); A = Z["objects"]; rng = np.random.default_rng(1400); N = dict(bins=Z["bins"], colour=Z["colour_F146_F213"])
grp = lambda r: "accepted" if O[r["id"]]["group"] == "accepted" else "provisional"
def quoted(r):
    """formal 95 per cent range, range of the best distance with any one pass left out, and the larger of the two"""
    l = [v[0] for v in r["leave_one_pass_out"].values()]; f = sorted(r["dist95"]); u = [min(l + [r["dist"]]), max(l + [r["dist"]])]; return f, u, (f if f[1] - f[0] >= u[1] - u[0] else u)
def perihelion(p, cov, B, n=20000):
    """2.5 per cent point of the perihelion over bound orbits drawn from the fit"""
    s = rng.multivariate_normal(p, cov, n); s = s[s[:, 2] > 1e-4]; s = s[o.energy(s, B, R) < 0]; return float(np.percentile(o.elements(s, B)[3], 2.5)), len(s) / n
rows = []
for r in A:
    f, u, q = quoted(r); r["quoted"] = q; dof = 2 * len(r["t"]) - 6
    rows.append(dict(id=r["id"], group=grp(r), mag=r["mag"], epochs_first=O[r["id"]]["n_epochs"], detections_first=r["n_old"], covering=r["covering"], matched=r["matched"], groups=r["groups"], expected=round(r["expected"], 2), verdict=r["verdict"], p_false="%.1e" % r["p_false"], p_so_few=round(r["p_few"], 5),
                     arc_first_d=round(r["arc_first"], 2), arc_d=round(r["arc"], 2), dist_first_au=round(r["dist_first"], 2), sigma_first_au=round(r["sig_first"], 2), dist_au=round(r["dist"], 2), sigma_au=round(r["sig"], 3), lo95=round(f[0], 2), hi95=round(f[1], 2), lo_pass_out=round(u[0], 2), hi_pass_out=round(u[1], 2), chi2=round(r["chi2"], 1), dof=dof, worst_sigma=round(float(np.sqrt(max(r["chi_each"]))), 1)))
with open(outc, "w", newline="") as h: w = csv.DictWriter(h, rows[0].keys()); w.writeheader(); w.writerows(rows)
for g in ("accepted", "provisional"):
    S = [r for r in A if grp(r) == g]; T = [r for r in S if r["verdict"] == "seen again"]; med = lambda v: float(np.median(v)) if len(v) else None
    n = dict(objects=len(S), verdicts={v: sum(r["verdict"] == v for r in S) for v in ("seen again", "not confirmed", "not testable")}, by_mag={b: {v: sum(r["verdict"] == v for r in S if r["bin"] == b) for v in ("seen again", "not confirmed", "not testable")} for b in Z["bins"]},
             arc_first=med([r["arc_first"] for r in T]), arc=med([r["arc"] for r in T]), arc_min=min([r["arc"] for r in T], default=None), arc_max=max([r["arc"] for r in T], default=None), sigma_first=med([r["sig_first"] for r in T]), sigma=med([r["sig"] for r in T]), quoted_half_width=med([(r["quoted"][1] - r["quoted"][0]) / 2 for r in T]), first_formal95_half_width=med([1.96 * r["sig_first"] for r in T]),
             matched=sum(r["matched"] for r in T), covering=sum(r["covering"] for r in T), expected=sum(r["expected"] for r in T), detections_total=sum(len(r["t"]) for r in T), dist_range=[min([r["dist"] for r in T], default=None), max([r["dist"] for r in T], default=None)],
             shift_in_first_sigma=med([abs(r["p"][2] ** -1 - r["dist_first"]) / r["sig_first"] for r in T]), shifted_over_3=[r["id"] for r in T if abs(r["p"][2] ** -1 - r["dist_first"]) > 3 * r["sig_first"]],
             not_confirmed=[[r["id"], r["mag"], r["matched"], r["covering"], round(r["expected"], 1), r["p_few"]] for r in S if r["verdict"] == "not confirmed"], not_testable=[[r["id"], r["mag"], r["matched"], r["covering"], round(r["expected"], 1), r["groups"], r["p_false"]] for r in S if r["verdict"] == "not testable"],
             poor_fit=[[r["id"], round(r["chi2"], 1), 2 * len(r["t"]) - 6, round(float(np.sqrt(max(r["chi_each"]))), 1)] for r in T if r["chi2"] / (2 * len(r["t"]) - 6) > 2 or max(r["chi_each"]) > 16])
    N[g] = n; print(g, json.dumps(n, indent=1))
N["far"] = {}
for r in A:
    if r["dist"] < 60 or r["verdict"] != "seen again": continue
    B, t, xy, s, tag = np.array(r["B"]), np.array(r["t"]), np.array(r["xy"]), np.array(r["s"]), np.array(r["tag"]); q = dict(dist=r["dist"], formal95=sorted(r["dist95"]), without={k: v[0] for k, v in r["leave_one_pass_out"].items()}); q["perihelion_if_bound"], q["share_bound"] = perihelion(r["p"], r["cov"], B); q["perihelion_without"] = {}
    for ps in r["leave_one_pass_out"]: k = tag != ps; a = o.fit(t[k], xy[k], s[k], R.roman(t[k]), B, R, r0=r["dist"]); q["perihelion_without"][ps] = perihelion(a[0], a[1], B)[0]
    N["far"][r["id"]] = q; print(r["id"], json.dumps(q))
print("bins", json.dumps(Z["bins"], indent=1)); json.dump(N, open(outj, "w"), indent=1)
