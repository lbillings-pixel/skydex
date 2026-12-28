"""Numbers asked for after the opening (none changes a verdict): (1) the passes no earlier test on the page had used (63, 75, 76) alone, with the first page's own definition: covered by 2 or more exposures, found if at least one holds a match;
(2) how many 'not confirmed' chance alone would give; (3) the poor fits: the worst position, what lies next to it, and the fit without it.
usage: after.py <ref> <objects> <detections> <plan> <cuts> <arcs_178.json> <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import binom
ref, objf, detf, planf, cutf, arcf, outf = sys.argv[1:]; sys.argv = ["arcs.py", ref, objf, detf, planf, cutf, "1", "x", "x"]
sys.path.insert(0, str(Path(__file__).parent)); import arcs as a, orbit as o
a.load(); Z = json.load(open(arcf)); A = Z["objects"]; plan = json.load(open(planf))["sel"]; early = set(plan["c25"]); res = {}
grp = lambda r: a.O[r["id"]]["group"]; NEW = ("63", "75", "76")
def count(rows, passes):
    n = f1 = f2 = ex = hit = 0; fp = 0.0; lost = []
    for r in rows:
        h = [x for x in r["hits"] if x["epoch"][:2] in passes and not x["fixed_there"]]; m = [x for x in r["miss"] if x["epoch"][:2] in passes and not x["fixed_there"]]; c = len(h) + len(m)
        if c < 2: continue
        n += 1; f1 += len(h) >= 1; f2 += len(h) >= 2; ex += c; hit += len(h); fp += 1 - (1 - Z["bins"][r["bin"]]["rate"]) ** c
        if not h: lost.append(r["id"])
    return dict(objects=n, found_once=f1, found_twice=f2, exposures=ex, with_match=hit, chance_finds_expected=round(fp, 2), not_found=lost)
for g in ("accepted", "provisional"):
    S = [r for r in A if grp(r) == g]; res[g] = {"63+75+76": count(S, NEW), "63": count(S, ("63",)), "75+76": count(S, ("75", "76")), "72+73": count(S, ("72", "73")), "63+75+76, without those of the unpublished first step": count([r for r in S if r["id"] not in early], NEW), "63+75+76, brighter than 26": count([r for r in S if r["mag"] < 26], NEW), "63+75+76, 26 and fainter": count([r for r in S if r["mag"] >= 26], NEW),
                                                                   "seen again without any match in 63, 75, 76": [r["id"] for r in S if r["verdict"] == "seen again" and not any(h["epoch"][:2] in NEW for h in r["hits"])]}
res["of_the_unpublished_first_step"] = sorted(early & {r["id"] for r in A}); tot = {"accepted": 0.0, "provisional": 0.0}; tested = {"accepted": 0, "provisional": 0}; low_but_seen = []
for r in A:
    if r["expected"] < 3: continue
    p = [h["chance"] for h in r["hits"] + r["miss"] if not h["fixed_there"]]; k = -1
    while a.atmost(k + 1, p) < 0.01: k += 1
    tot[grp(r)] += a.atmost(k, p) if k >= 0 else 0.0; tested[grp(r)] += 1; low_but_seen += [r["id"]] if r["p_few"] < 0.01 and r["verdict"] == "seen again" else []
res["not_confirmed_by_chance"] = dict(objects_with_3_or_more_expected=tested, expected=tot, limit_at_1_per_cent={k: v / 100 for k, v in tested.items()}, below_1_per_cent_but_seen_again=low_but_seen); res["poor"] = {}
for r in A:
    dof = 2 * len(r["t"]) - 6
    if r["verdict"] != "seen again" or not (r["chi2"] / dof > 2 or max(r["chi_each"]) > 16): continue
    own = lambda u, z: any(abs(h["utc"] - u) < 1e-4 and np.hypot(*(o.tan(np.array([h["ra"]]), np.array([h["dec"]]), a.B0)[0] - z)) < 0.02 for h in r["hits"])  # the object itself in another exposure is not a neighbour
    i = r["id"]; B = np.array(r["B"]); t, xy, s = np.array(r["t"]), np.array(r["xy"]), np.array(r["s"]); c = np.array(r["chi_each"]); drop = []; keep = np.ones(len(t), bool); f = None
    while True:
        f = o.fit(t[keep], xy[keep], s[keep], a.R.roman(t[keep]), B, a.R, r0=r["dist"]); dd = 2 * keep.sum() - 6
        if (f[2] / dd <= 2 and max(f[3]) <= 16) or len(drop) >= 3: break
        j = np.where(keep)[0][int(np.argmax(f[3]))]; pr = o.path(f[0], B, t[[j]], a.R.roman(t[[j]]), a.R)[0, 0]; ra, de = o.sky(xy[j], B); q = o.tan(np.array([ra]), np.array([de]), a.B0)[0]; fst, LL = a.local(i)
        nb = sorted([(round(float(d), 2), "first run") for d in [fst.query(q, k=min(12, len(fst.data)))[0]][0] if 0.05 < d < 1.5][:1] + [(round(float(np.hypot(*(xx[m] - q))), 2), e["epoch"], round(float(a.ZP(cc[m, 0])), 1)) for e, tt, xx, cc in LL if tt is not None for m in tt.query_ball_point(q, 1.0) if not own(e["utc"], xx[m])])[:3]
        drop.append(dict(utc=float(t[j]), part="later" if j >= r["n_old"] else "first", tag=r["tag"][j], sigma=round(float(np.sqrt(f[3][np.where(np.where(keep)[0] == j)[0][0]])), 1), off_arcsec=round(float(np.hypot(*(xy[j] - pr))), 3), err_arcsec=round(float(s[j]), 3), nearest_other_sources=nb)); keep[j] = False
    hel = r["dist"] - 1 / r["p"][2]; res["poor"][i] = dict(mag=r["mag"], chi2=round(r["chi2"], 1), dof=dof, positions=len(t), removed=drop, chi2_after=round(f[2], 1), dof_after=int(2 * keep.sum() - 6), dist=round(r["dist"], 2), dist_after=round(1 / f[0][2] + hel, 2), sigma_after=round(float(np.sqrt(f[1][2][2]) / f[0][2] ** 2), 2))
allc = np.concatenate([r["chi_each"] for r in A if r["verdict"] == "seen again"]); res["all_positions"] = dict(n=len(allc), beyond_3p5_sigma=int((allc > 3.5**2).sum()), expected_beyond_3p5=round(float(len(allc) * np.exp(-3.5**2 / 2)), 1), median_chi=float(np.median(np.sqrt(allc))), expected_median=float(np.sqrt(2 * np.log(2))), total_chi2=float(sum(r["chi2"] for r in A if r["verdict"] == "seen again")), total_dof=int(sum(2 * len(r["t"]) - 6 for r in A if r["verdict"] == "seen again")))
json.dump(res, open(outf, "w"), indent=1); print(json.dumps(res, indent=1))
