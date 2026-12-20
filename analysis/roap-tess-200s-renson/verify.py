"""Recompute the page's numbers from the attached tables. usage: verify.py <attachments> <entry.md>  (standard library)"""
import csv, json, math, re, sys
from pathlib import Path
A = Path(sys.argv[1]); page = Path(sys.argv[2]).read_text("utf8"); _, front, body = page.split("---\n", 2); bad = n = 0
J = lambda f: json.load(open(A / f)); rd = lambda f: list(csv.DictReader(open(A / f, encoding="utf8"))); e = lambda v: "%.0e" % v


def has(where, text, what):
    global bad, n
    n += 1; ok = text in where; bad += not ok; print("PASS" if ok else "FAIL", what, "" if ok else "| expected: " + text[:150])


def gam(x, k):  # survival function of Gamma(k), integer k
    return math.exp(-x) * sum(x ** i / math.factorial(i) for i in range(k))


S = rd("stars.csv"); R = [s for s in S if int(s["sectors_used"])]; C = rd("candidates.csv"); cl = J("classes.json"); px = J("pixels.json"); nb = J("neighbours.json"); al = J("alias.json"); L = J("sidelobes.json"); pr = J("prediction.json")["190600952"]["combined"]
N, cool = len(R), sum(s["cool"] == "1" for s in R); files = sum(int(s["sectors_used"]) for s in R); co = [round(100 * sum(int(s[k]) for s in R) / N) for k in ("found40", "found80", "found160")]
has(front, f"{N} Ap stars with 200-second light curves and no faster TESS data; {cool} of type Sr, Cr or Eu", "stars searched")
has(front, f"shuffled data: {sum(int(s['null1_fast']) > 0 for s in R)} and {sum(int(s['null2_fast']) > 0 for s in R)} detections in {N} stars", "shuffled data")
has(front, f"{co[0]}%, {co[1]}% and {co[2]}% of injected signals of 40, 80 and 160 ppm recovered", "completeness")
g = (A / "gate1.txt").read_text(); rows = [l for l in g.splitlines() if " sectors " in l]; t = [l for l in rows if " testable " in l]; rec = [l for l in t if "RECOVERED" in l]
has(front, f"{len(rec)} of {len(t)} testable ones recovered", "controls"); has(body, f"recovers {len(rec)} of the {len(t)} known roAp stars bright enough to test ({len(rows)} had data)", "controls, body")
P = {c["f"]: c["p"] for c in pr}; pt = f"p = {e(P[121.53])} and {e(P[128.53])}"; has(front, pt, "prediction"); has(body, f"Both are there: {pt}.", "prediction, body")
fs, ps, aps = [], [], []
for c in C:
    k = c["tic"]; q = next(q for q in cl if str(q["tic"]) == k and abs(q["f"] - float(c["f"])) < 0.02); a = next(x for x in al[k]["freqs"] if abs(x["f"]["mean"] - float(c["f"])) < 0.01); f = a["f"]["mean"]; o = next(x for x in nb[k]["freqs"] if abs(x["f"] - f) < 0.02)
    z = -sum(math.log(v) if v > 0 else -745 for v in q["per_sector_p"]); n += 1; ok = q["cls"] == "A" and gam(z, len(q["per_sector_p"])) <= q["p"] * 1.0001 and q["p"] < 1e-8 and q["p_without_best"] < 1e-3; bad += not ok; print("PASS" if ok else "FAIL", "class A and cut", k, q["f"])
    fs.append(f); ps.append(1440 / f); aps.append(1440 / a["432-f"]["mean"])
    has(body, f"| {c['star']} ({c['other']}) | {c['Tmag']} | {f:.2f} | {1440 / f:.1f} | {round(q['amp_ppm'])} | {', '.join(map(str, q['sectors']))} | {e(q['p'])} | {e(q['p_without_best'])} | {round(math.hypot(*o['mean_offset_arcsec']), 1)} ± {o['err_arcsec']} | {aps[-1]:.1f} |", f"table row {k} {f:.2f}")
has(front, f"at {min(fs):.1f}-{max(fs):.1f} cycles per day (periods {min(ps):.1f}-{max(ps):.1f} min) in TESS 200-second data, repeated in two or more sectors, and are new candidate rapidly oscillating Ap (roAp) stars. At this cadence each true period could instead be {min(aps):.1f}-{max(aps):.1f} min.", "claim")
a1 = L["149850524:143.37"]["lobes"]; has(body, f"a second peak of similar strength remains at {a1['+2']['f']:.2f} per day and a weaker one at {a1['+1']['f']:.2f}. They lie two and one rotation frequencies above the main peak, for the {al['149850524']['rotation']['P_days']:.1f}-day period", "side lobes")
k1 = L["429182005:130.43"]; has(body, f"period {al['429182005']['rotation']['P_days']:.2f} d; power {k1['lobes']['-1']['power']} against a median of {k1['random_median']} at random offsets", "side lobe HD 102812")
o = next(x for x in nb["149850524"]["freqs"] if x["f"] == 143.37); has(body, f"The signal lies {round(math.hypot(*o['mean_offset_arcsec']), 1)} ± {o['err_arcsec']} arcsec from the star", "position offset")
H = nb["170902706"]["freqs"]; near = [b for b in H[0]["neighbours"] if b["needed_fraction"] < .5 and math.hypot(*b["east_north"]) < 10]; sl = min((b for b in H[1]["neighbours"] if b["needed_fraction"] < .01), key=lambda b: b["sigma"])
has(body, f"{len(near)} faint Gaia stars lie within 10 arcsec; the brightest of them would have to vary by {100 * min(b['needed_fraction'] for b in near):.1f}%", "HD 161755 neighbours"); has(body, f"comes from another star {math.hypot(*sl['east_north']):.0f} arcsec away", "HD 161755 slow signal")
m = J("summary.json"); has(front, f"{files} QLP light curves" if files == m["files"] else f"{m['files']} QLP light curves", "files"); has(body, f"{m['files_missing']} of {m['files'] + m['files_missing']} expected light curves were not available", "missing files")
for x in ("At 200 s, a frequency f and 432 - f look the same. We cannot tell them apart here", "The offset is unexplained.", "so the companion could be the pulsator", "It has the lowest significance, and Gaia's line broadening of 161 km/s is high for a roAp star.", "mark TIC 149850524 and HD 102812 as doubtful", "so it was never tested", "This test was added after seeing the data.", "**Not checked:** Rolo's target list"):
    has(body, x, "caveat: " + x[:50])
for x in ("No new spectra were taken. HD 102812 is the weakest case.", "claim_type: candidate-detection", "status: candidate\n"):
    has(front, x, "front: " + x.strip()[:50])
print(f"{n - bad} PASS, {bad} FAIL"); sys.exit(bool(bad))
