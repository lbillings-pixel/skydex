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
N, cool = len(R), sum(s["cool"] == "1" for s in R); files = sum(int(s["sectors_used"]) for s in S); down = sum(int(s["sectors_downloaded"]) for s in S); listed = sum(int(s["sectors_listed"]) for s in S); co = [round(100 * sum(int(s[k]) for s in R) / N) for k in ("found40", "found80", "found160")]
has(front, f"{N} Ap stars with 200-second light curves and no faster TESS data; {cool} of type Sr, Cr or Eu", "stars searched")
has(front, f"shuffled data: {sum(int(s['null1_fast']) > 0 for s in R)} and {sum(int(s['null2_fast']) > 0 for s in R)} detections in {N} stars", "shuffled data")
has(front, f"{co[0]}%, {co[1]}% and {co[2]}% of injected signals of 40, 80 and 160 ppm recovered", "completeness")
g = (A / "gate1.txt").read_text(); rows = [l for l in g.splitlines() if " sectors " in l]; t = [l for l in rows if " testable " in l]; rec = [l for l in t if "RECOVERED" in l]
has(front, f"{len(rec)} of {len(t)} testable ones recovered", "controls"); has(body, f"recovers {len(rec)} of the {len(t)} known roAp stars whose pulsation should exceed five times the noise ({len(rows)} had data)", "controls, body"); has(body, f"it recovered {re.search(r'first version: ([0-9]+) of ' + str(len(t)) + ' testable', (A / 'prereg.md').read_text('utf8')).group(1)} before amendment A2", "controls before A2")
P = {c["f"]: c["p"] for c in pr}; pt = f"p = {e(P[121.53])} and {e(P[128.53])}"; has(front, pt, "prediction"); has(body, f"Both are there: {pt}.", "prediction, body")
TR = J("triplet.json"); nu, hy = [], lambda b: math.hypot(*b["east_north"])
for c in C:
    k = c["tic"]; q = next(q for q in cl if str(q["tic"]) == k and abs(q["f"] - float(c["f"])) < 0.02); a = next(x for x in al[k]["freqs"] if abs(x["f"]["mean"] - float(c["f"])) < 0.01); f = a["f"]["mean"]; o = next(x for x in nb[k]["freqs"] if abs(x["f"] - f) < 0.02)
    z = -sum(math.log(v) if v > 0 else -745 for v in q["per_sector_p"]); n += 1; ok = q["cls"] == "A" and gam(z, len(q["per_sector_p"])) <= q["p"] * 1.0001 and q["p"] < 1e-8 and q["p_without_best"] < 1e-3; bad += not ok; print("PASS" if ok else "FAIL", "class A and cut", k, q["f"])
    v = TR[k]["centre"] if k in TR and abs(abs(TR[k]["centre"] - f) - TR[k]["spacing"]) < .02 else f; nu.append(v)
    has(body, f"| {c['star']} ({c['other']}) | {c['Tmag']} | {f:.2f} | {v:.2f} | {1440 / v:.1f} | {round(q['amp_ppm'])} | {', '.join(map(str, q['sectors']))} | {e(q['p'])} | {q['p_without_best']:.1e} | {round(math.hypot(*o['mean_offset_arcsec']), 1)} ± {o['err_arcsec']} | {1440 / (432 - v):.1f} |", f"table row {k} {f:.2f}")
has(front, f"at {min(nu):.1f}-{max(nu):.1f} cycles per day (periods {1440 / max(nu):.1f}-{1440 / min(nu):.1f} min) in TESS 200-second data, repeated in two or more sectors, and are new candidate rapidly oscillating Ap (roAp) stars. At this cadence each true period could instead be {1440 / (432 - min(nu)):.1f}-{1440 / (432 - max(nu)):.1f} min.", "claim")
for k, w in (("149850524", "centre {:.3f} per day, spacing {:.3f}"), ("429182005", "Centre {:.3f} per day, spacing {:.3f}")):
    has(body, w.format(TR[k]["centre"], TR[k]["spacing"]), "triplet " + k); n += 1; ok = abs(TR[k]["spacing"] - 1 / al[k]["rotation"]["P_days"]) < .003; bad += not ok; print("PASS" if ok else "FAIL", "spacing = slow frequency", k)
    n += 1; ok = abs(TR[k]["frot"] - 1 / al[k]["rotation"]["P_days"]) < .0002; bad += not ok; print("PASS" if ok else "FAIL", "slow frequency", k)
    # the three p values, against the side-lobe powers measured by another script (6% in log p: the two search slightly different windows)
    sk, ns = next((x, len(next(q for q in cl if str(q["tic"]) == k)["per_sector_p"])) for x in L if x.startswith(k) and abs(abs(float(x.split(":")[1]) - TR[k]["centre"]) - TR[k]["spacing"]) < .02)
    ps = next(float(c["p_search"]) for c in C if c["tic"] == k and f"{float(c['f']):.2f}" == sk.split(":")[1])
    for i, v in enumerate(TR[k]["p_lobes"]):
        fl = TR[k]["centre"] + (i - 1) * TR[k]["spacing"]; w = [gam(l["power"], ns) for l in L[sk]["lobes"].values() if abs(l["f"] - fl) < .02] or [ps]
        n += 1; ok = abs(math.log(v) / math.log(w[0]) - 1) < .06; bad += not ok; print("PASS" if ok else "FAIL", "triplet p", k, i, e(v), e(w[0]))
for c in C:
    n += 1; ok = abs(float(next(s["Tmag"] for s in S if s["tic"] == c["tic"])) - float(c["Tmag"])) < .0051; bad += not ok; print("PASS" if ok else "FAIL", "Tmag", c["tic"])
D = list(dict.fromkeys(c["star"] for c in C if c["doubt"])); has(front, f"The Ap catalogue marks {dict(enumerate(('no', 'one', 'two', 'three', 'four')))[len(D)]} ({', '.join(D)}) as doubtful", "doubtful types, in the claim"); has(body, f"mark {' and '.join(D)} as doubtful", "doubtful types, body")
own = [s for c in C for q in cl if str(q["tic"]) == c["tic"] and abs(q["f"] - float(c["f"])) < 0.02 for s in q["sectors"]]; has(front, f"({min(own)}-{max(own)} for the four stars)", "sectors of the four stars")
has(body, f"A planned pixel test of it failed (p = {px['411247704']['combined'][0]['p']:.2f})", "HD 196470 control")
NS = {r["tic"]: r for r in rd("nss.csv")}; has(body, f"accelerated motion (significance {float(NS['190600952']['significance']):.0f})", "TIC 190600952 companion"); has(body, f"astrometric binary ({float(NS['170902706']['period']):.0f} ± {float(NS['170902706']['period_error']):.0f} days)", "HD 161755 orbit")
has(body, f"velocities also span {float(next(r for r in rd('gaia.csv') if r['source_id'] == '3480951181000317952')['rv_amplitude_robust']):.0f} km/s (peak to peak", "HD 102812 velocities")
H = nb["170902706"]["freqs"][0]["neighbours"]; has(body, f"{sum(hy(b) < 10 for b in H)} faint Gaia stars lie within 10 arcsec; {sum(hy(b) < 10 and b['needed_fraction'] < .5 for b in H)} of them", "HD 161755 neighbours")
G = {r["source_id"]: r for r in rd("gaia.csv")}; v = float(G["3480951181000317952"]["vsini_esphs"]); has(body, f"broadening of {v:.0f} km/s, which with a {al['429182005']['rotation']['P_days']:.2f}-day rotation would need a star of {v * al['429182005']['rotation']['P_days'] / 50.6:.0f} solar radii", "HD 102812 radius")
has(front, f"{files} QLP light curves, sectors 56 and later; {down - files} more had under 2,000 usable points", "files"); has(body, f"{listed - down} of {listed} expected light curves were not available", "missing files")
# every sentence: rebuild the page from the same tables and compare (only the history link is taken from the page)
import subprocess, tempfile
u = re.search(r"^Code and history: (https://github\.com/lbillings-pixel/skydex/tree/[0-9a-f]{40}/\S+)$", body, re.M)
with tempfile.TemporaryDirectory() as d:
    q = Path(d) / "e.md"; subprocess.run([sys.executable, "-I", "-X", "utf8", str(A / "make_page.py"), str(A), u.group(1) if u else "-", "56f430d492ef29558ca907ef6117567d61bd735c", str(q)], check=True, stdout=subprocess.DEVNULL); new = q.read_text("utf8")
n += 1; ok = new == page; bad += not ok; print("PASS" if ok else "FAIL", "whole page equals the page rebuilt from the tables")
print(f"{n - bad} PASS, {bad} FAIL"); sys.exit(bool(bad))
