"""Recompute the page's numbers from the attached tables. usage: verify.py <attachments> <entry.md>  (standard library, < 5 s)"""
import csv, json, math, re, sys
from pathlib import Path
from statistics import median
A = Path(sys.argv[1]); page = Path(sys.argv[2]).read_text("utf8"); _, front, body = page.split("---\n", 2); det = (A / "details.md").read_text("utf8"); bad = n = 0
rd = lambda f: list(csv.DictReader(open(A / f, encoding="utf8"))); J = lambda f: json.load(open(A / f, encoding="utf8"))
def ok(c, what, note=""):
    global bad, n
    n += 1; bad += not c; print("PASS" if c else "FAIL", what, "" if c else note)
def has(where, text, what): ok(where.count(text) == 1, what, f"| expected once, found {where.count(text)}: {text[:200]}")
claim = re.search(r"^claim: '(.*)'$", front, re.M).group(1)
ok(all("'" not in re.match(r"\s*(?:- )?(?:\w+: )?'(.*)'$", l).group(1) for l in front.splitlines() if re.match(r"\s*(?:- )?(?:\w+: )?'.*'$", l)), "front matter: no unescaped quote")
# 1. Webb pairs: the star against its neighbours
T = {}
for r in rd("webb_pairs.csv"): T.setdefault((r["filter_old"], r["mjd_old"], r["filter_new"], r["tile"]), []).append(r)
um = dict(F090W="0.9", F150W="1.5", F200W="2.0", F335M="3.4", F444W="4.4", F770W="7.7", F212N="2.1", F360M="3.6", F430M="4.3"); day = {"59809.8": "Aug 2022", "60326.1": "Jan 2024"}; K = {}
for k, v in T.items():
    m = [(r["role"], 2.5 * math.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"]))) for r in v if float(r["flux_new_uJy"]) > 0]; q = [x for a, x in m if a == "neighbour"]; c = median(q); s = [x for a, x in m if a == "star"]; assert len(s) == 1
    K[k] = (s[0] - c, len(q), 1.4826 * median(abs(x - c) for x in q), max(abs(x - c) for x in q)); has(body, f"| {day[k[1]]} | {k[0]} ({um[k[0]]}) | {k[2]} ({um[k[2]]}) | {K[k][0]:.2f} | {len(q)} | {K[k][2]:.2f} |", f"table row {k[0]} {day[k[1]]}")
ok(len(K) == 7 and len(re.findall(r"^\| (?:Aug|Jan) 20", body, re.M)) == 7 and all(v[0] > .5 for v in K.values()), "seven rows, all fading"); S = next(v for k, v in K.items() if k[0] == "F150W"); ok(S[0] > 5 * S[3], "the 1.5 micron fade is over 5 times the largest neighbour change")
has(claim, f"At 1.5 micron it lost {S[0]:.2f} mag between January 2024 and December 2026, in the same Webb filter and against {S[1]} neighbouring stars.", "claim: same-filter fade")
has(front, f"value: '{S[0]:.2f} mag fainter at 1.5 micron in December 2026 than in January 2024'", "summary: same-filter fade"); has(front, f"dim: '{S[1]} neighbours scatter by {S[2]:.2f} mag; largest change {S[3]:.2f} mag'", "summary: neighbours")
near = min(math.hypot(float(r["east_arcsec"]), float(r["north_arcsec"])) for r in next(v for k, v in T.items() if k[0] == "F150W") if r["role"] == "neighbour"); has(body, f"No star with more than 0.3 of its January 2024 brightness lies within {math.floor(near * 10) / 10:.1f} arcsec.", "nearest neighbour")
X = [float(r["star_change_since_hubble"]) for r in rd("single_exposures.csv") if r["filter"] == "f150w"]; has(body, f"{len(X)} single 1.5 micron exposures of December 2026, each aligned on its own, give {min(X):.1f}-{max(X):.1f} mag of fading since Hubble.", "single exposures")
# 2. K scale, from the star's own fluxes
F = rd("fluxes.csv"); fl = lambda ep, b, src="": next(float(r["flux_uJy"]) for r in F if r["epoch"] == ep and r["band"] == b and src in r["source"]); C = J("kconv.json")
def kmag(w, f):
    u = [math.log(x) for x in w]; y = [math.log(x) for x in f]; g = lambda l: math.exp(y[0] + (y[1] - y[0]) * (math.log(l) - u[0]) / (u[1] - u[0]) if math.log(l) < u[1] else y[1] + (y[2] - y[1]) * (math.log(l) - u[1]) / (u[2] - u[1]))
    x = [2.03 + .34 * i / 399 for i in range(400)]; m = sum(g(l) / l for l in x) / sum(1 / l for l in x); return 2.5 * math.log10(631e6 / m), 2.5 * math.log10(m / g(2.12))
k26, st = kmag((1.501, 2.120, 3.621), [fl("Dec 2026", b) for b in ("F150W", "F212N", "F360M")]); k22, _ = kmag((.903, 1.989, 3.365), [fl("2022-24", "F090W"), fl("2022-24", "F200W"), fl("2022-24", "F335M", "59810")])
def ord_(T_, Av): g = lambda l: l ** -3 / math.expm1(14387.8 / (l * T_)) * 10 ** (-.4 * Av * .114 * (l / 2.2) ** -1.7); x = [2.03 + .34 * i / 399 for i in range(400)]; return 2.5 * math.log10(sum(g(l) / l for l in x) / sum(1 / l for l in x) / g(2.12))
o = [ord_(a, b) for a in (3000, 3500, 4000) for b in (0, 1)]; k0 = C["k_2026_zero_point_only"]; ks = sorted([round(k26, 2), round(k0 - st + min(o), 2), round(k0 - st + max(o), 2)]); N = [r for r in rd("nearinfrared.csv") if r["band"] == "K"]; mg = [float(r["mag"]) for r in N]; faint, bright = max(mg), min(mg); lo, hi = ks[0] - faint, ks[-1] - faint
ok(abs(k26 - C["k_2026_own_spectrum"]) < .011 and abs(k22 - C["k_2022_own_spectrum"]) < .011 and len(mg) == 13 == C["earlier_k_measurements"], "K conversion and number of K measurements"); mid = f"{sum(ks) / 3:.1f}"
has(claim, f"In Webb images of December 2026 its K magnitude is about {mid} (converted from Webb filters), {lo:.1f}-{hi:.1f} mag fainter than the faintest of {len(mg)} K measurements from 2003 to 2018.", "claim: K"); ok(1.85 <= lo and hi <= 2.15, "short description: about 2 mag"); has(front, f"short_description: 'A known red variable in M33 is now about 2 magnitudes fainter in K than in any of {len(mg)} measurements from 2003 to 2018'", "short description")
has(front, f"value: '{bright:.1f}-{faint:.1f} in 2003-2018, about {k22:.1f} in August 2022, about {mid} in December 2026'", "summary: K"); has(body, f"The zero point of ordinary red stars would give {k0:.2f}; allowing for the star's own steep spectrum gives {ks[0]:.2f}-{ks[-1]:.2f}.", "K caveat")
u = next(r for r in N if r["source"] == "UHS DR3"); ok(abs(float(u["mjd"]) - 58438) < 1 and bright < float(u["mag"]) < faint, "UHS date and normal brightness"); drift = abs(2.5 * math.log10(fl("2022-24", "F335M", "59810") / fl("2022-24", "F335M", "60326")))
has(body, f"in November 2018 it was still normal (K {float(u['mag']):.1f}). In August 2022 it was already about {k22 - faint:.1f} mag below its earlier range. From then to January 2024 it changed by only {drift:.2f} mag at 3.4 micron, so most of the later fading came after that.", "dates of the fading")
# 3. period: the fits again, on a coarser grid
Sp = rd("spitzer.csv"); B = {"K": ([float(r["mjd"]) for r in N if r["source"] != "UHS DR3"], [float(r["mag"]) for r in N if r["source"] != "UHS DR3"], .10)}; B.update({m: ([float(r["mjd"]) for r in Sp if r["micron"] == m], [float(r["mag"]) for r in Sp if r["micron"] == m], s) for m, s in (("3.6", .08), ("4.5", .10))})
def chi(P, bands, full=False):
    best = (1e9,)
    for i in range(0, 50):
        c = 0; q = {}
        for b in bands:
            t, m, s = B[b]; f = [-math.cos(2 * math.pi * (x / P - i / 50)) for x in t]; fm, mm = sum(f) / len(f), sum(m) / len(m); v = sum((x - fm) ** 2 for x in f); a = max(0, sum((x - fm) * (y - mm) for x, y in zip(f, m)) / v); z = mm - a * fm; c += sum(((y - z - a * x) / s) ** 2 for x, y in zip(f, m)); q[b] = (z, a)
            if c > best[0]: break
        if c < best[0]: best = (c, q)
    return best if full else best[0]
PJ = J("period.json"); R = {}
for nm, bands in (("K", ["K"]), ("Spitzer", ["3.6", "4.5"]), ("all", ["K", "3.6", "4.5"])):
    G = range(690, 1071, 5); X_ = {P: chi(P, bands) for P in G}; b = min(X_, key=X_.get); p = PJ[nm]; nn = sum(len(B[x][0]) for x in bands); dof = nn - 2 - 2 * len(bands); ok_ = [P for P in G if X_[P] < X_[b] + 4 * max(1, X_[b] / dof)]; R[nm] = p
    ok(abs(b - p["period"]) <= 10 and abs(X_[b] - p["chi2"]) < 1.5 and nn == p["points"] and abs(ok_[0] - p["low"]) <= 8 and abs(ok_[-1] - p["high"]) <= 8, f"period fit, {nm}", f"{b} {X_[b]:.1f} {ok_[0]} {ok_[-1]} against {p}")
ok(R["K"]["high"] < R["Spitzer"]["low"], "the two ranges do not overlap"); ok(750 <= R["K"]["low"] <= 830 and 940 <= R["Spitzer"]["high"] <= 970, "rough range 800-960 days")
has(body, f"UKIRT data alone prefer {R['K']['period']:.0f} days ({R['K']['low']:.0f}-{R['K']['high']:.0f}), Spitzer data alone {R['Spitzer']['period']:.0f} days ({R['Spitzer']['low']:.0f}-{R['Spitzer']['high']:.0f}); the ranges do not overlap.", "period caveat"); has(claim, "The star was already known to vary, and our fits give swings of roughly 800-960 days; new is the depth of this fading.", "claim: known variable")
z, a = chi(PJ["all"]["period"], ["K", "3.6", "4.5"], True)[1]["K"]; has(body, f"Its K swing of about {2 * a:.1f} mag and long period look more like a massive, dusty AGB star. There is no spectrum.", "type of star")
# 4. light between 1.5 and 7.6 micron
def light(ep, a, b):
    p = {}
    for r in F:
        if r["epoch"] == ep: p.setdefault(math.log(float(r["micron"])), []).append(float(r["flux_uJy"]))
    x = sorted(p); y = [math.log(sum(p[l]) / len(p[l]) / math.exp(l)) for l in x]; s = 0
    for i in range(1000):
        t = math.log(a) + (i + .5) * math.log(b / a) / 1000; j = max(0, min(len(x) - 2, sum(v <= t for v in x) - 1)); s += math.exp(y[j] + (y[j + 1] - y[j]) * (t - x[j]) / (x[j + 1] - x[j]))
    return s * math.log(b / a) / 1000
fac = light("2022-24", 1.501, 7.639) / light("Dec 2026", 1.501, 7.639); has(body, f"between 1.5 and 7.6 micron it now gives {fac:.1f} times less light than in 2022-24.", "light lost")
# 5. the search
Q = (A / "search.txt").read_text(); g = lambda p: [int(x) for x in re.search(p, Q).groups()]; tot, first = g(r"testable stars in all (\d+)")[0], g(r"first time .*?\) (\d+)")[0]; rows = [l for l in Q.splitlines() if re.match(r"\s*\d+ \d+\.\d+ \d+\.\d+ o00\d V ", l)]; mv = sum("MOVED" in l for l in rows); sat = sum("sat150" in l and "MOVED" not in l for l in rows); rest = [l.split()[0] for l in rows if "MOVED" not in l and "sat150" not in l]
ok(len(rows) == g(r"before the moved test (\d+)")[0] and sorted(rest) == ["10632", "5370"], "class V rows"); has(body, f"We compared {tot:,} bright Hubble stars with Webb images of December 2026; {first:,} had not been tested before. {len(rows)} seemed to vanish: {mv} are foreground stars that had moved, {sat} are very bright stars, still there but with saturated images, and two are red stars that are still visible.", "search counts")
has(front, f"value: 'None of {tot:,} bright Hubble stars in two Webb fields has vanished'", "summary: search"); has(body, f"as one of the two largest fades that were not moving stars among {tot:,} stars.", "selection caveat")
me, two = [re.findall(r"-?\d+\.\d\d(?!\d)", next(l for l in rows if l.split()[0] == r)[34:]) for r in ("10632", "5370")]; f16, d150 = float(me[0]), float(me[4]); has(front, f"value: '{d150:.1f} mag fainter at 1.5 micron than expected from the August 2017 images'", "summary: since Hubble"); ok(d150 >= 2.5 and float(me[5]) >= 2.0, "the star met the fixed cuts of class V")
rec = [float(x) for x in re.findall(r"F(?:200W|335M|444W) MJD.*?relative to neighbours -([\d.]+) mag", (A / "second_star.txt").read_text())]; p2 = next(l for l in rows if l.split()[0] == "5370").split(); has(body, f"The second of these, at {float(p2[1]):.5f} +{float(p2[2]):.5f}, fell by {float(two[4]):.1f} mag after 2017 but has recovered {sum(rec) / 3:.1f} mag since 2022.", "second star")
p1 = next(l for l in rows if l.split()[0] == "10632").split(); has(front, f"  ra_deg: {p1[1]}\n  dec_deg: {p1[2]}\n", "coordinates"); he = PJ["h_aug2017_expected"]; has(body, f"In August 2017 Hubble found the star about {f16 - sum(he) / 2:.0f} mag fainter than the joint fit predicts, so the cycle is not strictly regular.", "Hubble 2017 mismatch"); ok(f16 - he[1] > .6, "Hubble 2017 mismatch is large for every allowed period")
gt = (A / "gates_final.txt").read_text(); m = re.search(r"GATE 4 same star, both tiles: (\d+) stars.*above 0\.6: (\d+)", gt); has(body, f"One of our four checks before the search also failed as written: {m.group(2)} of {m.group(1)} stars seen in both fields differed by more than 0.6 mag. We kept the search and say so here.", "failed check")
# 6. image judge, round 2
key = {k["picture"]: k for k in J("judge_r2_key.json")}; res = {}
for l in (A / "judge_r2_answers.txt").read_text("utf8").splitlines()[1:]:
    q = [x.strip() for x in l.split("|")]; k = key[int(q[0])]; later = "A" if k["A"] == "later" else "B"; res.setdefault(k["kind"], []).append((q[1] == f"{later} fainter", q[1] == "same", q[2], q[3]))
ok(res["star 10632"] == [(True, False, "yes", "yes")] and sum(x[1] for x in res["constant"]) == 8 == len(res["constant"]) and sum(x[0] for x in res["fade 2.15"]) == 3, "image judge, round 2"); has(body, "A judge who did not know which star was which saw it as fainter, point-like and with unchanged neighbours.", "judge sentence"); has(det, "Round 1 failed its control:", "round 1 disclosed")
# details: planted changes and controls, from the logs
ct = (A / "control_final.txt").read_text(); pl = lambda lab, c: (re.search(rf"^{re.escape(lab)}\s+n (\d+)\s+all (\{{.*?\}})", ct, re.M), c); fr = lambda lab, c: 100 * float(re.search(rf"'{c}': ([\d.]+)", pl(lab, c)[0].group(2)).group(1))
has(det, f"{fr('erased', 'V'):.2f}% of erased stars were called vanished, {fr('+2.0', 'F'):.2f}% of 2 mag fades and {fr('-2.0', 'B'):.2f}% of 2 mag brightenings were found; no unchanged star was put in a class ({pl('none', 'V')[0].group(1)} planted).", "planted changes"); ok(all(fr("none", c) == 0 for c in "VFBS"), "no false class")
has(det, "rank test p = " + re.search(r"rank test p = (\S+)", gt).group(1), "known Miras"); g4 = re.search(r"F212N, all brightnesses: (\d+) stars.*?above 0\.6: 0\n.*?both tiles: (\d+) stars, above 0\.6 in both bands: 0", gt, re.S); has(det, f"none did in F212N ({g4.group(1)}) or in both bands ({g4.group(2)}).", "gate 4, other bands")
for ep, a, b in (("2003-07", 1.501, 4.421), ("2022-24", 1.501, 4.421), ("Dec 2026", 1.501, 4.421), ("2022-24", 1.501, 7.639), ("Dec 2026", 1.501, 7.639), ("Dec 2026", .903, 20.795)):
    v = light(ep, a, b) * 1e-29 * 2.998e14 * 4 * math.pi * (0.86 * 3.0857e24) ** 2 / 3.828e33; w = J("light.json")[f"L_{a:.1f}_{b:.1f}_{ep}"]; ok(abs(v / w - 1) < .005 and str(w) in det, f"light {ep} {a}-{b}", f"{v} {w}")
# 7. sentences that carry the claim's limits
for w, s, t in ((claim, "It is still visible at its old place, so it has not vanished.", "not vanished"), (claim, "Part of the 1.5 micron drop may be normal pulsation.", "pulsation share"), (claim, "The cause is open: new dust, an unusually deep minimum or a real loss of light.", "cause open"), (body, "The tests of this star were chosen after we had seen it.", "tests after unblinding"), (body, "Our fixed cuts called it \"vanished\"** (2.5 mag or more at 1.5 micron). It is not: it is seen in all eight Webb filters.", "class V disclosed"),
                (body, "Cooler dust may have: there are no usable earlier data at 10-21 micron.", "cooler dust"), (body, "Where the two filters differ, the numbers are only approximate for so red a star.", "filter caveat"), (body, "We found no report of this fading.", "prior work"), (body, "Not checked: the newest UKIRT table (Alizadeh et al., arXiv 2610.37591, not yet public), the light curve of Hartman et al. (download failed), ADS, TNS and ATel.", "not checked"), (front, "\nclaim_type: measurement\nstatus: candidate\n", "claim type"), (front, "result: 'Known as a variable; no report of this fading found'", "known check"), (claim, "The luminous red variable star 2MASS J01335316+3038389 in the galaxy M33 has faded far below its earlier range.", "claim: first sentence")): has(w, s, t)
ok(len({r["band"] for r in F if r["epoch"] == "Dec 2026"}) == 8, "eight Webb filters"); nx = [x[:4] for v in PJ["next_maximum_if_cycle_goes_on"].values() for x in v]; has(body, f"If the old cycle still runs, the star should brighten again between {min(nx)} and {max(nx)}. If it stays near K {float(mid):.0f}, this is no ordinary minimum.", "prediction")
print(f"{n - bad} PASS, {bad} FAIL"); sys.exit(bad > 0)
