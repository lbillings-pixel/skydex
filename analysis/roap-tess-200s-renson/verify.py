"""Recompute the page's numbers from the attached tables. usage: verify.py <attachments> <entry.md>  (standard library)"""
import csv, json, math, re, subprocess, sys, tempfile
from pathlib import Path
A = Path(sys.argv[1]); page = Path(sys.argv[2]).read_text("utf8"); _, front, body = page.split("---\n", 2); det = (A / "details.md").read_text("utf8"); bad = n = 0
J = lambda f: json.load(open(A / f, encoding="utf8")); rd = lambda f: list(csv.DictReader(open(A / f, encoding="utf8"))); e = lambda v: "%.0e" % v


def ok(cond, what, note=""):
    global bad, n
    n += 1; bad += not cond; print("PASS" if cond else "FAIL", what, "" if cond else note)


def has(where, text, what):
    ok(text in where, what, "| expected: " + text[:170])


def gam(x, k):  # survival function of Gamma(k), integer k
    return math.exp(-x) * sum(x ** i / math.factorial(i) for i in range(k))


S = rd("stars.csv"); R = [s for s in S if int(s["sectors_used"])]; C = rd("candidates.csv"); cl = J("classes.json"); nb = J("neighbours.json"); al = J("alias.json"); L = J("sidelobes.json"); TR = J("triplet.json"); px = J("pixels.json"); pr = J("prediction.json")["190600952"]["combined"]
I = lambda k, T=S: sum(int(s[k]) for s in T); N = len(R); hy = lambda b: math.hypot(*b["east_north"]); OUT = "170902706"
# search, controls, sensitivity, prediction
has(front, f"{N} Ap stars with 200-second light curves and no faster TESS data; {sum(s['cool'] == '1' for s in R)} of type Sr, Cr or Eu", "stars searched")
has(front, f"'{I('sectors_used')} QLP light curves; cuts fixed beforehand'", "light curves searched")
has(det, f"{I('sectors_listed') - I('sectors_downloaded')} of {I('sectors_listed')} expected light curves were not available; {I('sectors_downloaded') - I('sectors_used')} more had under 2,000 usable points", "light curves missing")
has(front, f"shuffled data: {sum(int(s['null1_fast']) > 0 for s in R)} and {sum(int(s['null2_fast']) > 0 for s in R)} detections in {N} stars", "shuffled data")
co = [round(100 * I(k, R) / N) for k in ("found40", "found80", "found160")]
has(front, f"{co[0]}%, {co[1]}% and {co[2]}% of injected signals of 40, 80 and 160 ppm detected", "sensitivity")
rows = [l for l in (A / "gate1.txt").read_text().splitlines() if " sectors " in l]; t = [l for l in rows if " testable " in l]; rec = sum("RECOVERED" in l for l in t); pre = re.search(rf"first version: (\d+) of {len(t)} testable", (A / "prereg.md").read_text("utf8")).group(1)
has(front, f"{rec} of {len(t)} testable ones recovered", "controls"); has(det, f"{len(rows)} known roAp stars from Holdsworth et al. 2021 had data. In {len(t)} the pulsation should exceed five times the noise; {rec} were recovered ({pre} before amendment A2)", "controls, details")
P = {c["f"]: c["p"] for c in pr}; has(front, f"'p = {e(P[121.53])} and {e(P[128.53])}'", "prediction"); has(body, f"Both are there (p = {e(P[121.53])} and {e(P[128.53])}).", "prediction, body")
# one block per detection: cut, repeat, table rows, position rule
nu, passes = [], {}
for c in C:
    k, f0 = c["tic"], float(c["f"]); q = next(q for q in cl if str(q["tic"]) == k and abs(q["f"] - f0) < .02); a = next(x for x in al[k]["freqs"] if abs(x["f"]["mean"] - f0) < .01)["f"]; f = a["mean"]; o = next(x for x in nb[k]["freqs"] if abs(x["f"] - f) < .02); lab = f"{k} {f:.2f}"
    z = -sum(math.log(v) if v > 0 else -745 for v in q["per_sector_p"])
    ok(q["cls"] == "A" and gam(z, len(q["per_sector_p"])) <= q["p"] * 1.0001 and q["p"] < 1e-8 and q["p_without_best"] < 1e-3, "search cut and repeat cut " + lab)
    tri = k in TR and abs(abs(TR[k]["centre"] - f) - TR[k]["spacing"]) < .02; v = TR[k]["centre"] if tri else f; sec = ", ".join(map(str, q["sectors"]))
    off = math.hypot(*o["mean_offset_arcsec"]); ts = off / o["err_arcsec"]; riv = [b for b in o["neighbours"] if b["needed_fraction"] < 1]; near = min(riv, key=lambda b: b["sigma"], default=None)
    good = off < 21 and (near is None or near["sigma"] > o["target_sigma"]); passes.setdefault(k, {})[f"{f:.2f}"] = good
    rv = "none" if near is None else f"{near['sigma']} (needs {100 * near['needed_fraction']:.1f}%)"; ok(abs(ts - o["target_sigma"]) < .06 * max(ts, 2), "offset over error " + lab)
    has(det, f"| {c['star']} | {f:.2f} | {f:.4f} | {e(q['p'])} | {q['p_without_best']:.1e} | {a['chi2']} / {a['dof']} | {round(off, 1)} ± {o['err_arcsec']} | {o['target_sigma']} | {rv} |", "details row " + lab)
    s = next(s for s in S if s["tic"] == k); ok(abs(float(s["Tmag"]) - float(c["Tmag"])) < .0051, "Tmag " + lab)
    if k != OUT:
        nu.append(v); has(body, f"| {c['star']} ({c['other']}) | {c['sp']}{c['doubt']} | {c['Tmag']} | {v:.2f}{'*' if tri else ''} | {1440 / v:.1f} | {1440 / (432 - v):.1f} | {round(q['amp_ppm'])} | {sec} | {e(q['p'])} |", "table row " + lab)
    else:
        has(body, f"HD 161755 shows a similar signal at {f:.2f} per day (p = {e(q['p'])}), but a faint neighbour fits its position as well as the star does.", "HD 161755 note")
ok({k for k, d in passes.items() if any(d.values())} == {c["tic"] for c in C} - {OUT}, "position rule: every claimed star passes on at least one frequency, HD 161755 on none", str(passes))
fails = [f for d in passes.values() for f, g in d.items() if not g]; has(det, f"The rule fails for {fails[-1] if fails[0] == '126.94' else fails[0]} (TIC 190600952) and 126.94 (HD 161755).", "position rule, details"); ok(sorted(fails) == ["121.53", "126.94"], "position rule fails for two signals only", str(fails))
# claim
K = [c for c in C if c["tic"] != OUT]; D = list(dict.fromkeys(c["star"] for c in K if c["doubt"])); own = [int(s) for c in K for s in c["sectors"].split()]
has(front, f"Three catalogued magnetic-type (Ap) stars show rapid pulsation at {min(nu):.1f}-{max(nu):.1f} cycles per day (periods {1440 / max(nu):.1f}-{1440 / min(nu):.1f} min) in TESS 200-second data, repeated in two or more sectors, and are new candidate rapidly oscillating Ap (roAp) stars. At this cadence each true period could instead be {1440 / (432 - min(nu)):.1f}-{1440 / (432 - max(nu)):.1f} min.", "claim")
ok(len({c["star"] for c in K}) == 3 and all(len(c["sectors"].split()) > 1 for c in K), "three stars, two or more sectors each"); has(front, f"The Renson & Manfroid (2009) Ap catalogue marks {('no', 'one', 'two', 'three')[len(D)]} ({', '.join(D)}) as doubtful", "doubtful types"); has(front, f"({min(own)}-{max(own)} for the three stars)", "sectors of the three stars")
# triplets and side lobes
for k, w in (("149850524", "three peaks {:.3f} per day apart match the star's {:.1f}-day slow variation"), ("429182005", "a weaker triplet, spaced {:.3f} per day, matches its {:.2f}-day variation")):
    T = TR[k]; per = al[k]["rotation"]["P_days"]; has(body, w.format(T["spacing"], per), "triplet " + k); ok(abs(T["spacing"] - 1 / per) < .003, "spacing equals slow frequency " + k); ok(abs(T["frot"] - 1 / per) < .0002, "slow frequency " + k)
    has(det, f"| {T['centre']:.3f} | {T['spacing']:.3f} | {T['frot']:.3f} | {', '.join(e(v) for v in T['p_lobes'])} |", "triplet row " + k)
    c = next(c for c in C if c["tic"] == k and abs(abs(T["centre"] - float(c["f"])) - T["spacing"]) < .02); sk = f"{k}:{float(c['f']):.2f}"
    for i, v in enumerate(T["p_lobes"]):  # against the powers measured by sidelobes.py (6% in log p: slightly different windows)
        fl = T["centre"] + (i - 1) * T["spacing"]; w2 = [gam(l["power"], int(c["n_sectors"])) for l in L[sk]["lobes"].values() if abs(l["f"] - fl) < .02] or [float(c["p_search"])]
        ok(abs(math.log(v) / math.log(w2[0]) - 1) < .06, f"triplet p {k} {i}", f"{e(v)} {e(w2[0])}")
with_lobes = sorted(k.split(":")[1] for k, v in L.items() if min(x["chance"] for x in v["lobes"].values()) < .01); ok(with_lobes == ["130.43", "143.37"] and len(L) == 6, "only two signals have side lobes below 1%", str(with_lobes))
# caveats
G = {r["source_id"]: r for r in rd("gaia.csv")}["3480951181000317952"]; NS = {r["tic"]: r for r in rd("nss.csv")}; per = al["429182005"]["rotation"]["P_days"]; v = float(G["vsini_esphs"]); F = lambda t, k: float(NS[t][k])
has(body, f"line broadening ({v:.0f} km/s) with a {per:.2f}-day rotation would need an implausible {v * per / 50.6:.0f} solar radii", "HD 102812 radius"); has(det, f"velocities span {float(G['rv_amplitude_robust']):.0f} km/s (peak to peak", "HD 102812 velocities")
has(det, f"poorly constrained orbit of {F('429182005', 'period'):.0f} ± {F('429182005', 'period_error'):.0f} days (significance {F('429182005', 'significance'):.1f})", "HD 102812 orbit"); has(det, f"Gaia DR4 orbit of {F(OUT, 'period'):.0f} ± {F(OUT, 'period_error'):.0f} days", "HD 161755 orbit"); has(body, f"accelerated motion (significance {F('190600952', 'significance'):.0f})", "TIC 190600952 companion")
b = min((b for b in nb["190600952"]["freqs"][0]["neighbours"] if b["needed_fraction"] < 1), key=lambda b: b["sigma"]); has(body, f"a star {hy(b):.1f} arcsec away fits the 121.53 signal better than the target does, but not the 128.53 signal", "TIC 190600952 neighbour")
H = nb[OUT]["freqs"][0]["neighbours"]; has(det, f"{sum(hy(b) < 10 for b in H)} faint Gaia stars within 10 arcsec, {sum(hy(b) < 10 and b['needed_fraction'] < .5 for b in H)} of which", "HD 161755 neighbours")
has(body, f"the signal lies {TR['position']['radial']} arcsec from the star (error {TR['position']['err_per_axis']} per axis", "TIC 149850524 offset"); ok(abs(math.hypot(*TR["position"]["east_north"]) - TR["position"]["radial"]) < .11, "offset from its components"); ok(all(hy(b) > 10 for b in nb["149850524"]["freqs"][0]["neighbours"]), "no Gaia source within 10 arcsec of TIC 149850524")
has(det, f"HD 196470, failed (p = {px['411247704']['combined'][0]['p']:.2f})", "failed control"); q = {s["sector"]: round(f["amp_ppm"]) for s in px["190600952"]["sectors"] for f in s["freqs"] if f["f"] == 128.53}; has(det, f"{', '.join(map(str, q.values()))} ppm in our pixel photometry of sectors {', '.join(map(str, q))}.", "strength of 128.53")
pc = J("pixel_controls.json"); ok(len(pc) == 3 and all(v["combined"][0]["p"] < 1e-3 for v in pc.values()), "three replacement controls")
# every sentence: rebuild both files from the same tables and compare (only the history link is taken from the page)
u = re.search(r"^Code and history: (https://github\.com/lbillings-pixel/skydex/tree/[0-9a-f]{40}/\S+)$", body, re.M)
with tempfile.TemporaryDirectory() as d:
    q, r = Path(d) / "e.md", Path(d) / "d.md"; subprocess.run([sys.executable, "-I", "-X", "utf8", str(A / "make_page.py"), str(A), u.group(1) if u else "-", "56f430d492ef29558ca907ef6117567d61bd735c", str(q), str(r)], check=True, stdout=subprocess.DEVNULL)
    ok(q.read_text("utf8") == page, "whole page equals the page rebuilt from the tables"); ok(r.read_text("utf8") == det, "details.md equals its rebuild")
print(f"{n - bad} PASS, {bad} FAIL"); sys.exit(bool(bad))
