"""Recompute the page's numbers from the attached tables. usage: verify.py <attachments> <entry.md>  (standard library, < 5 s)"""
import csv, json, math, re, subprocess, sys, tempfile
from pathlib import Path
A = Path(sys.argv[1]); page = Path(sys.argv[2]).read_text("utf8"); _, front, body = page.split("---\n", 2); det = (A / "details.md").read_text("utf8"); bad = n = 0
J = lambda f: json.load(open(A / f, encoding="utf8")); rd = lambda f: list(csv.DictReader(open(A / f, encoding="utf8"))); e = lambda v: "%.0e" % v


def ok(c, what, note=""):
    global bad, n
    n += 1; bad += not c; print("PASS" if c else "FAIL", what, "" if c else note)


def has(where, text, what):
    ok(text in where, what, "| expected: " + text[:170])


def gam(x, k):
    return math.exp(-x) * sum(x ** i / math.factorial(i) for i in range(k))


S = {int(s["tic"]): s for s in rd("stars.csv")}; U = [s for s in S.values() if int(s["sectors_used"])]; N = len(U); I = lambda k, T=U: sum(int(s[k]) for s in T)
C = [c for c in J("classes.json") if c["cls"] == "A"]; NB, PX, PT, F, PR = J("neighbours.json"), J("pixels.json"), J("prediction_test.json"), J("followup.json"), J("prediction.json"); nm = lambda t: S[t]["name"]
# search, controls, sensitivity
has(front, f"value: '{N} Gaia-selected Ap candidates outside the Renson catalogue, with no faster TESS data'", "stars searched"); has(front, f"dim: '{I('sectors_used')} QLP light curves; cuts fixed beforehand'", "light curves")
has(det, f"{len(S)} have a TIC match, {N} a usable light curve. {I('sectors_listed', S.values()) - I('sectors_downloaded', S.values())} of {I('sectors_listed', S.values())} expected light curves", "coverage")
ok(all(sum(int(s[k]) > 0 for s in U) <= 1 for k in ("null1_fast", "null2_fast")), "gate 2: at most 1 shuffled detection per pass"); has(front, f"shuffled data: {sum(int(s['null1_fast']) > 0 for s in U)} and {sum(int(s['null2_fast']) > 0 for s in U)} detections in {N} stars", "shuffled data")
pc = [round(100 * I(k) / N) for k in ("found40", "found80", "found160")]; has(front, f"'{pc[0]}%, {pc[1]}% and {pc[2]}% of injected signals of 40, 80 and 160 ppm detected'", "sensitivity")
g = [l for l in (A / "gate1.txt").read_text().splitlines() if " sectors " in l]; t = [l for l in g if " testable " in l]; rec = sum("RECOVERED" in l for l in t)
has(front, f"'{rec} of {len(t)} testable known roAp stars recovered ({len(g)} tried)'", "controls"); ok(rec >= 6, "gate 1 needed 6 of 10")
# frozen rules, recomputed here from classes, pixels and neighbours
claim = {}
for c in C:
    k, f = c["tic"], c["f"]; q = next(x for x in NB[str(k)]["freqs"] if abs(x["f"] - f) < .005); off = math.hypot(*q["mean_offset_arcsec"])
    riv = [b for b in q["neighbours"] if b["needed_fraction"] < 1 and (b["dG"] < 0 or b["sigma"] <= q["target_sigma"])]
    good_px = [r for r in PX[str(k)]["sectors"] if "freqs" in r]; pp = next(v["p"] for v in PX[str(k)]["combined"] if abs(v["f"] - f) < .005)
    z = -sum(math.log(v) if v > 0 else -745 for v in c["per_sector_p"]); ok(gam(z, len(c["per_sector_p"])) <= c["p"] * 1.0001 + 1e-300 and c["p"] < 1e-8 and c["p_without_best"] < 1e-3 and len(c["sectors"]) >= 2, f"search and repeat cuts {k} {f}")
    ds = f >= 100 or not c["slow"]; pred = str(k) not in PR or not PT[str(k)]["combined"] or all(v["p"] < 1e-3 for v in PT[str(k)]["combined"])
    claim.setdefault(k, []).append((f, off <= 21 and not riv and pp < 1e-3 and len(good_px) >= 2 and ds and pred, off, q))
OK = {k for k, v in claim.items() if any(x[1] for x in v)}; ok(len(OK) == 7, "seven stars pass the frozen rules", str(sorted(OK)))
for k in OK:
    has(front, f"- '{nm(k)} (TIC {k})'", "identifier " + str(k))
for k in set(claim) - OK:
    ok(nm(k) in body.split("## Not claimed")[1].split("## Prior")[0], "listed as not claimed: " + nm(k))
for k, v in claim.items():
    for f, p, off, q in v:
        has(det, f"| {nm(k)} | {f:.2f} | ", "details row " + str(k)); has(det, f" | {round(off, 1)} ± {q['err_arcsec']} | {q['target_sigma']} | ", f"offset {k} {f}")
        ok(det.split(f"| {nm(k)} | {f:.2f} | ")[1].split("\n")[0].rstrip().endswith("| yes |" if p and k in OK else "| no |"), f"claimed flag {k} {f}")
# claim sentence
LEAD = 82682307; L = sorted(f for f, p, *_ in claim[LEAD] if p); six = [f for k in OK - {LEAD} for f, p, *_ in claim[k] if p]
has(front, f"{nm(LEAD)} (TIC {LEAD}), a published Ap star, pulsates at {len(L)} frequencies between {L[0]:.1f} and {L[-1]:.1f} cycles per day (periods {1440 / L[-1]:.1f}-{1440 / L[0]:.1f} min)", "claim, lead"); ok(re.search("Si|Sr|Cr|Eu|p", S[LEAD]["published_type"]) is not None, "lead has a peculiar type")
has(front, f"Six more stars are rapidly pulsating photometric Ap candidates ({min(six):.1f}-{max(six):.1f} per day)", "claim, six"); ok(all(not re.search("Si|Sr|Cr|Eu|p", S[k]["published_type"]) for k in OK - {LEAD}), "the six have no peculiar type")
ix = [float(S[k]["index_5200_mmag"]) for k in OK - {LEAD}]; has(front, f"their 5200 A index lies only {min(ix):.0f}-{max(ix):.0f} mmag above normal stars", "index range")
und = [k for k in OK if F[str(k)]["alias"]["verdict"] != "f"]; has(front, f"that is open for {len(und)} of the 7 stars", "alias count"); ok(all(F[str(k)]["alias"]["verdict"] in ("f", "432-f", "undecided") for k in OK), "alias verdicts")
for k in OK:
    a = F[str(k)]["alias"]; x, (p1, _, p2), (q1, _, q2) = a["dlnL"], a["planted_f"], a["planted_alias"]; v = "f" if p1 <= x <= p2 and not q1 <= x <= q2 else "432-f" if q1 <= x <= q2 and not p1 <= x <= p2 else "undecided"; ok(v == a["verdict"], "alias rule " + str(k))
# table rows
for k in OK:
    m = max((c for c in C if c["tic"] == k and any(abs(c["f"] - f) < .005 and p for f, p, *_ in claim[k])), key=lambda c: c["amp_ppm"]); ps = "below 1e-300" if m["p"] == 0 else e(m["p"])
    has(body, f"| {nm(k)} (TIC {k}) | {S[k]['published_type'] or 'none'} | {S[k]['index_5200_mmag']} | {S[k]['Tmag']} | {', '.join(f'{f:.2f}' for f, p, *_ in sorted(claim[k]) if p)} | {1440 / m['f']:.1f} | {1440 / (432 - m['f']):.1f} | {m['amp_ppm']:.0f} | {', '.join(map(str, m['sectors']))} | {ps} |", "table row " + str(k))
    ok(not any(10 <= q[0] < 60 for q in m["slow"]), "no slow pulsation " + str(k))
# evidence and caveats
lad = sorted(next(p["f"] for p in F[str(LEAD)]["peaks"] if abs(p["f"] - c["f"]) < .02) for c in C if c["tic"] == LEAD); st = [b - a for a, b in zip(lad, lad[1:])]
has(body, f"steps of {', '.join(f'{x:.2f}' for x in st)} per day", "ladder"); ok(all(st[i] < st[i + 1] for i in range(0, len(st) - 1, 2)) and all(st[i] > st[i + 1] for i in range(1, len(st) - 1, 2)), "steps alternate")
sb = next(r for r in rd("nss.csv") if r["tic"] == str(LEAD) and r["solution_type"] == "SB1"); has(body, f"Gaia DR4 gives a {float(sb['period']):.1f}-day orbit (significance {float(sb['significance']):.1f})", "lead binary")
q = next(x for x in NB[str(LEAD)]["freqs"] if abs(x["f"] - 117.44) < .005); has(body, f"Its main signal lies {round(math.hypot(*q['mean_offset_arcsec']), 1)} arcsec from the star (error {q['err_arcsec']})", "lead offset")
for t, ex in PT.items():
    if not ex["combined"]:
        ok(all("no starlight" in s.get("note", "") for s in ex["sectors"]), "no starlight " + t)
p239 = PT["233273543"]["combined"][0]["p"]; has(body, f"absent from three unused sectors (p = {p239:.2f})", "failed prediction"); ok(p239 > 1e-3, "prediction failed")
has(body, f"did pass its prediction test (p = {e(PT['358406226']['combined'][0]['p'])})", "passed prediction, not claimed"); ok(PT["358406226"]["combined"][0]["p"] < 1e-3, "that prediction really passed")
# the whole text, rebuilt from the same tables
u = re.search(r"^Code and history: (https://github\.com/lbillings-pixel/skydex/tree/[0-9a-f]{40}/\S+)$", body, re.M); h = re.search(r"\(commit ([0-9a-f]{40})\)", body).group(1); sim = "unread" if "SIMBAD's reference lists could not be read" in front else "read"
with tempfile.TemporaryDirectory() as d:
    a, b = Path(d) / "e.md", Path(d) / "d.md"; subprocess.run([sys.executable, "-I", "-X", "utf8", str(A / "make_page.py"), str(A), u.group(1) if u else "-", h, sim, str(a), str(b)], check=True, stdout=subprocess.DEVNULL)
    ok(a.read_text("utf8") == page, "whole page equals its rebuild from the tables"); ok(b.read_text("utf8") == det, "details.md equals its rebuild")
print(f"{n - bad} PASS, {bad} FAIL"); sys.exit(bool(bad))
