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
ok(not [l for l in front.splitlines() if re.match(r"\s*\w+: '.*'$", l) and "'" in re.match(r"\s*\w+: '(.*)'$", l).group(1).replace("''", "")], "front matter: no unescaped quote inside a single-quoted value (YAML)")
has(front, f"value: '{N} Gaia-selected Ap candidates outside the Renson catalogue, with no faster TESS data'", "stars searched"); has(front, f"dim: '{I('sectors_used')} QLP light curves; cuts fixed beforehand'", "light curves")
has(det, f"{len(S)} have a TIC match, {N} a usable light curve. {I('sectors_listed', S.values()) - I('sectors_downloaded', S.values())} of {I('sectors_listed', S.values())} expected light curves", "coverage")
ok(all(sum(int(s[k]) > 0 for s in U) <= 1 for k in ("null1_fast", "null2_fast")), "gate 2: at most 1 shuffled detection per pass"); has(front, f"shuffled data: {sum(int(s['null1_fast']) > 0 for s in U)} and {sum(int(s['null2_fast']) > 0 for s in U)} detections in {N} stars", "shuffled data")
rc = {}
for a, k in (("40", "found40"), ("80", "found80"), ("160", "found160")):
    R = [r for r in J(f"s_inj{a}.json") if r["n"]]; fo = lambda r: r["truth"][0] if r["truth"][0] < 216 else 432 - r["truth"][0]; h = [next((q for q in r["peaks"] if abs(q["f"] - fo(r)) <= .05), None) for r in R]
    rc[a] = (len(R), sum(q is not None for q in h), sum(q is not None and r["n"] >= 2 and q["p_without_best"] is not None and q["p_without_best"] < 1e-3 for r, q in zip(R, h))); ok(rc[a][0] == N and rc[a][1] == I(k), f"injections {a} ppm agree with stars.csv")
has(front, f"value: '{', '.join(str(round(100 * rc[a][2] / rc[a][0])) + '%' for a in ('40', '80', '160'))} of injected signals of 40, 80 and 160 ppm passed the repeat test'", "sensitivity, repeat")
has(front, f"dim: 'detected at least once: {', '.join(str(round(100 * rc[a][1] / rc[a][0])) + '%' for a in ('40', '80', '160'))}'", "sensitivity, single")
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
cl_ = front.split("\nclaim: ")[1].split("\n")[0]; ok(all(f"{nm(k)} {S[k]['published_type']}" in cl_ for k in OK - {LEAD} if S[k]["published_type"]) and "5.9 mmag" in cl_, "prereg: ordinary types and the 5.9 mmag scatter stated in the claim")
RS = J("rolo_search.json"); ok(set(RS["stars"]) == {str(k) for k in OK} and not any(any(v.values()) for v in RS["stars"].values()) and not any(RS["freqs"].values()), "Rolo full text: none of the seven, no frequency")
has(body, "Their full text names none of these seven and gives no target list.", "Rolo sentence"); has(body, f"the full texts of {len(RS['full_texts_read'])} roAp papers", "papers read")
ix = [float(S[k]["index_5200_mmag"]) for k in OK - {LEAD}]; has(front, f"their 5200 A index lies only {min(ix):.0f}-{max(ix):.0f} mmag above normal stars", "index range")
AL = J("alias2.json"); V = {}
for k in OK:
    a = AL[str(k)]; x, p1, p2, q1, q2 = a["dlnL"], min(a["planted_f"]), max(a["planted_f"]), min(a["planted_alias"]), max(a["planted_alias"]); V[k] = "f" if p1 <= x <= p2 and not q1 <= x <= q2 else "432-f" if q1 <= x <= q2 and not p1 <= x <= p2 else "undecided"
    ok(V[k] == a["verdict"] and len(a["planted_f"]) == len(a["planted_alias"]) == 20, "alias rule, 20 sets " + str(k))
wk = [k for k in OK if V[k] == "f" and min(AL[str(k)]["planted_f"]) <= max(AL[str(k)]["planted_alias"])]
has(front, "a test with planted signals favours f " + ("for all seven" if all(v == "f" for v in V.values()) else f"for {sum(v == 'f' for v in V.values())} of the 7 stars") + (f", weakly for {len(wk)}." if wk else "."), "alias claim")
ok(abs(2 / 3.710 - (sorted(f for f, p, *_ in claim[372047247] if p)[2] - sorted(f for f, p, *_ in claim[372047247] if p)[1])) < .01, "BD+35 4696 step equals twice the orbital frequency")
# positions from the star image (A5): floor solved again from the control points, every claimed frequency passes with each floor
P2 = J("pos2.json"); cp = P2["controls"]["points"]; chi = lambda s: sum((x * x + y * y) / (e * e + s * s) for x, y, e, _ in cp); lo, hi = 0.0, 60.0
for _ in range(60):
    mid = (lo + hi) / 2; lo, hi = (mid, hi) if chi(mid) > 2 * len(cp) else (lo, mid)
ok(abs(hi - P2["controls"]["floor_arcsec"]) < .01 and len(cp) == P2["controls"]["n_points"], "position floor from controls", str(hi))
for k in OK:
    for f, p, *_ in claim[k]:
        if p:
            r = next(x for x in P2["stars"] if x["tic"] == k and abs(x["f"] - f) < .005)
            for nmf, fl in r["floors"].items():
                w = [1 / (e * e + fl["floor"] ** 2) for _, _, e, _ in r["per_sector"]]; m = [sum(wi * s[i] for wi, s in zip(w, r["per_sector"])) / sum(w) for i in (0, 1)]
                ok(abs(math.hypot(*m) - fl["offset_arcsec"]) < .15 and fl["within_21arcsec"] and fl["no_rival"] and math.hypot(*m) <= 21, f"A5 position {k} {f} {nmf}")
# table rows
for k in OK:
    m = max((c for c in C if c["tic"] == k and any(abs(c["f"] - f) < .005 and p for f, p, *_ in claim[k])), key=lambda c: c["amp_ppm"]); ps = "below 1e-300" if m["p"] == 0 else e(m["p"])
    has(body, f"| {nm(k)} (TIC {k}) | {S[k]['published_type'] or 'none'} | {S[k]['index_5200_mmag']} | {S[k]['Tmag']} | {', '.join(f'{f:.2f}' for f, p, *_ in sorted(claim[k]) if p)} | {1440 / m['f']:.1f} | {1440 / (432 - m['f']):.1f} | {m['amp_ppm']:.0f} | {', '.join(map(str, m['sectors']))} | {ps} |", "table row " + str(k))
    ok(not any(10 <= q[0] < 60 for q in m["slow"]), "no slow pulsation " + str(k))
# evidence and caveats
lad = sorted(next(p["f"] for p in F[str(LEAD)]["peaks"] if abs(p["f"] - c["f"]) < .02) for c in C if c["tic"] == LEAD); st = [b - a for a, b in zip(lad, lad[1:])]
has(body, f"steps of {', '.join(f'{x:.2f}' for x in st)} per day", "ladder"); ok(all(st[i] < st[i + 1] for i in range(0, len(st) - 1, 2)) and all(st[i] > st[i + 1] for i in range(1, len(st) - 1, 2)), "steps alternate")
sb = next(r for r in rd("nss.csv") if r["tic"] == str(LEAD) and r["solution_type"] == "SB1"); has(body, f"Gaia DR4 gives a {float(sb['period']):.1f}-day orbit (significance {float(sb['significance']):.1f})", "lead binary")
mf = max((c for c in C if c["tic"] == LEAD and any(abs(c["f"] - f) < .005 and p for f, p, *_ in claim[LEAD])), key=lambda c: c["amp_ppm"])["f"]; q = next(x for x in P2["stars"] if x["tic"] == LEAD and abs(x["f"] - mf) < .005)["floors"]["fit"]
has(body, f"Its main signal lies {q['offset_arcsec']} arcsec from the star's image (error {q['err_arcsec']} per axis)", "lead offset")
for t, ex in PT.items():
    if not ex["combined"]:
        ok(all("no starlight" in s.get("note", "") for s in ex["sectors"]), "no starlight " + t)
p239 = PT["233273543"]["combined"][0]["p"]; has(body, f"absent from three unused sectors (p = {p239:.2f})", "failed prediction"); ok(p239 > 1e-3, "prediction failed")
has(body, f"did pass its prediction test (p = {e(PT['358406226']['combined'][0]['p'])})", "passed prediction, not claimed"); ok(PT["358406226"]["combined"][0]["p"] < 1e-3, "that prediction really passed")
# the whole text, rebuilt from the same tables
u = re.search(r"^Code and history: (https://github\.com/lbillings-pixel/skydex/tree/[0-9a-f]{40}/\S+)$", body, re.M); h = re.search(r"\(commit ([0-9a-f]{40})\)", body).group(1); sim = "unread" if "The reference lists in SIMBAD could not be read" in front else "partial" if "The reference lists in SIMBAD could be read only for" in front else "read"
if sim != "unread":
    SR = J("simbad_refs.json"); ok(SR["control"]["n"] == int(SR["control"]["nbref"]) > 0, "SIMBAD control complete")
    ok(sum(isinstance(v, dict) and len(v["refs"]) == int(v["nbref"]) for k, v in SR.items() if k != "control") == (1 if sim == "partial" else 7), "SIMBAD lists complete for the stars the page says were read")
with tempfile.TemporaryDirectory() as d:
    a, b = Path(d) / "e.md", Path(d) / "d.md"; subprocess.run([sys.executable, "-I", "-X", "utf8", str(A / "make_page.py"), str(A), u.group(1) if u else "-", h, sim, str(a), str(b)], check=True, stdout=subprocess.DEVNULL)
    ok(a.read_text("utf8") == page, "whole page equals its rebuild from the tables"); ok(b.read_text("utf8") == det, "details.md equals its rebuild")
print(f"{n - bad} PASS, {bad} FAIL"); sys.exit(bool(bad))
