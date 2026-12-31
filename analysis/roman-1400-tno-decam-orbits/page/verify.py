"""Recompute every number of the page from the tables beside this file (standard library only) and compare the page with them word for word. The rules are applied again to the stored measurements; the images are not read.
usage: python verify.py [entry.md] [--write]     --write fills template.md into entry.md instead of comparing"""
import csv, datetime, json, math, re, sys
from pathlib import Path
H = Path(__file__).resolve().parent; bad = []; ARG = [a for a in sys.argv[1:] if not a.startswith("--")]
def table(n): return list(csv.DictReader(open(H / n, encoding="utf8")))
def J(n): return json.loads((H / n).read_text("utf8"))
def check(what, ok): print("PASS" if ok else "FAIL", what); bad.append(what) if not ok else None
sh = lambda i: i.replace("R1400-", ""); F = float; med = lambda v: (sorted(v)[(len(v) - 1) // 2] + sorted(v)[len(v) // 2]) / 2
def names(v): v = [sh(i) for i in v]; return v[0] if len(v) == 1 else ", ".join(v[:-1]) + " and " + v[-1]
def ls(v): return ", ".join(v[:-1]) + " and " + v[-1]
def quantile(v, q): v = sorted(v); x = q * (len(v) - 1); k = min(int(x), len(v) - 2); return v[k] + (x - k) * (v[k + 1] - v[k])
def upper95(k):
    """largest Poisson mean that still gives k or fewer in 5 per cent of cases"""
    lo, hi = 0., 60.
    for _ in range(80): m = (lo + hi) / 2; t = s = math.exp(-m); s += sum(t := t * m / j for j in range(1, k + 1)); lo, hi = (m, hi) if s > .05 else (lo, m)
    return lo
# --- the rules (prereg.md: sections "Step 2" and "Step 3", A4, A7, A17, A19)
P = table("peaks.csv"); S = table("searches.csv"); ids = sorted({r["id"] for r in S}); NC = 23
def passes(r, T):
    a, b, u, v = (F(r[k]) for k in ("amp25", "amp24", "info25", "info24")); A = (a * u + b * v) / (u + v); colour = sum(r[f"{f}_num"] != "" and F(r[f"{f}_num"]) / math.sqrt(max(F(r[f"{f}_den"]), 1e-9)) > 1.5 for f in "gri")
    return F(r["s24"]) >= T and min(int(r["nights25"]), int(r["nights24"])) >= 5 and int(r["positive25"]) >= .7 * int(r["nights25"]) and int(r["positive24"]) >= .7 * int(r["nights24"]) and colour >= 2 and F(r["s24_without_best_night"]) > .7 * T and .4 * 10**-.2 <= A <= 2.5 * 10**.2 and F(r["roman"]) <= 3
def counted(way, r): return r["kind"] == "shift" if way == "registered" else r["kind"] == "shift_a17" or (r["kind"] == "shift" and abs(F(r["value"])) >= 40)
def linked_searches(way, T): return len({(r["id"], r["kind"], r["value"]) for r in P if counted(way, r) and passes(r, T)})
n_shift = {w: sum(counted(w, r) for r in S) for w in ("registered", "A17")}; check("1,530 shifted searches count under each limit", set(n_shift.values()) == {1530}); LIM = {}
for w, first in (("registered", 10.0), ("A17", 9.4)): k0, k1 = linked_searches(w, first), linked_searches(w, first - .1); LIM[w] = first; check(f"{w} limit {first} is the lowest that allows at most 0.05 false links ({k0} at it, {k1} just below)", k0 == 0 and NC * upper95(k0) / 1530 <= .05 < NC * upper95(k1) / 1530)
T25 = {i: quantile([F(r["best_2025"]) for r in S if r["id"] == i and r["kind"] == "shift"], .9) for i in ids}; V = {}
for i in ids:
    own = [r for r in P if r["id"] == i and r["kind"] == "own"]; V[i] = {}
    for w, T in LIM.items():
        g = sorted((r for r in own if passes(r, T)), key=lambda r: -(F(r["s25"]) ** 2 + F(r["s24"]) ** 2)); lead = len(g) == 1 or (len(g) > 1 and F(g[0]["s25"]) ** 2 + F(g[0]["s24"]) ** 2 - F(g[1]["s25"]) ** 2 - F(g[1]["s24"]) ** 2 >= 9)
        V[i][w] = (None, "not linked") if not g else (g[0], ("linked" if F(g[0]["s25"]) >= T25[i] else "possible") if lead else "ambiguous")
acc = [i for i in ids if V[i]["A17"][1] == "linked"]; both = [i for i in acc if V[i]["registered"][1] == "linked"]; one = [i for i in acc if i not in both]; poss = [i for i in ids if i not in acc and "possible" in (V[i]["A17"][1], V[i]["registered"][1])]; nl = [i for i in ids if i not in acc and i not in poss]
check(f"{len(ids)} tested, {len(acc)} linked, {len(both)} under both limits, possible: {names(poss)}", (len(ids), len(acc), len(both)) == (17, 10, 8)); link = {i: V[i]["A17"][0] for i in acc}
# --- shuffled nights (A22)
X, Y = J("shuffle25.json"), J("shufflewho.json"); sf = [r for r in S if r["kind"] == "shuffle"]; reach = lambda k: sum(F(r["best_2025"]) >= T25[r["id"]] for r in S if r["kind"] == k); check("shuffled searches that reach the chance level in 2025", (len(sf), reach("shuffle"), reach("shift")) == (X["searches"], X["reach_T25"], X["shifted_reach_T25"]))
def logc(n, k): return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
a, n, c, m = X["reach_T25"], X["searches"], X["shifted_reach_T25"], X["shifted_searches"]; p = sum(math.exp(logc(n, x) + logc(m, a + c - x) - logc(n + m, a + c)) for x in range(a, min(n, a + c) + 1)); check(f"they agree with the shifted ones (p {p:.2f})", abs(p - X["p_one_sided"]) < 1e-6 and p > .01); false = {}
for w, key in (("registered", "shifts15"), ("A17", "A17")):
    got = {(r["id"], r["value"]) for r in P if r["kind"] == "shuffle" and passes(r, LIM[w])}; k = [(t["id"], str(z["order"]), z) for t in X["targets"] for z in t["kept"] if z["way"] == key]; fl = [z for _, _, z in k if "ambiguous" not in z and not z["on_object"]]; false[w] = len(fl); good = {(i, v) for i, v, _ in k} == got and not any(z["a19"] for z in fl) and all(z["a19"] == (z["s25"] >= T25[i]) for i, _, z in k if "ambiguous" not in z)
    check(f"{w}: shuffled searches with a passing path {len(got)}, false links {len(fl)}, with A19 none", good and X["totals"][key]["false"] == len(fl))
fl19, fl0 = NC * upper95(0) / (1530 + n), NC * upper95(max(false.values())) / (1530 + n); chance = {i: [F(r["best_2025"]) for r in S if r["id"] == i and r["kind"] in ("shift", "shuffle")] for i in acc}; weak25 = {i: sum(x >= F(link[i]["s25"]) for x in chance[i]) for i in acc}
# --- planted objects
L = table("planted.csv"); keep = [r for r in L if r["off_a17"]]; a19 = [r for r in keep if F(r["s25_a17"]) >= T25[r["id"]]]; right = sum(F(r["off_a17"]) <= 2 for r in a19); wrong = len(a19) - right; check(f"planted {len(L)}: with A19 {right} right, {wrong} wrong; without it {sum(F(r['off_a17']) <= 2 for r in keep)} and {sum(F(r['off_a17']) > 2 for r in keep)}; none 0.5 mag fainter", len(L) == 1360 and not any(r["mag_fainter"] == "0.5" and F(r["off_a17"]) <= 2 for r in keep))
bright = {i: (F(r["amp25"]) * F(r["info25"]) + F(r["amp24"]) * F(r["info24"])) / (F(r["info25"]) + F(r["info24"])) for i, r in link.items()}
# --- orbits: elements from the state vectors, ranges from the fits
K2 = 0.01720209895**2; MU = K2 * (1 + 1 / 6023600 + 1 / 408523.71 + 1 / 328900.56 + 1 / 3098708 + 1 / 1047.3486 + 1 / 3497.898 + 1 / 22902.98 + 1 / 19412.24); dot = lambda a, b: sum(x * y for x, y in zip(a, b)); cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
def elements(r):
    p = [F(r[f"p{k}"]) for k in range(1, 7)]; B = [[F(r[f"b{m}{n}"]) for n in (1, 2, 3)] for m in (1, 2, 3)]; x, v = ([dot(w, [B[m][n] for m in range(3)]) for n in range(3)] for w in ([p[0] / p[2], p[1] / p[2], 1 / p[2]], [q / p[2] for q in p[3:]])); d = math.sqrt(dot(x, x)); a = 1 / (2 / d - dot(v, v) / MU); h = cross(x, v); e = [s / MU - t / d for s, t in zip(cross(v, h), x)]; e = math.sqrt(dot(e, e)); ob = math.radians(84381.448 / 3600)
    return dict(a=a, e=e, i=math.degrees(math.acos((-math.sin(ob) * h[1] + math.cos(ob) * h[2]) / math.sqrt(dot(h, h)))), q=a * (1 - e), r=d)
OA = {r["id"]: r for r in table("orbits.csv")}; O = {i: r for i, r in OA.items() if i != "R1400-S084"}; E = {i: elements(r) for i, r in O.items()}; N = table("nights.csv"); G = {(r["id"], r["element"]): r for r in table("ranges.csv")}; check("elements from the state vectors agree with the committed ones", all(abs(E[i][k] / F(G[i, k]["joint"]) - 1) < 2e-9 for i in E for k in "aeiq")); check("orbits given for the linked objects", sorted(O) == acc); check("no fit with a night left out moves by more than 2 arcsec", max(F(r["moved_arcsec"]) for r in N) <= 2); RG = {}
for i in acc:
    for k in "aeiq": g = G[i, k]; v = [F(r[k]) for r in N if r["id"] == i] + [E[i][k]] + [F(g[x]) for x in ("fit_lo", "fit_hi", "planted_lo", "planted_hi") if g[x]]; RG[i, k] = min(v), max(v)
def cls(i): (a0, a1), (e0, e1), (q0, q1) = (RG[i, k] for k in "aeq"); return "scattering or detached, not told apart" if e0 > .24 else None if e1 >= .24 or q0 <= 30.1 else "inner belt" if a1 < 39.4 else "main classical belt" if a0 > 39.4 and a1 < 47.8 else "outer belt" if a0 > 47.8 else None
C = {}; [C.setdefault(cls(i), []).append(i) for i in acc]; check("every range lies in one class", None not in C); RES = {"2:3": 1.5, "3:5": 5 / 3, "4:7": 1.75, "1:2": 2, "2:5": 2.5, "1:3": 3}; near = [(i, k, E[i]["a"], 30.07 * v ** (2 / 3)) for i in acc for k, v in RES.items() if abs(E[i]["a"] - 30.07 * v ** (2 / 3)) < 1]; check("no range of a holds the place of a resonance", not any(RG[i, "a"][0] <= 30.07 * v ** (2 / 3) <= RG[i, "a"][1] for i in acc for v in RES.values()))
# --- the parent page's orbits (A27)
PC = J("parent_compare.json"); PO = PC["objects"]; TG = {r["id"]: r for r in table("targets.csv")}; check("targets: 23, of them 17 tested", len(TG) == NC and sorted(i for i in TG if TG[i]["tested"] == "yes") == ids); new = [i for i in acc if i not in PC["page"]]; chk = [i for i in acc if i in PC["page"]]; low = [i for i in ids if i in PC["page"] and i not in acc]; unt = [i for i in PC["page"] if i in TG and i not in ids]
def solve(A, b):
    M = [r[:] + [x] for r, x in zip(A, b)]; n = len(b)
    for k in range(n):
        p = max(range(k, n), key=lambda r: abs(M[r][k])); M[k], M[p] = M[p], M[k]
        for r in range(n):
            if r != k: f = M[r][k] / M[k][k]; M[r] = [x - f * y for x, y in zip(M[r], M[k])]
    return [M[k][n] / M[k][k] for k in range(n)]
def chi2(i):
    r = OA[i]; d = [PO[i]["parent_p"][k] - F(r[f"p{k + 1}"]) for k in range(6)]; s = [math.sqrt(F(r[f"c{k}{k}"])) for k in range(1, 7)]; cv = [[F(r[f"c{min(m, n)}{max(m, n)}"]) / s[m - 1] / s[n - 1] for n in range(1, 7)] for m in range(1, 7)]; u = [x / y for x, y in zip(d, s)]; return dot(u, solve(cv, u))
X2 = {i: chi2(i) for i in PO}; EP = {i: elements({**OA[i], **{f"p{k + 1}": v for k, v in enumerate(PO[i]["parent_p"])}}) for i in PO}; ES = elements(OA["R1400-S084"]); agree = [i for i in chk if X2[i] < 20.06]; dis = [i for i in chk if i not in agree]
check("chi-squared of six parameters against the parent page: " + ", ".join(f"{sh(i)} {x:.1f}" for i, x in X2.items()), sorted(PO) == sorted(chk + ["R1400-S084"]) and all(abs(x - PO[i]["chi2"]) < .01 * x + .01 and (x < 20.06) == PO[i]["agree"] for i, x in X2.items())); check("the parent's elements as on its page", all(abs(EP[i][k] - PO[i]["parent_page"][k]) < 2e-4 * (1 + 4 * (k in "aq")) for i in PO for k in "aeiq")); check("S084 agrees", X2["R1400-S084"] < 20.06)
check("the parent's values lie inside our ranges for all five", all(RG[i, k][0] <= EP[i][k] <= RG[i, k][1] for i in chk for k in "aeiq")); s68 = next(r for r in PC["S068"]["paths"] if r["same"]); w68 = next(r for r in P if r["id"] == "R1400-S068" and r["kind"] == "own" and int(r["rank"]) == s68["rank"])
check("S068: one path is the parent's object, above chance in 2025 and below both limits in 2024", low == ["R1400-S068"] and sum(r["same"] for r in PC["S068"]["paths"]) == 1 and s68["max"] <= 2 and abs(F(w68["s25"]) - s68["s25"]) < 1e-3 and abs(F(w68["s24"]) - s68["s24"]) < 1e-3 and F(w68["s25"]) >= T25["R1400-S068"] and F(w68["s24"]) < min(LIM.values())); check("new: D026 D032 D044 S126 S146; checked: D021 D030 D031 S117 S140", [sh(i) for i in new] == "D026 D032 D044 S126 S146".split() and [sh(i) for i in chk] == "D021 D030 D031 S117 S140".split())
year = lambda m: (datetime.date(1858, 11, 17) + datetime.timedelta(m)).year; EA = {i: PO[i]["earlier"] for i in chk}
# --- 2023 (A21)
Q = table("test2023.csv"); T3 = {}
for i in ("R1400-D032", "R1400-D044", "R1400-S146"):
    q = [r for r in Q if r["id"] == i]; o = next(r for r in q if r["kind"] == "own"); s = [F(r["score"]) for r in q if r["kind"] == "shifted"]; pl = [F(r["score"]) for r in q if r["kind"] == "planted"]; e = bright[i] * math.sqrt(F(o["info"])); T3[i] = dict(score=F(o["score"]), expected=e, top=max(s), amp=F(o["amp"]), region=F(o["value"])); T3[i]["outcome"] = "seen again in 2023" if F(o["score"]) > max(s) and F(o["score"]) >= 4 else "contradicted by 2023" if F(o["score"]) < e - 3 else "undecided"
    check(f"{i} {T3[i]['outcome']}: {F(o['score']):.2f}, expected {e:.2f}, highest of {len(s)} shifted {max(s):.2f}, median of {len(pl)} planted {med(pl):.2f}", len(s) == 90 and len(pl) == 20 and T3[i]["outcome"].startswith("seen"))
# --- known objects (A24, A25)
KO, KD, CC = J("known_objects.json"), J("known_own_dates.json"), J("controls_compare.json"); hit = lambda t: any(x["match"] for x in t) if isinstance(t, list) else bool(t["match"]); check("no linked object in the Minor Planet Center's files", not any(hit(f["targets"][i]) for f in KO["files"].values() for i in acc) and not any(f["targets"][i]["match"] for f in KD.values() for i in acc)); vg = KD["Distant.txt"]["targets"]["R1400-K004"]["match"][0]; check("the control 2025 VG39 is found", vg["name"] == "2025 VG39" and max(vg["arcsec"]) < 30)
# --- the page
rg = lambda i, k, d: f"{E[i][k]:.{d}f} [{RG[i, k][0]:.{d}f}-{RG[i, k][1]:.{d}f}]"; y23 = lambda i: T3[i]["outcome"] if i in T3 else "1 image" if i == "R1400-S140" else "no images"; mv = lambda i: F(re.search(rf"^{i} .*largest ([\d.]+) arcsec", (H / "amp24.txt").read_text(), re.M)[1]); d = "R1400-D031"
line = lambda i: f"| {sh(i)}{' †' if i in one else ''} | {F(O[i]['AB']):.1f} | {E[i]['r']:.2f} | {rg(i, 'a', 1 if E[i]['a'] > 100 else 2)} | {rg(i, 'e', 3)} | {E[i]['i']:.1f} | {rg(i, 'q', 1)} | {F(link[i]['s25']):.1f}, {F(link[i]['s24']):.1f} | {y23(i)} |"; rows = "\n".join(map(line, new)); order = sorted(C, key=lambda k: C[k][0])
D = dict(n=len(acc), t=NC, ntest=len(ids), notest=NC - len(ids), both=len(both), weak=names(one), amin=f"{min(x['a'] for x in E.values()):.0f}", amax=f"{max(x['a'] for x in E.values()):.0f}", d31=sh(d), d31a=f"{E[d]['a']:.0f} au", d31q=f"{E[d]['q']:.1f} au", fl=f"{fl19:.2f}", fl0=f"{fl0:.2f}", fs=max(false.values()), fd=f"{max(z['largest'] for z in Y['false']):.0f}", ns=f"{n_shift['A17']:,}", nsh=len(sf), nc=len(chance[d]), weak25=", ".join(f"{sh(i)} ({k} do)" for i, k in weak25.items() if k), tr=f"{LIM['registered']:.1f}", ta=f"{LIM['A17']:.1f}",
         ctl=f"{max(z[k]['median'] for z in CC.values() for k in z if k.startswith(('images', 'orbit'))):.2f}", rows=rows, epoch=(datetime.date(1858, 11, 17) + datetime.timedelta(F(O[d]["epoch_mjd_tdb"]))).strftime("%d %B %Y"), poss=names(poss), nl_ids=names(nl), pl=f"{len(L):,}", pr=right, pw=wrong, bmin=f"{min(bright.values()):.1f}", bmax=f"{max(bright.values()):.1f}", c23=names(T3), classes="\n".join(f"- **{k[0].upper() + k[1:]}:** {names(C[k])}." for k in order), res=", ".join(f"{sh(i)} {abs(a - b):.2f} au from {k}" for i, k, a, b in sorted(near, key=lambda q: abs(q[2] - q[3]))), imin=f"{min(x['i'] for x in E.values()):.0f}", a19=names(poss), mv=f"{max(map(mv, acc)):.1f}",
         s23=ls([f"{z['score']:.1f}" for z in T3.values()]), e23=ls([f"{z['expected']:.1f}" for z in T3.values()]), h23=ls([f"{z['top']:.1f}" for z in T3.values()]), reg=f"{max(z['region'] for z in T3.values()):.1f}", a44=f"{T3['R1400-D044']['amp']:.1f}", f44=f"{bright['R1400-D044']:.1f}", vg=max(vg["arcsec"]), arc=vg["arc"], nk=f"{KD['MPCORB.DAT.gz']['beyond_25_au']:,}", nt=f"{KO['files']['itf.txt.gz']['lines'] / 1e6:.1f}", off=f"{next(x for x in KO['files']['Distant.txt']['targets']['R1400-K004'] if x['name'] == '2025 VG39')['arcsec'][-1]:.0f}")
a4 = "R1400-D044"; t4 = T3[a4]; near5 = [(i, k, abs(a - b)) for i, k, a, b in near if i in new]
def row2(i):
    z = PO[i]; s = i == "R1400-S084"; e = ES if s else E[i]; a = f"{e['a']:.2f}" if s else rg(i, "a", 1 if e["a"] > 100 else 2); u = (z["scores"]["s25"], z["scores"]["s24"]) if s else (F(link[i]["s25"]), F(link[i]["s24"])); return f"| {sh(i)}{' †' if i in one else ' (control)' if s else ''} | {a} | {EP[i]['a']:.{1 if e['a'] > 100 else 2}f} | {e['e']:.3f} | {EP[i]['e']:.3f} | {u[0]:.1f}, {u[1]:.1f} | {z['seasons']['max']:.2f} | {z['earlier']['median']:.1f} |"
check("the scores of the five in the comparison file are those of the links", all(abs(PO[i]["scores"]["s25"] - F(link[i]["s25"])) < 1e-3 and abs(PO[i]["scores"]["s24"] - F(link[i]["s24"])) < 1e-3 for i in chk)); check("only D044 among the new five is reached by chance searches in 2025", [i for i in new if weak25[i]] == [a4])
D.update(a26=f"{E['R1400-D026']['a']:.1f}", a44o=f"{E[a4]['a']:.1f}", damax=f"{math.ceil(100 * max(abs(E[i]['a'] - EP[i]['a']) for i in chk)) / 100:.2f}", newa=", ".join(f"{sh(i)} {E[i]['a']:.{1 if E[i]['a'] > 100 else 2}f} au" for i in new), chk=names(chk), dis=names(dis), disap=f"{max(PO[i]['seasons']['max'] for i in dis):.1f}", dischi=f"{X2[dis[0]]:.0f}", agr=names(agree), n44=weak25[a4], newids=names(new), chkids=names(chk), t44=f"{t4['score']:.1f}", h44=f"{t4['top']:.1f}", rows2="\n".join(map(row2, chk + ["R1400-S084"])),
    main5=names([i for i in new if cls(i) == "main classical belt"]), scat5=names([i for i in new if cls(i).startswith("scattering")]), res5=", ".join(f"{sh(i)} {x:.2f} au from {k}" for i, k, x in sorted(near5, key=lambda q: q[2])), shlo=f"{100 * min(PO[i]['shared']['both'] / PO[i]['shared']['ours'] for i in chk):.0f}", shhi=f"{100 * max(PO[i]['shared']['both'] / PO[i]['shared']['ours'] for i in chk):.0f}", sigmax=f"{max(z['sigmas_max'] for z in EA.values()):.1f}", siglo=f"{min(z['our_sigma_median'] for z in EA.values()):.0f}", sighi=f"{max(z['our_sigma_median'] for z in EA.values()):.0f}", y0=year(min(z["first_mjd"] for z in EA.values())), y1=year(max(z["last_mjd"] for z in EA.values())), arc21=f"{PO[dis[0]]['arc_years']:.0f}", s68d=f"{s68['max']:.1f}", s68a=f"{s68['s25']:.1f}", s68b=f"{s68['s24']:.1f}", unt=names(sorted(unt)), nl_ids=names([i for i in nl if i not in low]))
check("only D021 differs, all five new ones have a class, none of the five ranges names a resonance", len(dis) == 1 and len([i for i in new if cls(i) in ("main classical belt", "scattering or detached, not told apart")]) == 5)
text = re.sub(r"\{(\w+)\}", lambda k: str(D[k[1]]), (H / "template.md").read_text("utf8"))
if "--write" in sys.argv: Path(ARG[0]).write_text(text, "utf8", newline="\n"); print("wrote", len(text), "characters; open gaps", text.count("@@"))
elif ARG: page = Path(ARG[0]).read_text("utf8"); check("the page says the same, word for word", page == text); [print("  page:", a, "\n  here:", b) for a, b in zip(page.splitlines(), text.splitlines()) if a != b]
print("ALL PASS" if not bad else f"{len(bad)} FAILED"); sys.exit(bool(bad))
