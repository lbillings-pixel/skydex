"""Recompute the page's numbers from the attached tables. usage: verify.py <attachments> <entry.md>  (standard library, < 5 s)"""
import csv
import json
import math
import re
import sys
from pathlib import Path
from statistics import median

A = Path(sys.argv[1]); page = Path(sys.argv[2]).read_text("utf8"); _, front, body = page.split("---\n", 2); bad = n = 0
rd = lambda f: list(csv.DictReader(open(A / f, encoding="utf8"))); J = lambda f: json.load(open(A / f, encoding="utf8")); txt = lambda f: (A / f).read_text("utf8")
claim = re.search(r"^claim: '(.*)'$", front, re.M).group(1); words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}


def ok(c, what, note=""):
    global bad, n
    n += 1; bad += not c; print("PASS" if c else "FAIL", what, "" if c else note)


def has(where, text, what): ok(where.count(text) == 1, what, f"| expected once, found {where.count(text)}: {text[:200]}")


# 1. motion and parallax of the T star: least squares on three dates (points of one date averaged, 2 mas floor)
P = rd("t_star_positions.csv"); G = {}
for r in P:
    if r["measurement"] != "Hubble F160W": G.setdefault(r["year"][:4], []).append([float(r[k]) for k in ("year", "east_mas", "north_mas", "error_east_mas", "error_north_mas", "parallax_factor_east", "parallax_factor_north")])
rows = []
for v in G.values():
    for i in (0, 1):
        w = [1 / (x[3 + i] ** 2 + 4) for x in v]; y = sum(a * x[1 + i] for a, x in zip(w, v)) / sum(w); e = max(sum(w) ** -.5, min(math.hypot(x[3 + i], 2) for x in v)); t = sum(x[0] for x in v) / len(v) - 2022; f = sum(x[5 + i] for x in v) / len(v); rows.append(([1 - i, i, t * (1 - i), t * i, f], y, e))
N = [[sum(a[i] * a[j] / e ** 2 for a, y, e in rows) for j in range(5)] + [sum(a[i] * y / e ** 2 for a, y, e in rows)] + [float(i == j) for j in range(5)] for i in range(5)]
for i in range(5):  # Gauss-Jordan with pivoting: solution in column 5, covariance in the rest
    k = max(range(i, 5), key=lambda q: abs(N[q][i])); N[i], N[k] = N[k], N[i]; N[i] = [v / N[i][i] for v in N[i]]
    for q in range(5):
        if q != i: N[q] = [a - N[q][i] * b for a, b in zip(N[q], N[i])]
x = [r[5] for r in N]; err = [N[i][6 + i] ** .5 for i in range(5)]; mu = math.hypot(x[2], x[3]); emu = math.hypot(x[2] * err[2], x[3] * err[3]) / mu
S = rd("stars.csv"); T = next(s for s in S if s["row"] == "11342512"); d = math.hypot(float(T["shift_east"]), float(T["shift_north"])); yrs = float(T["webb_year"]) - float(T["hubble_year"])
has(claim, f"it moved {d:.2f} arcsec ({mu:.0f} mas per year)", "claim: shift and motion"); has(front, f"value: '{d:.2f} arcsec in {yrs:.1f} years: {mu:.0f} +- {emu:.0f} mas per year'", "summary: motion"); has(front, f"short_description: '{mu:.0f} mas per year", "short description: motion"); has(body, f"the fit gives {x[4]:.0f} +- {err[4]:.0f} mas: not measured", "parallax"); ok(x[4] < 3 * err[4], "parallax below 3 sigma")
a, b, c = (next(r for r in P if r["measurement"] == m and r["year"][:4] == y) for m, y in (("PHATTER catalogue (infrared)", "2017"), ("Webb F210M", "2024"), ("Webb F150W", "2026"))); f = (float(b["year"]) - float(a["year"])) / (float(c["year"]) - float(a["year"])); off, eo = [], []
for k in ("east", "north"): off.append(float(b[k + "_mas"]) - f * float(c[k + "_mas"])); eo.append(math.sqrt(float(b[f"error_{k}_mas"]) ** 2 + ((1 - f) * float(a[f"error_{k}_mas"])) ** 2 + (f * float(c[f"error_{k}_mas"])) ** 2))
has(body, f"it lies {abs(off[0]):.0f} +- {eo[0]:.0f} mas west and {abs(off[1]):.0f} +- {eo[1]:.0f} mas north", "place in January 2024"); ok(off[0] < 0 < off[1], "west and north")
# 2. colours
Q = rd("t_star_colours.csv"); PH = J("tphot.json"); diff = {}
for p, q in (("f360m", "f430m"), ("f360m", "f405n"), ("f405n", "f430m")):
    col = lambda r: float(r[p + "_ab_aperture"]) - float(r[q + "_ab_aperture"]); m = [col(r) for r in Q if r["role"] == "M33 star"]; md = median(m); k = p.upper() + "-" + q.upper(); diff[k] = col(next(r for r in Q if r["role"] == "T star")) - md; sd = 1.4826 * median(abs(v - md) for v in m); ok(abs(diff[k] - PH[k]["diff"]) < .003 and abs(sd - PH[k]["sd"]) < .003 and PH[k]["err"] >= sd, f"{k} from {len(m)} stars", f"{diff[k]:.3f} {sd:.3f}")
u, v, w = ("F360M-F430M", "F360M-F405N", "F405N-F430M"); has(body, f"compared with {len(m)} M33 stars nearby, it is {diff[u]:.2f} +- {PH[u]['err']:.2f} mag redder in F360M-F430M, {diff[v]:.2f} +- {PH[v]['err']:.2f} redder in F360M-F405N and {-diff[w]:.2f} +- {PH[w]['err']:.2f} bluer in F405N-F430M", "body: three colours"); has(front, f"F360M-F430M {diff[u]:.2f} +- {PH[u]['err']:.2f} mag redder", "summary: methane"); has(front, f"F360M-F405N {diff[v]:.2f} +- {PH[v]['err']:.2f} redder", "summary: second colour")
M = rd("models.csv"); ref = [median(float(r[k]) for r in M if float(r["logg"]) == 2.5) for k in ("f360m_f430m_ab", "f360m_f405n_ab")]
chi = lambda r: sum(((float(r[k]) - z - diff[c]) / math.hypot(PH[c]["err"], .1)) ** 2 for k, z, c in zip(("f360m_f430m_ab", "f360m_f405n_ab"), ref, (u, v))); D = [r for r in M if float(r["logg"]) == 5]; t = sorted(int(r["teff_K"]) for r in sorted((r for r in D if r["model"] == "atmo2020_neq_weak"), key=chi)[:2])
has(claim, f"they match model atmospheres of {t[0]}-{t[1]} K and no model of 1800 K or hotter", "claim: model temperatures"); ok(min(chi(r) for r in D if int(r["teff_K"]) >= 1800) > 50, "no model of 1800 K or hotter comes near"); third = [abs(float(r["f405n_f430m_ab"]) - median(float(q["f405n_f430m_ab"]) for q in M if float(q["logg"]) == 2.5) - diff[w]) for r in D if r["model"] == "atmo2020_neq_weak" and int(r["teff_K"]) in t]; ok(max(third) < .1, "the third colour agrees too"); has(body, f"fit all three colours at {t[0]}-{t[1]} K", "body: model temperatures")
g = PH["F814W"]; has(body, f"F814W-F110W is at least {g['colour_min']:.1f} (2 sigma)", "F814W limit"); has(body, f"the star had moved {mu * (g['date'] - float(T['hubble_year'])):.0f} mas", "shift by the F814W date"); ok(g["flux"] < 3 * g["err"], "F814W below 3 sigma")
# 3. type and the other movers
z = lambda s: s.replace(".0", ""); has(body, f"fit SpeX spectra of types {z(T['type_low'])}-{z(T['type_high'])}, best {z(T['best_type'])}, but not perfectly (chi-squared {T['type_chi2']} for {T['type_dof']})", "type fit"); has(claim, f"Its type, {z(T['type_low'])}-{z(T['type_high'])}, rests on colours alone", "claim: type"); has(front, f"value: 'F160W {T['f160w_vega']} (Vega)'", "brightness")
ok(re.search(r"ra_deg: (\S+)", front).group(1) == T["ra_2026"] and re.search(r"dec_deg: (\S+)", front).group(1) == T["dec_2026"], "coordinates")
def status(s):
    if s["third_date"] and abs(float(s["part_covered"]) - 1) < 3 * max(float(s["part_error"]), .02) and float(s["part_covered"]) > .9: return "blend"
    return "mover" if s["judge"] == "MOVED" else "not decided"
ok(all(status(s) == s["status"] for s in S) and len(S) == 9, "status of the nine stars"); mv = [s for s in S if s["status"] == "mover" and s is not T]; blend = [s for s in S if s["status"] == "blend"]; und = [s for s in S if s["status"] == "not decided"]
ok(all(abs(float(s["part_covered"]) - float(s["part_expected"])) < .1 for s in mv + [T] if s["third_date"]), "movers with a third date lie on their way")
for s in mv: r = z(s["best_type"]) + (f" ({z(s['type_low'])}-{z(s['type_high'])})" if s["type_low"] != s["type_high"] else ""); has(body, f"| {float(s['ra_2017']):.5f} {float(s['dec_2017']):+.5f} | {s['f160w_vega']} | {float(s['motion_mas_yr']):.0f} | {r} | {'three' if s['third_date'] else 'two'} |", f"table row {s['row']}")
ok(len(re.findall(r"^\| 23\.", body, re.M)) == len(mv), "number of table rows"); has(claim, f"The same search found {words[len(mv)]} slower stars", "claim: number of slower stars"); has(front, f"'{len(mv)} with colours of late M or early L dwarfs'", "summary: other movers"); has(front, f"{len(blend)} more were blends of two stars, {len(und)} could not be decided", "summary: blends"); has(body, f"For {words[sum(not s['third_date'] for s in mv)]} of the {words[len(mv)]} there is no third date", "two-date stars"); has(body, f"at {float(und[0]['ra_2017']):.5f} {float(und[0]['dec_2017']):+.5f}, has L colours", "undecided star")
# 4. tests before the search, false pairs, judge
g = txt("gates_final.txt"); fp = float(re.search(r"L and T together: .*?0\.3: ([\d.]+)", g).group(1)); X = J("after.json"); p2 = 1 - math.exp(-fp) * (1 + fp); has(body, f"expected {fp:.2f} false pairs", "false pairs expected"); has(body, f"a chance of only {p2 * 100:.0f}%", "chance of two"); has(body, f"it gives {X['null_split']['expected']:.1f}.", "false pairs by S/N"); k = sum(bool(s["third_date"]) for s in S); has(body, f"{words[k].capitalize()} of the nine have a third date, and it showed {words[len(blend)]} of them", "third dates")
rec = {m[0]: float(m[1]) for m in re.findall(r"GATE 3 \(A2\) (\w) F160W 18-21.*?found ([\d.]+)", g)}; rj = X["recall_jitter"]["20"]; has(body, f"found in {rec['L'] * 100:.0f}% (L) and {rec['T'] * 100:.0f}% (T) of cases", "recall"); has(body, f"they drop to {rj[0] * 100:.0f}% and {rj[2] * 100:.0f}%", "recall with 20 mas"); m = re.search(r"GATE 3 F814W S/N < 15 F160W 18-21.*?found ([\d.]+)", g); has(body, f"which found only {float(m.group(1)) * 100:.0f}%", "the replaced test")
K, V = J("judge_key.json"), {r["picture"]: r["verdict"] for r in rd("judge_verdicts.csv")}; right = sum(V[p] == {"still": "STILL", "planted": "MOVED"}[q["kind"]] for p, q in K.items() if q["kind"] != "star"); tot = sum(q["kind"] != "star" for q in K.values()); ok(right == tot, "judge: all controls right"); has(body, f"it was right on all {tot} control pictures", "judge controls"); ok(all(V[p] == next(s for s in S if s["row"] == str(q["row"]))["judge"] for p, q in K.items() if q["kind"] == "star"), "judge verdicts of the nine stars")
print(f"{n - bad} of {n} checks passed"); sys.exit(bool(bad))
