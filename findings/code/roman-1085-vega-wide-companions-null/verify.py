"""verify.py for the Skydex entry roman-1085-vega-wide-companions-null .

Standard library only. Usage:
    python -I -X utf8 verify.py <attachments folder> <entry .md>

Every expected value is parsed from the entry text; every recomputed value is read or computed from the attached
CSV / text files. Prints PASS or FAIL per number, SKIP where the attachments cannot give the number, and exits
non-zero on any FAIL. Tolerance: half a unit of the last quoted digit (inclusive), unless stated on the line.

First written by an independent reviewer (2026-12-14) against the first posting; adapted to the corrected page.
"""
import csv
import math
import os
import re
import sys

A, ENTRY = sys.argv[1], sys.argv[2]
TXT = open(ENTRY, encoding="utf-8").read()
MINUS = "−"
RES = {"PASS": 0, "FAIL": 0, "SKIP": 0}


def out(status, label, detail):
    RES[status] += 1
    print(f"{status}  {label}: {detail}")


def num(s):
    return float(s.replace(",", "").replace(MINUS, "-"))


def half_unit(s):
    s = s.replace(",", "").replace(MINUS, "-").lstrip("-")
    return 0.5 * 10 ** (-len(s.split(".")[1])) if "." in s else 0.5


def grab(pattern, label):
    m = re.search(pattern, TXT, re.S)
    if not m:
        out("FAIL", label, "pattern not found in the entry text")
        return None
    return m.groups()


def check(label, quoted, value, tol=None, note=""):
    """quoted: string from the entry; value: recomputed float"""
    if quoted is None:
        return
    q = num(quoted)
    t = half_unit(quoted) if tol is None else tol
    ok = abs(q - value) <= t + 1e-9
    out("PASS" if ok else "FAIL", label, f"entry {quoted} | recomputed {value:.6g} (tolerance {t:g}){' ' + note if note else ''}")


def check_int(label, quoted, value):
    if quoted is None:
        return
    ok = int(num(quoted)) == int(value)
    out("PASS" if ok else "FAIL", label, f"entry {quoted} | recomputed {value}")


def rd(name):
    with open(os.path.join(A, name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def text(name):
    return open(os.path.join(A, name), encoding="utf-8").read()


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def binom_sf(k, n, p):
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1)) if n else 1.0


def interp(x, xs, ys):
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            return ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i])
    return float("nan")


def sep_deg(a1, d1, a2, d2):
    a1, d1, a2, d2 = map(math.radians, (a1, d1, a2, d2))
    h = math.sin((d1 - d2) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((a1 - a2) / 2) ** 2
    return math.degrees(2 * math.asin(math.sqrt(h)))


# ---------------------------------------------------------------- 1. count trail
sel_p, sel_c = text("select_primary.txt"), text("select_control.txt")
Sp, Sc = rd("survivors_primary.csv"), rd("survivors_control.csv")
g = grab(r"\*\*Counts \(3-10.\)\.\*\* ([\d,]+) F146 sources . ([\d,]+) parents \(([\d,]+) bright, ([\d,]+) faint, ([\d,]+) "
         r"secondary\) . ([\d,]+) colour survivors: \*\*(\d+) bright\*\*, (\d+) faint, (\d+) secondary\. Control annulus: "
         r"(\d+) bright, (\d+) faint, (\d+) secondary", "count trail sentence")
if g:
    check_int("F146 groups in zone (select_primary.txt)", g[0], int(re.search(r"groups in zone: (\d+)", sel_p).group(1)))
    check_int("parents after S4 (select_primary.txt)", g[1], int(re.search(r"S4: F146 <= 24.5: (\d+)", sel_p).group(1)))
    par = eval(re.search(r"parent by tier: (\{.*?\})", sel_p).group(1), {"__builtins__": {}})
    for i, t in enumerate(("bright", "faint", "secondary")):
        check_int(f"parent count, {t} tier (select_primary.txt)", g[2 + i], par[t])
    check_int("parents sum of tiers", g[1], sum(par.values()))
    check_int("colour survivors (rows of survivors_primary.csv)", g[5], len(Sp))
    check_int("colour survivors (select_primary.txt S6 line)", g[5], int(re.search(r"S6 .*?: (\d+)", sel_p).group(1)))
    for i, t in enumerate(("bright", "faint", "secondary")):
        check_int(f"primary survivors, {t} tier (recount of csv)", g[6 + i], sum(1 for r in Sp if r["list"] == t))
        check_int(f"control survivors, {t} tier (recount of csv)", g[9 + i], sum(1 for r in Sc if r["list"] == t))
    # tier labels consistent with magnitudes and zone limits
    bad = [r for r in Sp + Sc if not ((r["list"] == "bright" and f(r["mag"]) <= 22.0) or
                                      (r["list"] == "faint" and 22.0 < f(r["mag"]) <= 23.3) or
                                      (r["list"] == "secondary" and 23.3 < f(r["mag"]) <= 24.5))]
    out("PASS" if not bad else "FAIL", "tier labels match F146 limits 22.0 / 23.3 / 24.5 in both survivor tables", f"{len(bad)} mismatching rows")
    rp = [f(r["r_arcmin"]) for r in Sp]
    rc = [f(r["r_arcmin"]) for r in Sc]
    ok = min(rp) >= 3 and max(rp) < 10 and min(rc) >= 10 and max(rc) < 15
    out("PASS" if ok else "FAIL", "survivor separations inside 3-10' (primary) and 10-15' (control)",
        f"primary {min(rp):.2f}-{max(rp):.2f}', control {min(rc):.2f}-{max(rc):.2f}'")

g = grab(r"value: \"(\d+) candidates at F146 16-22\.0\"", "summary row: bright tier")
if g:
    check_int("summary: bright-tier candidates", g[0], sum(1 for r in Sp if f(r["mag"]) <= 22.0))
g = grab(r"value: \"(\d+) candidates \(F146 ([\d.]+)-([\d.]+)\)\"", "summary row: faint tier")
faint = [r for r in Sp if r["list"] == "faint"]
if g:
    check_int("summary: faint-tier candidates", g[0], len(faint))
    ok = all(num(g[1]) < f(r["mag"]) <= num(g[2]) for r in faint)
    out("PASS" if ok else "FAIL", "faint-tier magnitudes inside the quoted range", f"entry {g[1]}-{g[2]} | csv {min(f(r['mag']) for r in faint):.2f}-{max(f(r['mag']) for r in faint):.2f}")

# ---------------------------------------------------------------- 2. excess test
EX = {(r["tier"], r["stratum"]): r for r in rd("excess.csv")}


def pval(tier, z):
    a, b = (3, 5) if z == "3-5" else (5, 10)
    nz = sum(1 for r in Sp if r["list"] == tier and a <= f(r["r_arcmin"]) < b)
    nc = sum(1 for r in Sc if r["list"] == tier)
    pz, pc = int(EX[(tier, z)]["parent_z"]), int(EX[(tier, z)]["parent_control"])
    return binom_sf(nz, nz + nc, pz / (pz + pc)), nc * pz / pc


g = grab(r"faint P = ([\d.]+) at 3-5. and ([\d.]+) at 5-10.; secondary P = ([\d.]+) and ([\d.]+)\)", "excess P values (body)")
if g:
    for q, (tier, z) in zip(g, (("faint", "3-5"), ("faint", "5-10"), ("secondary", "3-5"), ("secondary", "5-10"))):
        check(f"excess test P(X >= N), {tier} {z}' (own binomial from recounted survivors)", q, pval(tier, z)[0])
g = grab(r"control predicts ([\d.]+) . no excess \(P = ([\d.]+), ([\d.]+)\)", "summary row: faint tier expectation")
if g:
    check("expected faint-tier contaminants, 3-5' + 5-10' (parent-scaled)", g[0], pval("faint", "3-5")[1] + pval("faint", "5-10")[1])
    check("summary P, faint 3-5'", g[1], pval("faint", "3-5")[0])
    check("summary P, faint 5-10'", g[2], pval("faint", "5-10")[0])
ok = sum(par.values()) == sum(int(EX[(t, z)]["parent_z"]) for t in par for z in ("3-5", "5-10"))
out("PASS" if ok else "FAIL", "parent counts in excess.csv sum to the parents in select_primary.txt",
    f"{sum(int(EX[(t, z)]['parent_z']) for t in par for z in ('3-5', '5-10'))} vs {sum(par.values())}")

# ---------------------------------------------------------------- 3. area and completeness
C = rd("completeness.csv")
CR = {(r["ring"], r["F146"]): r for r in C}
af35, af510 = f(CR[("3-5", "22.0")]["area_frac"]), f(CR[("5-7.5", "22.0")]["area_frac"])
AR = {r["stratum"]: r for r in rd("areas.csv")}
g = grab(r"dim: \"(\d+)% of 3-5. and (\d+)% of 5-10. searched \(masks remove (\d+)-(\d+)%", "summary row: searched area")
mask = sorted(100 * (1 - f(AR[z]["after_m2"]) / f(AR[z]["grid_arcmin2"])) for z in ("3-5", "5-10"))
if g:
    check("area fraction searched, 3-5' (%)", g[0], 100 * af35)
    check("area fraction searched, 5-10' (%)", g[1], 100 * af510)
    check("area removed by masks, smaller of the two rings (%)", g[2], mask[0])
    check("area removed by masks, larger of the two rings (%)", g[3], mask[1])
    check("searched fraction from areas.csv agrees with completeness.csv, 3-5' (%)", g[0], 100 * f(AR["3-5"]["effective_arcmin2"]) / f(AR["3-5"]["annulus_arcmin2"]), tol=1.0)
RINGS = (("3-5", 3, 5), ("5-7.5", 5, 7.5), ("7.5-10", 7.5, 10))
ANN = {k: math.pi * (b * b - a * a) for k, a, b in RINGS}
SEARCHED = sum(ANN[k] * f(CR[(k, "22.0")]["area_frac"]) for k in ANN)
FRAC = SEARCHED / sum(ANN.values())


def comp(m, col, whole=False):
    """completeness at F146 = m, area-weighted over the three rings: in the searched area, or over the whole annulus"""
    num_ = sum(ANN[k] * f(CR[(k, m)]["area_frac"]) * f(CR[(k, m)][col]) for k in ANN)
    return num_ / (sum(ANN.values()) if whole else sum(ANN[k] * f(CR[(k, m)]["area_frac"]) for k in ANN))


g = grab(r"and (\d+)% of the zone \((\d+)% of 3-5., (\d+)% of 5-10.", "limitations: unsearched area")
if g:
    check("zone not searched (%)", g[0], 100 * (1 - FRAC))
    check("area not searched, 3-5' (%)", g[1], 100 * (1 - af35))
    check("area not searched, 5-10' (%)", g[2], 100 * (1 - af510))
g = grab(r"survives in the searched (\d+)% of the zone", "claim: searched fraction")
if g:
    check("claim: searched fraction of the 3-10' annulus (%)", g[0], 100 * FRAC)
g = grab(r"label: completeness\s+value: \"([\d.]+) at F146 ([\d.]+) in the searched area\"\s+dim: \"([\d.]+) if faint.*? ([\d.]+) and ([\d.]+) over "
         r"the whole annulus . at least ([\d.]+) to F146 ([\d.]+)\"", "summary row: completeness")
if g:
    m = g[1]
    check(f"completeness at F146 {m} in the searched area (Gaia-based S2)", g[0], comp(m, "C_unmasked_opt"))
    check(f"pessimistic completeness at F146 {m} in the searched area", g[2], comp(m, "C_unmasked_pes"))
    check(f"completeness at F146 {m} over the whole annulus", g[3], comp(m, "C_unmasked_opt", True))
    check(f"pessimistic completeness at F146 {m} over the whole annulus", g[4], comp(m, "C_unmasked_pes", True))
    le = [f(r["C_unmasked_opt"]) for r in C if f(r["F146"]) <= num(g[6]) + 1e-9]
    out("PASS" if min(le) >= num(g[5]) - 0.005 else "FAIL", f"completeness at least {g[5]} at every grid point to F146 {g[6]}, all rings",
        f"minimum {min(le):.3f} over {len(le)} grid points")
g = grab(r"recovered with probability ([\d.]+), or ([\d.]+) if faint", "claim: completeness")
if g:
    check("claim: completeness at F146 22.0 in the searched area", g[0], comp("22.0", "C_unmasked_opt"))
    check("claim: pessimistic completeness at F146 22.0", g[1], comp("22.0", "C_unmasked_pes"))
g = grab(r"completeness at F146 22\.0 is ([\d.]+) \(([\d.]+) pessimistic\)", "limitations: whole-annulus completeness")
if g:
    check("limitations: whole-annulus completeness at F146 22.0", g[0], comp("22.0", "C_unmasked_opt", True))
    check("limitations: whole-annulus pessimistic completeness", g[1], comp("22.0", "C_unmasked_pes", True))
S2 = {r["mbin"]: r for r in rd("s2_fail.csv")}
g = grab(r"rests on (\d+) shape-test failures among (\d+) Gaia stars", "limitations: S2 failures")
if g:
    b = S2["(21.0, 22.0]"]
    check_int("Gaia stars at F146 21-22 (s2_fail.csv)", g[1], f(b["n_gaia"]))
    check_int("of which fail the shape test", g[0], round(f(b["n_gaia"]) * f(b["fail_gaia"])))
ok = f(S2["(14.0, 15.0]"]["fail_all"]) == 1.0 and f(S2["(15.0, 16.0]"]["fail_all"]) > 0.3 and f(S2["(16.0, 17.0]"]["fail_all"]) < 0.05
out("PASS" if ok else "FAIL", "bright bound 'F146 = 16': shape-test failure rate is 100% at 14-15, above 30% at 15-16, below 5% at 16-17", "s2_fail.csv")

# masses: F146 - J = 1.77 from masslim.csv / limits.csv; the models' own colour from limits.csv, or (F146 22.0, 0.45 Gyr)
# recomputed here from the printed Bobcat track in masslim.txt and model_colours.csv
ML = {(r["model"], r["age_gyr"], r["F146_lim"]): r for r in rd("masslim.csv")}
LIM = rd("limits.csv")
mt = text("masslim.txt")
trk = sorted((tuple(map(float, ln.split())) for ln in mt.split("Bobcat at 0.45 Gyr")[1].split("\n\n")[0].splitlines()[2:] if len(ln.split()) == 4),
             key=lambda r: r[2])
DM = 5 * math.log10((1000 / float(re.search(r"D_PC = 1000 / ([\d.]+)", text("masslim.py")).group(1))) / 10)
mc = sorted((f(r["teff"]), f(r["F146_minus_JMKOvega"])) for r in rd("model_colours.csv") if r["chem"] == "CEQ" and abs(f(r["logg"]) - 4.5) < 1e-6)


def bobcat045(F146, colour=None):
    xs = [r[2] for r in trk]
    c = 1.77 if colour is None else colour
    if colour == "model":
        c = 1.77
        for _ in range(3):
            c = interp(interp(F146 - c - DM, xs, [r[0] for r in trk]), [a for a, _ in mc], [b for _, b in mc])
    return math.exp(interp(F146 - c - DM, xs, [math.log(r[1]) for r in trk]))


def limrow(m, c146, age):
    r = [x for x in LIM if x["ring"] == "5-7.5" and x["s2_case"] == "opt" and x["F146_lim"] == m and x["c146"] == c146 and x["age"] == age]
    return f(r[0]["mass_max"]) if r else None


TAB = re.findall(r"^\| ([\d.]+) \| ([\d.]+)(?: \(([\d.]+) pessimistic\))? \| ([\d.]+)-([\d.]+) M_Jup \| ([\d.]+)-([\d.]+) M_Jup \|", TXT, re.M)
check_int("rows in the limits table", "3", len(TAB))
for row in TAB:
    m = row[0]
    check(f"limits table: completeness in the searched area at F146 {m}", row[1], comp(m, "C_unmasked_opt"))
    if row[2]:
        check(f"limits table: pessimistic completeness at F146 {m}", row[2], comp(m, "C_unmasked_pes"))
    for q, age in ((row[3], "0.45"), (row[5], "0.7")):
        v = f(ML[("Bobcat", age, m)]["mass_mjup"]) if ("Bobcat", age, m) in ML else limrow(m, "1.77", age)
        check(f"limits table: Bobcat mass at F146 {m}, {age} Gyr, F146 - J = 1.77", q, v)
    check(f"limits table: 0.45 Gyr mass at F146 {m} recomputed from the printed track (F146 - J = 1.77)", row[3], bobcat045(float(m)), tol=0.06)
    check(f"limits table: 0.45 Gyr mass at F146 {m} recomputed from the printed track (model colour)", row[4], bobcat045(float(m), "model"), tol=0.06)
    for q, age in ((row[4], "0.45"), (row[6], "0.7")):
        v = limrow(m, "model", age)
        if v is not None:
            check(f"limits table: Bobcat mass at F146 {m}, {age} Gyr, model colour (limits.csv)", q, v)
        elif age == "0.7":
            est = bobcat045(float(m), "model") * f(ML[("Bobcat", "0.7", m)]["mass_mjup"]) / f(ML[("Bobcat", "0.45", m)]["mass_mjup"])
            check(f"limits table: Bobcat mass at F146 {m}, 0.7 Gyr, model colour: consistency only (0.45 Gyr value x ratio of ages)", q, est, tol=0.1)
            out("SKIP", f"exact 0.70 Gyr model-colour mass at F146 {m}", f"entry {q}; the 0.70 Gyr track is not attached")
g = grab(r"about ([\d.]+)-([\d.]+) M_Jup at 0\.45 Gyr \(([\d.]+)-([\d.]+) M_Jup at 0\.70 Gyr", "claim: masses")
t22 = [r for r in TAB if r[0] == "22.0"]
if g and t22:
    ok = tuple(g) == (t22[0][3], t22[0][4], t22[0][5], t22[0][6])
    out("PASS" if ok else "FAIL", "claim masses equal the F146 22.0 row of the limits table", f"claim {g} | table {t22[0][3:]}")
g = grab(r"dim: \". ([\d.]+)-([\d.]+) M_Jup \(0\.45 Gyr\) . ([\d.]+)-([\d.]+) M_Jup \(0\.70 Gyr\) . Teff . (\d+) K", "summary row: masses")
if g and t22:
    ok = tuple(g[:4]) == (t22[0][3], t22[0][4], t22[0][5], t22[0][6])
    out("PASS" if ok else "FAIL", "summary-row masses equal the F146 22.0 row of the limits table", f"summary {g[:4]}")
    check("summary: Teff at F146 22.0 (masslim.csv, Bobcat 0.45 Gyr)", g[4], f(ML[("Bobcat", "0.45", "22.0")]["teff"]))
g = grab(r"F146 . J = ([\d.]+) \(the T8-T9 median, assumed for Y dwarfs\)", "F146 - J colour")
if g:
    check("F146 - J used (header of masslim.txt)", g[0], float(re.search(r"F146 - J = ([\d.]+)", mt).group(1)))
# plotted series
ser = re.findall(r"- label: \"(.*?)\".*?points: (\[\[.*?\]\])", TXT, re.S)
want = {0: ("3-5", "C_unmasked_opt"), 1: ("5-7.5", "C_unmasked_opt"), 2: ("5-7.5", "C_unmasked_pes")}
ser = [x for x in ser if "S2 fail" in x[0]]
for i, (lab, pts) in enumerate(ser):
    P = eval(pts, {"__builtins__": {}})
    ring, col = want[i]
    bad = [(x, y, CR[(ring, f"{x:.1f}")][col]) for x, y in P if abs(y - f(CR[(ring, f"{x:.1f}")][col])) > 5e-4 + 1e-9]
    out("PASS" if not bad and len(P) else "FAIL", f"plotted series '{lab}' ({len(P)} points) against completeness.csv ring {ring} {col}",
        "all equal" if not bad else f"differ: {bad[:3]}")

# ---------------------------------------------------------------- 4. geometry
fp = text("footprints.py")
ra0, dec0, ep0 = map(float, re.search(r"VEGA_RA0, VEGA_DEC0, EP0 = ([\d.]+), ([\d.]+), ([\d.]+)", fp).groups())
pmra, pmdec = map(float, re.search(r"PMRA, PMDEC = ([\d.]+), ([\d.]+)", fp).groups())
epoch = float(re.search(r"^EPOCH = ([\d.]+)", fp, re.M).group(1))
plx = float(re.search(r"D_PC = 1000 / ([\d.]+)", text("masslim.py")).group(1))
d_pc = 1000 / plx
vra = ra0 + pmra * (epoch - ep0) / 3.6e6 / math.cos(math.radians(dec0))
vdec = dec0 + pmdec * (epoch - ep0) / 3.6e6
g = grab(r"ra_deg: ([\d.]+)\s+dec_deg: ([\d.]+)", "front matter coords")
if g:
    check("coords.ra_deg = Vega (J2000 constants in footprints.py)", g[0], ra0)
    check("coords.dec_deg = Vega (J2000 constants in footprints.py)", g[1], dec0)
g = grab(r"d = ([\d.]+) pc\)", "distance")
if g:
    check("distance from the parallax in masslim.py (pc)", g[0], d_pc)
g = grab(r"value: \"3-10. from Vega \(([\d,]+)-([\d,]+) au\)\"", "summary row: separation in au")
if g:
    check("3 arcmin in au", g[0], 180 * d_pc, tol=5)
    check("10 arcmin in au", g[1], 600 * d_pc, tol=50)
g = grab(r"about ([\d,]+)-([\d,]+) au\)", "claim: separation in au")
if g:
    check("claim: 3 arcmin in au", g[0], 180 * d_pc, tol=50)
    check("claim: 10 arcmin in au", g[1], 600 * d_pc, tol=50)
g = grab(r"Vega moves ([\d.]+).{1,3}/yr", "Vega proper motion")
if g:
    check("Vega total proper motion (arcsec/yr)", g[0], math.hypot(pmra, pmdec) / 1000)

# ---------------------------------------------------------------- 5. the vetted objects
VP = {r["vid"]: r for r in rd("vetted_positions.csv")}
for vid, pat in (("V01", r"V01 \(([\d.]+)., F146 ([\d.]+)\)"), ("V04", r"V04 \(([\d.]+)., ([\d.]+)\)"),
                 ("V02", r"V02 \(([\d.]+)., F146 ([\d.]+)\)"), ("V03", r"V03 \(([\d.]+)., F146 ([\d.]+)\)")):
    g = grab(pat, f"{vid} separation and magnitude")
    if g:
        r_re = sep_deg(f(VP[vid]["ra"]), f(VP[vid]["dec"]), vra, vdec) * 60
        check(f"{vid} separation from Vega at {epoch} (arcmin; own spherical trigonometry)", g[0], r_re)
        check(f"{vid} F146 (vetted_positions.csv)", g[1], f(VP[vid]["mag"]))
        srow = [r for r in Sp if r["g"] == VP[vid]["g"]]
        out("PASS" if len(srow) == 1 and srow[0]["list"] == "faint" and abs(f(srow[0]["mag"]) - f(VP[vid]["mag"])) < 1e-6 else "FAIL",
            f"{vid} is a faint-tier row of survivors_primary.csv", f"group {VP[vid]['g']}")
g = grab(r"V03 \(this search's label.*?\): RA ([\d.]+), Dec ([\d.]+) at epoch ([\d.]+)", "V03 identifier")
if g:
    check("V03 RA (vetted_positions.csv)", g[0], f(VP["V03"]["ra"]))
    check("V03 Dec (vetted_positions.csv)", g[1], f(VP["V03"]["dec"]))
    check("V03 epoch (footprints.py EPOCH)", g[2], epoch)

# ---------------------------------------------------------------- 6. unWISE W2
U = {r["g"]: r for r in rd("unwise_survivors_primary.csv")}
verd = {r["g"]: ("excluded" if f(U[r["g"]]["W2_flux_comov"]) - f(U[r["g"]]["flux_pred"]) < f(U[r["g"]]["q02"]) else "consistent") for r in faint}
ok = all(verd[k] == U[k]["w2_verdict"] for k in verd)
out("PASS" if ok else "FAIL", "W2 verdicts of the six faint-tier objects recomputed from flux, prediction and q02", str(sorted(verd.values())))
g = grab(r"dim: \"(\d+) by unWISE W2", "summary row: excluded by W2")
if g:
    check_int("faint-tier objects excluded by unWISE W2", g[0], sum(1 for v in verd.values() if v == "excluded"))
w2_excl = [k for k, v in verd.items() if v == "excluded"]
ok = not any(VP[v]["g"] in w2_excl for v in ("V01", "V02", "V03", "V04"))
out("PASS" if ok else "FAIL", "the W2-excluded objects are distinct from V01-V04", f"groups {w2_excl}")

# ---------------------------------------------------------------- 7. Spitzer IRAC
it = text("irac_check.txt")
zp = float(re.search(r"^ZP = ([\d.]+)", text("irac_check.py"), re.M).group(1))
dw = float(re.search(r"^DW = ([\d.]+)", text("irac_check.py"), re.M).group(1))
irac = {}
for vid in ("V01", "V04"):
    E = rd(f"irac_{vid}_epochs.csv")
    m = re.search(vid + r": (\d+) mosaics.*?combined: comoving flux ([-\d.]+) uJy.*?blank sigma ([\d.]+) uJy.*?q02 ([-\d.]+) uJy.*?"
                  r"recovered [\d.]+ uJy \(([\d.]+) of injected\).*?VERDICT " + vid + r": (\w+)", it, re.S)
    fpred = zp * 1e6 * 10 ** (-0.4 * (f(U[VP[vid]["g"]]["W2_pred_faintest"]) + dw))
    w = [1 / f(e["sigma_uJy"]) ** 2 for e in E]
    raw = sum(wi * f(e["flux_comov_uJy"]) for wi, e in zip(w, E)) / sum(w)
    bc = sum(wi * f(e["snr_comov"]) * f(e["sigma_uJy"]) for wi, e in zip(w, E)) / sum(w)
    irac[vid] = dict(E=E, n=int(m.group(1)), comb=float(m.group(2)), sig=float(m.group(3)), q02=float(m.group(4)), inj=float(m.group(5)),
                     verdict=m.group(6), fpred=fpred, raw=raw, bc=bc)
g = grab(r"(\d+) and (\d+) Spitzer IRAC epochs(); comoving 4\.5 .m flux ([\d.]+) . ([\d.]+) and ([\d.]+) . ([\d.]+) .Jy "
         r"against about ([\d.]+) .Jy predicted", "IRAC sentence")
if g:
    check_int("V01 IRAC epochs (rows of irac_V01_epochs.csv)", g[0], len(irac["V01"]["E"]))
    check_int("V04 IRAC epochs (rows of irac_V04_epochs.csv)", g[1], len(irac["V04"]["E"]))
    check("V01 combined comoving flux (irac_check.txt, uJy)", g[3], irac["V01"]["comb"])
    check("V01 blank-sky sigma (irac_check.txt, uJy)", g[4], irac["V01"]["sig"])
    check("V04 combined comoving flux (irac_check.txt, uJy)", g[5], irac["V04"]["comb"])
    check("V04 blank-sky sigma (irac_check.txt, uJy)", g[6], irac["V04"]["sig"])
    check("V01 flux, independent inverse-variance mean of bias-corrected epochs (approximate)", g[3], irac["V01"]["bc"], tol=3.0,
          note="[the script subtracts the median of combined blank apertures, which the csv does not hold]")
    check("V04 flux, independent inverse-variance mean of bias-corrected epochs (approximate)", g[5], irac["V04"]["bc"], tol=3.0)
    check("predicted 4.5 um flux from W2_pred + 0.2 mag and ZP in irac_check.py (uJy)", g[7], irac["V01"]["fpred"])
for vid in ("V01", "V04"):
    v = irac[vid]
    ok = (v["comb"] - v["fpred"] < v["q02"]) and v["verdict"] == "excluded"
    out("PASS" if ok else "FAIL", f"{vid} IRAC verdict recomputed (flux - predicted < q02)", f"{v['comb'] - v['fpred']:.1f} < {v['q02']} uJy; file says {v['verdict']}")
g = grab(r"\(. (\d+).\s*below prediction\)", "summary row: sigma below prediction")
if g:
    for vid in ("V01", "V04"):
        check(f"{vid}: (predicted - measured) / blank sigma", g[0], (irac[vid]["fpred"] - irac[vid]["comb"]) / irac[vid]["sig"])
g = grab(r"value: \"(\d+) of (\d+)\"", "summary row: excluded")
if g:
    n_ex = sum(1 for v in verd.values() if v == "excluded") + sum(1 for v in irac.values() if v["verdict"] == "excluded")
    check_int("faint-tier objects excluded (W2 + IRAC)", g[0], n_ex)
    check_int("faint-tier objects in all", g[1], len(faint))

# ---------------------------------------------------------------- 8. forced aperture colours
FA = rd("forced_ap.csv")
rule = rd("colour_rule.csv")


def stack(vid, flt):
    rows = [r for r in FA if r["vid"] == vid and r["filt"] == flt and r["flux_nJy"] not in ("", "nan") and r["sigma_nJy"] not in ("", "nan")]
    w = [1 / f(r["sigma_nJy"]) ** 2 for r in rows]
    return sum(wi * f(r["flux_nJy"]) for wi, r in zip(w, rows)) / sum(w), 1 / math.sqrt(sum(w))


cmins = []
for vid, pat in (("V02", r"V02 \(.*?\): forced F087 . F146 = ([\d.]+) . ([\d.]+), bluer than any model \(. ([\d.]+)\)"),
                 ("V03", r"V03 \(.*?unconfirmed\.\*\* Forced F087 . F146 = ([\d.]+) . ([\d.]+)")):
    g = grab(pat, f"{vid} forced colour")
    (m146, s146), (m087, s087) = stack(vid, "f146"), stack(vid, "f087")
    col = 2.5 * math.log10(m146 / m087)
    err = 2.5 / math.log(10) * math.hypot(s087 / m087, s146 / m146)
    cmins.append(interp(f(VP[vid]["mag"]), [f(r["F146"]) for r in rule], [f(r["c087_min"]) for r in rule]))
    if g:
        check(f"{vid} forced F087 - F146 (inverse-variance stack of forced_ap.csv)", g[0], col)
        # accept any usual convention: linear propagation, or the blue-side / red-side magnitude error of the F087 flux
        blue = 2.5 * math.log10(1 + s087 / m087)
        red = -2.5 * math.log10(1 - s087 / m087)
        best = min((err, blue, red), key=lambda e: abs(e - num(g[1])))
        check(f"{vid} error of the forced colour (closest of: propagated {err:.3f}, blue side {blue:.3f}, red side {red:.3f})", g[1], best)
        if len(g) > 2:
            ok = min(cmins) >= num(g[2]) - 0.005 - 1e-9
            out("PASS" if ok else "FAIL", "bluest model F087 - F146 at the object's F146 (colour_rule.csv) is not below the quoted bound",
                f"entry >= {g[2]} | colour_rule.csv gives {cmins[-1]:.3f} at V02's F146")
g = grab(r"V02 \(unconfirmed under the frozen rules\): forced F087 . F146 = ([\d.]+), bluer than any model . V03: ([\d.]+), model-like", "summary row: forced colours")
if g:
    for q, vid in zip(g, ("V02", "V03")):
        (m146, _), (m087, _) = stack(vid, "f146"), stack(vid, "f087")
        check(f"summary: {vid} forced colour", q, 2.5 * math.log10(m146 / m087))

# ---------------------------------------------------------------- 9. release
g = grab(r"\(([\d,]+) keys, re-listed", "release key count")
if g:
    check_int("keys in the re-listing (relist_1085.txt)", g[0], int(re.search(r": (\d+) keys", text("relist_1085.txt")).group(1)))

# ---------------------------------------------------------------- 10. CatWISE, pointings, prior-work rows
CW = rd("catwise_within_10arcmin.csv")
g = grab(r"CatWISE lists only (\d+) rows there", "body: CatWISE rows inside 10'")
if g:
    check_int("CatWISE rows within 10' (catwise_within_10arcmin.csv, separations recomputed)", g[0],
              sum(1 for r in CW if sep_deg(f(r["ra"]), f(r["dec"]), ra0, dec0) * 60 < 10))
g = grab(r"CatWISE2020: (\d+) rows within 10. of Vega \((\d+) at 3-10.\), all W2 ([\d.]+)-([\d.]+) with artefact flags", "known_check: CatWISE")
if g:
    seps = [sep_deg(f(r["ra"]), f(r["dec"]), ra0, dec0) * 60 for r in CW]
    check_int("known_check: CatWISE rows within 10'", g[0], sum(1 for x in seps if x < 10))
    check_int("known_check: of which at 3-10'", g[1], sum(1 for x in seps if 3 <= x < 10))
    check("known_check: brightest W2", g[2], min(f(r["w2mpro"]) for r in CW))
    check("known_check: faintest W2", g[3], max(f(r["w2mpro"]) for r in CW))
    out("PASS" if all(r["cc_flags"] != "0000" for r in CW) else "FAIL", "every CatWISE row within 10' has a contamination flag", str([r["cc_flags"] for r in CW]))
FP = rd("footprints.csv")
g = grab(r"(\d+) pointings around Vega", "identifier: pointings")
if g:
    for flt in ("f062", "f087", "f146"):
        check_int(f"exposures (pointings) in {flt} (footprints.csv)", g[0], len({(r["visit"], r["exp"]) for r in FP if r["filt"] == flt}))
    pts = []
    for r in FP:
        if r["det"] == "wfi01" and r["filt"] == "f146":
            a, d = map(float, r["s_region"].split()[:2])
            if not any(sep_deg(a, d, x, y) * 3600 < 5 for x, y in pts):
                pts.append((a, d))
    check_int("distinct F146 pointings (first corner of detector 1, 5 arcsec grouping)", g[0], len(pts))
g = grab(r"PS1 rows near V03 \(([\d.]+). and ([\d.]+). away\)", "known_check: PS1 rows")
if g:
    ps = sorted(float(ln.split("\t")[0]) for ln in text("v3_ps1.txt").split("\n_r\t")[0].splitlines() if re.match(r"^\s*[\d.]+\t\d{15,}", ln))
    check_int("PS1 rows near V03 (first reply block of v3_ps1.txt)", "2", len(ps))
    if len(ps) == 2:
        check("PS1 row, nearer (arcsec)", g[0], ps[0], tol=0.006)
        check("PS1 row, farther (arcsec)", g[1], ps[1], tol=0.006)

# V01's stray-light epoch: the single-epoch flux, and the inverse-variance mean of the other epochs
g = grab(r"One V01 epoch \(([\d.]+)\) sits on a stray-light streak from Vega and alone reads (\d+) .Jy; without it the flux is (.[\d.]+) .Jy", "V01 stray-light sentence")
if g:
    v1 = [r for r in csv.DictReader(open(os.path.join(A, "irac_V01_epochs.csv"), encoding="utf-8-sig"))]
    hot = max(v1, key=lambda r: float(r["flux_comov_uJy"]))
    rest = [r for r in v1 if r is not hot]
    wsum = sum(1 / float(r["sigma_uJy"]) ** 2 for r in rest)
    mean = sum(float(r["flux_comov_uJy"]) / float(r["sigma_uJy"]) ** 2 for r in rest) / wsum
    check("V01 stray-light epoch (irac_V01_epochs.csv)", g[0], float(hot["epoch"]), tol=0.006)
    check("V01 flux at that epoch (uJy)", g[1], float(hot["flux_comov_uJy"]), tol=0.51)
    check("V01 flux without that epoch (uJy, inverse-variance mean)", g[2], mean, tol=0.06)

# ---------------------------------------------------------------- 11. numbers the attachments cannot give
m = re.search(r"brighter than F146 = (\d+) \(more than about (\d+) M_Jup at 0\.45 Gyr, about (\d+) at 0\.70 Gyr\)", TXT)
out("SKIP", "bright bound of the search in mass", f"entry {' / '.join(m.groups()) if m else '(not found)'}; needs the model tables, which are no longer on disk")

print(f"\n{RES['PASS']} PASS, {RES['FAIL']} FAIL, {RES['SKIP']} SKIP (not recomputable from the attachments)")
sys.exit(1 if RES["FAIL"] else 0)
