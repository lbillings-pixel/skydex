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
def par(start, text, what):  # a whole paragraph or bullet, word for word
    q = [l for l in body.splitlines() if l.startswith(start)]; ok(q == [text], what, f"| expected:\n{text}\n| found:\n{q}")
claim = re.search(r"^claim: '(.*)'$", front, re.M).group(1)
ok(all("'" not in re.match(r"\s*(?:- )?(?:\w+: )?'(.*)'$", l).group(1) for l in front.splitlines() if re.match(r"\s*(?:- )?(?:\w+: )?'.*'$", l)), "front matter: no unescaped quote")
# 1. Webb pairs: the star against its neighbours
T = {}
for r in rd("webb_pairs.csv"): T.setdefault((r["filter_old"], r["mjd_old"], r["filter_new"], r["tile"]), []).append(r)
um = dict(F090W="0.9", F150W="1.5", F200W="2.0", F335M="3.4", F444W="4.4", F770W="7.7", F212N="2.1", F360M="3.6", F430M="4.3"); day = {"59809.8": "Aug 2022", "60326.1": "Jan 2024"}; K = {}
for k, v in T.items():
    m = [(r["role"], 2.5 * math.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"]))) for r in v if float(r["flux_new_uJy"]) > 0]; q = [x for a, x in m if a == "neighbour"]; c = median(q); s = [x for a, x in m if a == "star"]; assert len(s) == 1
    K[k] = (s[0] - c, len(q), 1.4826 * median(abs(x - c) for x in q), max(abs(x - c) for x in q)); has(body, f"| {day[k[1]]} | {k[0]} ({um[k[0]]}) | {k[2]} ({um[k[2]]}) | {K[k][0]:.2f} | {len(q)} | {K[k][2]:.2f} |", f"table row {k[0]} {day[k[1]]}")
LOW = {k[2]: median(2.5 * math.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"])) for r in v if r["role"] == "neighbour" and float(r["flux_new_uJy"]) > 0) for k, v in T.items() if k[0] == k[2]}
ok(len(K) == 7 and len(re.findall(r"^\| (?:Aug|Jan) 20", body, re.M)) == 7 and all(v[0] > .5 for v in K.values()), "seven rows, all fading"); S = next(v for k, v in K.items() if k[0] == "F150W"); ok(S[0] > 5 * S[3], "the 1.5 micron fade is over 5 times the largest neighbour change")
has(front, f"value: '{S[0]:.2f} mag fainter at 1.5 micron in December 2026 than in January 2024'", "summary: same-filter fade"); has(front, f"dim: '{S[1]} neighbours scatter by {S[2]:.2f} mag; largest change {S[3]:.2f} mag'", "summary: neighbours")

def apart(v, r): s = next(q for q in v if q["role"] == "star"); return math.hypot(float(r["east_arcsec"]) - float(s["east_arcsec"]), float(r["north_arcsec"]) - float(s["north_arcsec"]))
near = min(apart(v, r) for k, v in T.items() if k[0] == "F150W" for r in v if r["role"] == "neighbour"); X = [float(r["star_change_since_hubble"]) for r in rd("single_exposures.csv") if r["filter"] == "f150w"]; par("- **Not an image fault:**", f"- **Not an image fault:** {len(X)} single 1.5 micron exposures of December 2026, each aligned on its own, give {min(X):.1f}-{max(X):.1f} mag of fading since Hubble. No star with more than 0.3 of its January 2024 brightness lies within {math.floor(near * 10) / 10:.1f} arcsec. An AI agent that did not know which star was which judged it fainter, point-like and with unchanged neighbours (second round; the first failed its control and was thrown out).", "paragraph: not an image fault")
# 2. K scale, from the star's own fluxes
F = rd("fluxes.csv"); fl = lambda ep, b, src="": next(float(r["flux_uJy"]) for r in F if r["epoch"] == ep and r["band"] == b and src in r["source"]); C = J("kconv.json")
for (b1, t1, b2, _), v in T.items():  # the flux table and the pairs must tell the same change
    s = next(r for r in v if r["role"] == "star"); d = 2.5 * math.log10(float(s["flux_old_uJy"]) / float(s["flux_new_uJy"])) - 2.5 * math.log10(fl("2022-24", b1, "59810" if t1 == "59809.8" else "60326") / fl("Dec 2026", b2)); ok(abs(d) < (.02 if b1 == b2 else .05), f"flux table agrees with the pairs, {b1} {t1}", f"{d:.3f}")
def kmag(w, f):
    u = [math.log(x) for x in w]; y = [math.log(x) for x in f]; g = lambda l: math.exp(y[0] + (y[1] - y[0]) * (math.log(l) - u[0]) / (u[1] - u[0]) if math.log(l) < u[1] else y[1] + (y[2] - y[1]) * (math.log(l) - u[1]) / (u[2] - u[1]))
    x = [2.03 + .34 * i / 399 for i in range(400)]; m = sum(g(l) / l for l in x) / sum(1 / l for l in x); return 2.5 * math.log10(631e6 / m), 2.5 * math.log10(m / g(2.12))
k26, st = kmag((1.501, 2.120, 3.621), [fl("Dec 2026", b) for b in ("F150W", "F212N", "F360M")]); k22, _ = kmag((.903, 1.989, 3.365), [fl("2022-24", "F090W"), fl("2022-24", "F200W"), fl("2022-24", "F335M", "59810")])
def ord_(T_, Av): g = lambda l: l ** -3 / math.expm1(14387.8 / (l * T_)) * 10 ** (-.4 * Av * .114 * (l / 2.2) ** -1.7); x = [2.03 + .34 * i / 399 for i in range(400)]; return 2.5 * math.log10(sum(g(l) / l for l in x) / sum(1 / l for l in x) / g(2.12))
o = [ord_(a, b) for a in (3000, 3500, 4000) for b in (0, 1)]; k0 = C["k_2026_zero_point_only"]; ks = sorted([round(k26, 2), round(k0 - st + min(o), 2), round(k0 - st + max(o), 2)]); N = [r for r in rd("nearinfrared.csv") if r["band"] == "K"]; mg = [float(r["mag"]) for r in N]; faint, bright = max(mg), min(mg); lo, hi = ks[0] - faint, ks[-1] - faint
ok(abs(k26 - C["k_2026_own_spectrum"]) < .011 and abs(k22 - C["k_2022_own_spectrum"]) < .011 and len(mg) == 13 == C["earlier_k_measurements"], "K conversion and number of K measurements"); 
RS = rd("red_stars.csv"); KR = J("kred.json"); fs = KR["star_f212n"]; ok(.3 < fs - (23.9 - 2.5 * math.log10(fl("Dec 2026", "F212N"))) < .45, "F212N aperture magnitude of the star agrees with its flux")
def zp(sel): q = [float(r["ukirt_k"]) - float(r["f212n"]) for r in RS if sel(float(r["ukirt_k"]), float(r["var_l"]))]; v = median(q); return len(q), v, 1.4826 * median(abs(x - v) for x in q), fs + v
inA = lambda k, v: 14.5 < k < 17.2; ok(all(1 <= float(r["f150w_f212n"]) < 1.5 for r in RS), "comparison stars are as red as the star"); Z = {"A": zp(inA), "B": zp(lambda k, v: True), "least variable": zp(lambda k, v: v < .5), "least variable in A": zp(lambda k, v: inA(k, v) and v < .5)}
for a, v in Z.items(): ok(v[0] == KR[a]["stars"] and abs(v[3] - KR[a]["k_2026"]) < .006, f"red stars, {a}")
kr = round(Z["A"][3], 2); lo = kr - faint; ok(1.55 <= lo < hi <= 2.05, "claim range 1.6-2.0 mag"); has(det, f"{Z['A'][0]} with K 14.5-17.2 give {kr:.2f} (zero point {Z['A'][1]:.2f}, scatter {Z['A'][2]:.2f}); all {Z['B'][0]} with any K give {Z['B'][3]:.2f}.", "details: red stars"); has(det, f"the {Z['least variable'][0]} least variable give {Z['least variable'][3]:.2f}, but only {Z['least variable in A'][0]} of those have K 14.5-17.2, and these give {Z['least variable in A'][3]:.2f}. So the gap to the star's own fluxes is unexplained.", "details: gap unexplained")
has(front, f"short_description: 'A known red variable in M33 is now {lo:.1f}-{hi:.1f} magnitudes fainter in K than in any of {len(mg)} dated measurements of 2003-2018'", "short description")
has(front, f"value: '{bright:.1f}-{faint:.1f} in 2003-2018, about {k22:.1f} in August 2022, {kr:.1f}-{ks[-1]:.1f} in December 2026'", "summary: K"); has(det, f"gives {k0:.2f}.", "details: K with the ordinary zero point")
par("- **K is converted, and two ways disagree.**", f"- **K is converted, and two ways disagree.** The star's own Webb fluxes give {ks[0]:.2f}-{ks[-1]:.2f}. The {Z['A'][0]} comparison stars as red as this one give {kr:.2f}, but differ among themselves by {Z['A'][2]:.1f} mag (1 sigma). We could not explain the gap, so we quote the range of both.", "paragraph: K is converted")
u = next(r for r in N if r["source"] == "UHS DR3"); ok(abs(float(u["mjd"]) - 58438) < 1 and bright < float(u["mag"]) < faint, "UHS date and normal brightness"); drift = abs(2.5 * math.log10(fl("2022-24", "F335M", "59810") / fl("2022-24", "F335M", "60326")))
rel = abs(next(v[0] for k, v in K.items() if k[:2] == ("F335M", "60326.1")) - next(v[0] for k, v in K.items() if k[:2] == ("F335M", "59809.8"))); ok(max(drift, rel) < .1, "less than 0.1 mag between August 2022 and January 2024, as measured and against neighbours", f"{drift} {rel}"); Q = J("level15.json"); TM = Q["tmass"]; ok(bright < TM["K"] < faint and TM["date"] == "1997-12-05", "2MASS K of 1997 in the later range")
par("- **When:**", f"- **When:** it was normal in December 1997 (2MASS, K {TM['K']:.1f}) and November 2018 (K {float(u['mag']):.1f}). In August 2022 it was already roughly {k22 - faint:.1f} mag below its earlier range. From then to January 2024 it changed by less than 0.1 mag at 3.4 micron, so most of the later fading came after that.", "paragraph: when")
jj = [float(r["mag"]) for r in rd("nearinfrared.csv") if r["band"] == "J"]; first_ = {b: min((float(r["mjd"]), float(r["mag"])) for r in rd("nearinfrared.csv") if r["band"] == b) for b in "JK"}; ok(first_["J"][1] == max(jj) and first_["K"][1] == faint and abs(first_["J"][0] - first_["K"][0]) < 1 and abs(first_["J"][0] - 52918) < 1 and len(jj) == 3, "J and K faintest on the same night, October 2003")
ZP = {"2MASS": (1594, 1024, 667), "MKO": (1530, 1019, 631)}; fz = lambda z, m_: z * 10 ** (6 - .4 * m_)
def line(z, j, k, l): a, b = fz(z[0], j), fz(z[2], k); return math.exp(math.log(a) + math.log(b / a) * math.log(l / 1.25) / math.log(2.2 / 1.25))
IR = [(r["band"], float(r["mjd"]), float(r["mag"])) for r in rd("nearinfrared.csv") if r["source"] == "UKIRT/UIST"]; close = lambda b, t: min((abs(q[1] - t), q[2]) for q in IR if q[0] == b)[1]
ms = [2.5 * math.log10(fz(z[1], h_) / line(z, close("J", t), close("K", t), 1.63)) for _, t, h_ in [q for q in IR if q[0] == "H"] for z in ZP.values()] + [2.5 * math.log10(fz(1024, TM["H"]) / line(ZP["2MASS"], TM["J"], TM["K"], 1.63))]
e3 = [line(z, max(jj), faint, 1.501) for z in ZP.values()]; rg = (min(e3), max(e3) * 10 ** (.4 * round(max(ms), 2))); bl = [S[0] + 2.5 * math.log10(x / fl("2022-24", "F150W")) for x in rg]; ok(all(abs(a - b) < .011 for a, b in zip(bl, Q["dec2026_below_mag"])) and all(abs(2.5 * math.log10(x / fl("Dec 2026", "F150W")) - LOW["F150W"] - b) < .02 for x, b in zip(rg, bl)), "level below 2003, two ways"); ok(len(ms) == 5 and min(ms) > .1 and all(abs(a - b) < 1 for a, b in zip(rg, Q["range_uJy"])), "October 2003 at 1.5 micron; the straight line is too faint at H on every date", f"{ms} {rg}")
par("- **A large drop", f"- **A large drop at 1.5 micron may be normal.** Its three J magnitudes of 2003-2006 span {max(jj) - min(jj):.1f} mag. From J and K of October 2003, its faintest earlier date, we estimate roughly {round(rg[0], -1):.0f}-{round(rg[1], -1):.0f} uJy at 1.5 micron (a straight line between them was up to {max(ms):.1f} mag too faint where H was also measured). In January 2024 it had {fl('2022-24', 'F150W'):.0f}; December 2026 is {bl[0]:.1f}-{bl[1]:.1f} mag below the 2003 level.", "paragraph: a large drop may be normal")
SV = [float(r["mag"]) for r in rd("spitzer.csv") if r["micron"] == "3.6"]; s_ = J("spitzer_level.json")["3.6"]; raw = 2.5 * math.log10(280.9e6 * 10 ** (-.4 * max(SV)) / fl("Dec 2026", "F360M")); SF = rd("spitzer_field.csv"); so = {b: [2.5 * math.log10(float(r["spitzer_mJy"]) / max(float(r["webb_mJy"]), 1e-4)) for r in SF if r["micron"] == b] for b in ("3.6", "4.5")}; off = {b: median(v) for b, v in so.items()}; s5 = J("spitzer_level.json")["4.5"]; raw5 = 2.5 * math.log10(179.7e6 * 10 ** (-.4 * max(float(r["mag"]) for r in rd("spitzer.csv") if r["micron"] == "4.5")) / fl("Dec 2026", "F430M"))
ok(len(SV) == s_["visits"] and abs(raw - s_["fainter_raw"]) < .006 and abs(raw5 - s5["fainter_raw"]) < .006 and all(abs(off[b] - q["field_offset"]) < .001 and len(so[b]) == q["field_stars"] for b, q in (("3.6", s_), ("4.5", s5))), "levels at 3.6 and 4.5 micron, offsets from the field sources")
a_pos = next(l.split() for l in (A / "search.txt").read_text().splitlines() if l.split()[:1] == ["10632"]); a_x, a_y = float(a_pos[1]), float(a_pos[2]); a_sep = lambda r: 3600 * math.hypot((float(r["ra"]) - a_x) * math.cos(math.radians(a_y)), float(r["dec"]) - a_y); a_near, a_share, a_like, a_cnt, a_300 = {}, {}, {}, {}, {}; a_n5 = sum(r["micron"] == "4.5" for r in rd("spitzer.csv"))
for b, z in (("3.6", raw), ("4.5", raw5)):  # A11: the offset near the star, and of sources like it
    c = [r for r in SF if r["micron"] == b]; a_own = [r for r in c if a_sep(r) < 1.5]; ok(len(a_own) == 1, f"the star is in the field table once, {b}"); a_f0, a_g0 = float(a_own[0]["spitzer_mJy"]), float(a_own[0]["neighbours_mJy"]); a_share[b] = a_g0 / a_f0
    a_lev = lambda v: (len(v), median(v), 1.4826 * median(abs(x - median(v)) for x in v), z - median(v)); a_dif = lambda r: 2.5 * math.log10(float(r["spitzer_mJy"]) / max(float(r["webb_mJy"]), 1e-4))
    a_cnt[b] = sum(a_dif(r) >= z for r in c if 1.5 <= a_sep(r) < 60); a_300[b] = a_lev([a_dif(r) for r in c if 1.5 <= a_sep(r) < 300])
    for d in (30, 60, 120): a_near[b, d] = a_lev([a_dif(r) for r in c if 1.5 <= a_sep(r) < d])
    a_like[b] = a_lev([a_dif(r) for r in c if 1.5 <= a_sep(r) < 120 and .5 * a_f0 < float(r["spitzer_mJy"]) < 2 * a_f0 and float(r["neighbours_mJy"]) <= 1.5 * a_g0])
a_say = lambda b: "; ".join(f"within {d} arcsec {a_near[b, d][1]:.2f} mag ({a_near[b, d][0]} sources, scatter {a_near[b, d][2]:.2f}), leaves {a_near[b, d][3]:.2f}" for d in (30, 60, 120)); a_alike = lambda b: f"{a_like[b][1]:.2f} mag from {a_like[b][0]} sources, leaving {a_like[b][3]:.2f}"
a_fw = [v[0] for k, v in K.items() if k[0] in ("F335M", "F444W")]; ok(len(a_fw) == 3, "three Webb pairs at 3.4-4.4 micron"); par("- **Not only in K:**", f"- **Not only in K:** with Webb alone, the star faded by {min(a_fw):.1f}-{max(a_fw):.1f} mag at 3.4-4.4 micron since 2022-24 (table). It is also {raw:.1f} mag fainter at 3.6 micron than in the faintest of {len(SV)} Spitzer visits of 2004-2011, and {raw5:.1f} mag at 4.5 micron ({a_n5} visits). But most sources look fainter with Webb than with Spitzer: within 1 arcmin of this star by {a_near['3.6', 60][1]:.1f} mag at 3.6 micron and {a_near['4.5', 60][1]:.1f} mag at 4.5 micron (medians), and {a_cnt['3.6']} of {a_near['3.6', 60][0]} and {a_cnt['4.5']} of {a_near['4.5', 60][0]} by at least as much as this star. So the Spitzer comparison alone does not prove that the star is below its earlier range at these wavelengths. details.md gives the offsets.", "paragraph: not only in K"); ok(all(a_cnt[b] == J("spitzer_level.json")[b]["at_least_as_much_within_60"] and abs(a_300[b][1] - J("spitzer_level.json")[b]["within_300"]["offset"]) < .001 for b in a_cnt), "counts and wide offset as in spitzer_level.json")
has(det, f"within 60 arcsec, {a_cnt['3.6']} of {a_near['3.6', 60][0]} at 3.6 micron and {a_cnt['4.5']} of {a_near['4.5', 60][0]} at 4.5 micron look fainter with Webb by at least as much as this star (cuts {raw:.2f} and {raw5:.2f} mag); the scatter there is {a_near['3.6', 60][2]:.2f} and {a_near['4.5', 60][2]:.2f} mag.", "details: single sources as faint"); has(det, f"for all sources within 300 arcsec of the star it is {a_300['3.6'][1]:.2f} mag at 3.6 micron and {a_300['4.5'][1]:.2f} mag at 4.5 micron.", "details: offset within 300 arcsec")
has(det, f"Sources around it, the star itself left out, at 3.6 micron: {a_say('3.6')}. At 4.5 micron: {a_say('4.5')}.", "details: offset near the star"); has(det, f"the neighbours give {100 * a_share['3.6']:.1f}% (3.6 micron) and {100 * a_share['4.5']:.1f}% (4.5 micron) of the star's Spitzer flux", "details: share of neighbours"); has(det, f"show the offset as well: {a_alike('3.6')} at 3.6 micron, {a_alike('4.5')} at 4.5 micron", "details: offset of like sources")
has(det, f"the faintest of {len(SV)} Spitzer visits at 3.6 micron had {280.9e6 * 10 ** (-.4 * max(SV)):.0f} uJy, against {fl('Dec 2026', 'F360M')} in F360M now: {raw:.2f} mag. {len(so['3.6'])} bright sources", "details: level at 3.6 micron"); has(det, f"taking that out leaves {raw - off['3.6']:.2f} mag. At 4.5 micron ({a_n5} visits) the same steps give {raw5:.2f} and {raw5 - off['4.5']:.2f} mag.", "details: level at 4.5 micron")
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
ok(R["K"]["high"] < R["Spitzer"]["low"], "the two ranges do not overlap"); ok(755 <= R["K"]["low"] <= 765 and 955 <= R["Spitzer"]["high"] <= 965, "rough range 760-960 days")
z, a = chi(PJ["all"]["period"], ["K", "3.6", "4.5"], True)[1]["K"]; sw = [2 * chi(P, ["K"], True)[1]["K"][1] for P in range(int(R["K"]["low"]), int(R["K"]["high"]) + 1, 4)]; ks_ = PJ["k_full_swing_K_alone"]; ok(abs(min(sw) - ks_[0]) < .06 and abs(max(sw) - ks_[1]) < .06 and abs(2 * a - PJ["k_full_swing_all"]) < .02, "K swings", f"{min(sw)} {max(sw)} {2 * a}")
par("- **Type of star:**", f"- **Type of star:** published as a red supergiant from its colours, with log L 5.03 (Massey et al. 2021), which is above the usual limit for AGB stars. But its large K swing ({2 * a:.1f} mag in the joint fit, {ks_[0]:.1f}-{ks_[1]:.1f} from the K data alone) and long period look more like a massive, dusty AGB star. There is no spectrum.", "paragraph: type of star")
def bestphase(P, bands): return min((sum_chi(P, i / 50, bands), i / 50) for i in range(50))[1]
def sum_chi(P, ph, bands):
    c = 0
    for b in bands:
        t, m, s = B[b]; f = [-math.cos(2 * math.pi * (x / P - ph)) for x in t]; fm, mm = sum(f) / len(f), sum(m) / len(m); a = max(0, sum((x - fm) * (y - mm) for x, y in zip(f, m)) / sum((x - fm) ** 2 for x in f)); c += sum(((y - mm - a * (x - fm)) / s) ** 2 for x, y in zip(f, m))
    return c
ph = sorted((61395.3 / P - bestphase(P, ["K"])) % 1 for P in range(int(R["K"]["low"]), int(R["K"]["high"]) + 1, 2)); gap = max(b - a for a, b in zip(ph, ph[1:] + [ph[0] + 1])); ok(gap < .1, "the K data alone allow any phase in December 2026", str(gap))
ss = rd("spitzer_single.csv"); odd = min(ss, key=lambda r: float(r["mag"])); B0 = B["4.5"]
def with_(rows): B["4.5"] = (B0[0] + [float(r["mjd"]) for r in rows], B0[1] + [float(r["mag"]) for r in rows], B0[2]); x = {P: chi(P, ["3.6", "4.5"]) for P in range(900, 1001, 5)}; B["4.5"] = B0; b = min(x, key=x.get); return b, x[b]
for nm, rows in (("Spitzer, single exposures added, without the outlier", [r for r in ss if r is not odd]), ("Spitzer, all single exposures added", ss)): b, x = with_(rows); ok(abs(b - PJ[nm]["period"]) <= 10 and abs(x - PJ[nm]["chi2"]) < 2 and all(r["micron"] == "4.5" for r in ss), nm, f"{b} {x}")
has(det, f"That left out {len(ss)} visits with one exposure, all at 4.5 micron (spitzer_single.csv). Five of them change nothing; the sixth, {float(odd['mag']):.2f} mag on MJD {float(odd['mjd']):.0f}, disagrees", "details: visits left out")
# 4. light between 1.5 and 7.6 micron
def light(ep, a, b):
    p = {}
    for r in F:
        if r["epoch"] == ep: p.setdefault(math.log(float(r["micron"])), []).append(float(r["flux_uJy"]) * (10 ** (.4 * LOW.get(r["band"], 0)) if ep == "Dec 2026" else 1))
    x = sorted(p); y = [math.log(sum(p[l]) / len(p[l]) / math.exp(l)) for l in x]; s = 0
    for i in range(1000):
        t = math.log(a) + (i + .5) * math.log(b / a) / 1000; j = max(0, min(len(x) - 2, sum(v <= t for v in x) - 1)); s += math.exp(y[j] + (y[j + 1] - y[j]) * (t - x[j]) / (x[j + 1] - x[j]))
    return s * math.log(b / a) / 1000
fac = light("2022-24", 1.501, 7.639) / light("Dec 2026", 1.501, 7.639); lsun = 1e-29 * 2.998e14 * 4 * math.pi * (0.86 * 3.0857e24) ** 2 / 3.828e33; lost = (light("2022-24", 1.501, 7.639) - light("Dec 2026", 1.501, 7.639)) * lsun; far = light("Dec 2026", 7.639, 20.795) * lsun; ok(.45 < far / lost < .55, "dust seen at 7.6-20.8 micron replaces at most about half"); ok(2.7 < fac < 3, "nearly 3 times less light", str(fac)); save = dict(LOW); LOW.clear(); raw_ = light("2022-24", 1.501, 7.639) - light("Dec 2026", 1.501, 7.639); fr_ = light("2022-24", 1.501, 7.639) / light("Dec 2026", 1.501, 7.639); LOW.update(save); ok(abs(raw_ * lsun / lost - 1) < .01 and abs(fr_ / fac - 1) < .01, "as measured, the loss and the ratio differ by less than 1%", f"{raw_ * lsun / lost} {fr_ / fac}"); ok(all(abs(LOW[b] - v) < .001 for b, v in J("light.json")["dec2026_neighbours_read_fainter_mag"].items()), "flux scale of December 2026")
has(det, f"the neighbours read {LOW['F150W']:.2f} mag (F150W) and {LOW['F090W']:.2f} mag (F090W) fainter than in the earlier images in the same filters, and {-LOW['F770W']:.2f} mag brighter in F770W.", "details: flux scale of December 2026"); has(det, f"{bl[0]:.1f}-{bl[1]:.1f} mag below our estimate for October 2003", "details: level below 2003")
for a, v in PJ.items():
    if isinstance(v, dict) and "chi2" in v: has(det, f"| {a} | {v['points']} | {v['period']:.0f} | {v['low']:.0f}-{v['high']:.0f} | {v['chi2']} for {v['dof']} |", f"details: period table, {a}")
par("- **Light lost:**", f"- **Light lost:** between 1.5 and 7.6 micron it now gives nearly 3 times less light than in 2022-24, a loss of about {round(lost, -2):,.0f} solar luminosities. All its light at 7.6-20.8 micron is now about {round(far, -2):,.0f}. So dust seen there replaces at most about half of the loss, even if none of that light was there before. Dust that shines beyond 21 micron, dust spread unevenly around the star, or pulsation could hide the rest.", "paragraph: light lost")
# 5. the search
Q = (A / "search.txt").read_text(); g = lambda p: [int(x) for x in re.search(p, Q).groups()]; tot, first = g(r"testable stars in all (\d+)")[0], g(r"first time .*?\) (\d+)")[0]; rows = [l for l in Q.splitlines() if re.match(r"\s*\d+ \d+\.\d+ \d+\.\d+ o00\d V ", l)]; mv = sum("MOVED" in l for l in rows); sat = sum("sat150" in l and "MOVED" not in l for l in rows); rest = [l.split()[0] for l in rows if "MOVED" not in l and "sat150" not in l]
ok(len(rows) == g(r"before the moved test (\d+)")[0] and sorted(rest) == ["10632", "5370"], "class V rows"); has(front, f"value: 'None of {tot:,} bright Hubble stars in two Webb fields has vanished'", "summary: search"); par("- **It was picked", f"- **It was picked for its change,** as one of the two largest fades that were not moving stars among {tot:,} stars. The tests of this star were chosen after we had seen it.", "paragraph: picked for its change")
PL = " ".join((A / "prereg.md").read_text("utf8").split()); has(PL, "A star of class F or B with F160W > 15.7 in both epochs and a red colour (F110W-F160W > 0.7) is labelled \"probable AGB variable\" and is only counted. It is never a headline.", "plan: rule for probable AGB variables"); has(PL, "**A4, correction of A3, made AFTER unblinding.**", "plan: A4 was written after the results were seen"); has(PL, "The \"probable AGB variable\" label was written for classes F and B only. Red stars fainter than F160W 15.7 in class V are treated the same way: they are called \"faded behind dust or by pulsation\", not \"vanished\",", "plan: A4 on such stars of class V")
me, two = [re.findall(r"-?\d+\.\d\d(?!\d)", next(l for l in rows if l.split()[0] == r)[34:]) for r in ("10632", "5370")]; f16, d150 = float(me[0]), float(me[4]); cj = float(me[1]) - f16; ok(f16 > 15.7 and cj > .7, "the star meets both limits of the AGB rule"); par("- **Our plan spoke", f"- **Our plan spoke against a page like this.** It labels a star that is fainter than 15.7 in F160W and redder than 0.7 in F110W-F160W a \"probable AGB variable\", which is \"only counted\" and \"never a headline\". The rule was written for two milder classes of change. This star meets both limits ({f16:.2f} and {cj:.2f}) but fell in the class \"vanished\". An amendment written after the results were seen (A4) says that such stars in that class \"are treated the same way\", but spells out only what to call them. The page was made anyway. The owner of this run chose the page after seeing the results; the rule was not mentioned to them then. It was raised in the last check before publication, and the owner kept the page.", "paragraph: the plan's rule"); has(front, f"value: '{d150:.1f} mag fainter at 1.5 micron than expected from the August 2017 images'", "summary: since Hubble"); ok(d150 >= 2.5 and float(me[5]) >= 2.0, "the star met the fixed cuts of class V")
rec = [float(x) for x in re.findall(r"F(?:200W|335M|444W) MJD.*?relative to neighbours -([\d.]+) mag", (A / "second_star.txt").read_text())]; p2 = next(l for l in rows if l.split()[0] == "5370").split(); un = [g(rf"{o} sample H with data (\d+) \| testable for V, F, B: (\d+)") for o in ("o009", "o007")]; UT = J("untested.json"); ok(UT["with_data"] == tot + UT["untested"] and UT["entries_not_tested"] == {"o009": un[0][0] - un[0][1], "o007": un[1][0] - un[1][1]} and sum(UT["entries_not_tested"].values()) == UT["untested"] + UT["of_these_tested_in_the_other_field"] + UT["not_tested_in_both_fields"], "count of untested stars adds up")
par("We compared", f"We compared {tot:,} bright Hubble stars with Webb images of December 2026; {first:,} had not been tested before. {len(rows)} met our fixed cuts for \"vanished\" (2.5 mag or more at 1.5 micron). Of these, {mv} are foreground stars that had moved, {sat} are very bright stars, still there but with saturated images, and two are red stars that are still visible: the star of this page, seen in all eight Webb filters though only weakly at 0.9 micron, and one described in details.md. Another {UT['untested']:,} stars with data could not be tested, for example where exposures are badly aligned.", "paragraph: the search")
has(det, f"Row 5370, at {float(p2[1]):.5f} +{float(p2[2]):.5f}, ", "details: place of the second star"); has(det, f"fell by {float(two[4]):.1f} mag after 2017 but has recovered {sum(rec) / 3:.1f} mag since 2022", "details: second star")
p1 = next(l for l in rows if l.split()[0] == "10632").split(); has(front, f"  ra_deg: {p1[1]}\n  dec_deg: {p1[2]}\n", "coordinates"); he = PJ["h_aug2017_expected"]; par("- **The period is uncertain.**", f"- **The period is uncertain.** UKIRT data alone prefer {R['K']['period']:.0f} days ({R['K']['low']:.0f}-{R['K']['high']:.0f}), Spitzer data alone {R['Spitzer']['period']:.0f} days ({R['Spitzer']['low']:.0f}-{R['Spitzer']['high']:.0f}); the ranges do not overlap. In August 2017 Hubble found the star about {f16 - sum(he) / 2:.0f} mag fainter than the joint fit predicts, so the cycle is not strictly regular. The K data alone allow any phase in December 2026.", "paragraph: period"); ok(f16 - he[1] > .6, "Hubble 2017 mismatch is large for every allowed period")
gt = (A / "gates_final.txt").read_text(); m = re.search(r"GATE 4 same star, both tiles: (\d+) stars.*above 0\.6: (\d+)", gt); g1 = (A / "control_final.txt").read_text(); s1 = [100 * float(re.search(rf"^{re.escape(a)} .*?G \(535\) .*?'S': ([\d.]+)", g1, re.M).group(1)) for a in ("+1.0", "-1.0")]; ok(int(m.group(2)) == 1 and max(s1) < 70, "two checks failed as written")
par("- **Two of our four checks", f"- **Two of our four checks before the search failed as written.** {m.group(2)} of {m.group(1)} stars seen in both fields differed by more than 0.6 mag (allowed: none). Planted 1 mag changes of supergiants were found in {s1[0]:.1f}% and {s1[1]:.1f}% of cases (required: 70%). Our plan then required dropping the star classes concerned. The owner of this run kept those for vanished, strongly faded and brightened stars after seeing the results. The cuts were also changed after early runs of these checks, before the search.", "paragraph: failed checks")
# 6. image judge, round 2
key = {k["picture"]: k for k in J("judge_r2_key.json")}; res = {}
for l in (A / "judge_r2_answers.txt").read_text("utf8").splitlines()[1:]:
    q = [x.strip() for x in l.split("|")]; k = key[int(q[0])]; later = "A" if k["A"] == "later" else "B"; res.setdefault(k["kind"], []).append((q[1] == f"{later} fainter", q[1] == "same", q[2], q[3]))
ok(res["star 10632"] == [(True, False, "yes", "yes")] and sum(x[1] for x in res["constant"]) == 8 == len(res["constant"]) and sum(x[0] for x in res["fade 2.15"]) == 3, "image judge, round 2"); has(det, "Round 1 failed its control:", "round 1 disclosed")
# details: planted changes and controls, from the logs
ct = (A / "control_final.txt").read_text(); pl = lambda lab, c: (re.search(rf"^{re.escape(lab)}\s+n (\d+)\s+all (\{{.*?\}})", ct, re.M), c); fr = lambda lab, c: 100 * float(re.search(rf"'{c}': ([\d.]+)", pl(lab, c)[0].group(2)).group(1))
has(det, f"{fr('erased', 'V'):.2f}% of erased stars were called vanished, {fr('+2.0', 'F'):.2f}% of 2 mag fades and {fr('-2.0', 'B'):.2f}% of 2 mag brightenings were found; no unchanged star was put in a class ({pl('none', 'V')[0].group(1)} planted).", "planted changes"); ok(all(fr("none", c) == 0 for c in "VFBS"), "no false class")
has(det, "rank test p = " + re.search(r"rank test p = (\S+)", gt).group(1), "known Miras"); g4 = re.search(r"F212N, all brightnesses: (\d+) stars.*?above 0\.6: 0\n.*?both tiles: (\d+) stars, above 0\.6 in both bands: 0", gt, re.S); has(det, f"none did in F212N ({g4.group(1)}) or in both bands ({g4.group(2)}).", "gate 4, other bands")
for ep, a, b in (("2003-07", 1.501, 4.421), ("2022-24", 1.501, 4.421), ("Dec 2026", 1.501, 4.421), ("2022-24", 1.501, 7.639), ("Dec 2026", 1.501, 7.639), ("Dec 2026", .903, 20.795)):
    v = light(ep, a, b) * 1e-29 * 2.998e14 * 4 * math.pi * (0.86 * 3.0857e24) ** 2 / 3.828e33; w = J("light.json")[f"L_{a:.1f}_{b:.1f}_{ep}"]; ok(abs(v / w - 1) < .005 and str(w) in det, f"light {ep} {a}-{b}", f"{v} {w}")
# 7. the claim, the outlook and the prior work, word for word
nx = [x[:4] for v in PJ["next_maximum_if_cycle_goes_on"].values() for x in v]; me2 = float(next(r for v in T.values() for r in v if r["filter_new"] == "F212N" and r["role"] == "star")["flux_new_uJy"])
cl = sorted((apart(v, r), float(r["flux_new_uJy"]) / me2) for v in T.values() for r in v if r["filter_new"] == "F212N" and r["role"] == "neighbour"); cl = [q for q in cl if q[0] < 1.7]; rt = [q[1] for q in cl]; ok(len(cl) == 3 and min(rt) > 1, "three brighter stars close by"); ok(61395.3 + R["Spitzer"]["high"] < 62502 and max(nx) == "2029", "one cycle ends in 2029")
ok(claim == f"The luminous red variable star 2MASS J01335316+3038389 in the galaxy M33 has faded far below its earlier range. In Webb images of December 2026 its K magnitude, converted from Webb filters, is {lo:.1f}-{hi:.1f} mag fainter than the faintest of {len(mg)} dated K measurements available to us from 2003 to 2018. At 1.5 micron it lost {S[0]:.2f} mag between January 2024 and December 2026, in the same Webb filter and against {S[1]} neighbouring stars. A drop of that size may be normal for this star; what is unusual is the level it reached. It is still visible at its old place, so it has not vanished. The star was already known to vary, and our fits give periods of roughly 760-960 days. The cause is open: new dust, an unusually deep minimum or a real loss of light.", "claim, word for word")
par("One K image", f"One K image with a resolution of about 0.3 arcsec. Three stars at {cl[0][0]:.1f}-{cl[-1][0]:.1f} arcsec are now each {min(rt):.1f}-{max(rt):.1f} times brighter than this one at 2.1 micron, so an ordinary image from the ground would blend them and suggest a recovery. If the old cycle still runs, the star should brighten again within one cycle, by {max(nx)}; its phase is not known well enough to say more. If it stays near its present level, this is no ordinary minimum.", "paragraph: what would settle it")
LR = J("lowres.json"); ok(LR["season_offset_arcsec"][0] > 1.5 and LR["ztf_offset_from_star"] > 1 and LR["w1_mJy"] * 1000 > 1.8 * fl("2003-07", "3.6"), "NEOWISE and ZTF blend the star")
par("Known as variable", f"Known as variable from UKIRT (Javadi et al. 2011, 2015) and in r and i (Hartman et al. 2006); also in Maravelias et al. 2026 as a probable red supergiant. We found no report of this fading. SIMBAD has no entry within 4 arcsec. Gaia DR4 has a variable star {LR['gaia_neighbour_offset']:.1f} arcsec away but not this one. NEOWISE and ZTF do not separate it from its neighbours. Not checked: the newest UKIRT table (Alizadeh et al., arXiv 2610.37591, not yet public), the light curve of Hartman et al. (download failed), ADS, TNS and ATel. Related Skydex pages on other stars: hst-f814w-faders-infrared-219, m33-rsg-optical-infrared-fade, rsg-m33-lmc-great-dimmings-2026, m31-m33-three-massive-star-episodic-events.", "paragraph: prior work")
par("Fading is relative", f"Fading is relative to the median of neighbouring stars in the same images. Where the two filters differ, the numbers are only approximate for so red a star. At 0.9 micron the star is now barely above the noise, so {next(v[0] for k, v in K.items() if k[0] == 'F090W'):.2f} is rather a lower limit.", "paragraph: filters")
# the whole front matter, with the numbers computed above
code = "findings/code/m33-hubble-webb-changed-stars"; me = "'@lbillings-pixel with Claude (Anthropic)'"; want = f"""id: m33-hubble-webb-changed-stars
name: 'Deep fading of the variable star 2MASS J01335316+3038389 in M33'
short_description: 'A known red variable in M33 is now {lo:.1f}-{hi:.1f} magnitudes fainter in K than in any of {len(mg)} dated measurements of 2003-2018'
claim: '{claim}'
claim_type: measurement
status: candidate
kind: variable-star
moving: false
discoverer: {me}
discovered_date: '2026-12-24'
viewer: figure
images:
  figure: findings/assets/m33-hubble-webb-changed-stars/fade.webp
  figure_caption: 'Top: the star in 2017, 2024 and 2026 (2.4 arcsec wide, north up; the two Webb images share one brightness scale). Bottom: K magnitudes; the Webb values are converted from other filters'
coords:
  ra_deg: {p1[1]}
  dec_deg: {p1[2]}
identifiers:
- '2MASS J01335316+3038389'
- '[HBS2006] 232731'
summary_rows:
- label: K magnitude
  value: '{bright:.1f}-{faint:.1f} in 2003-2018, about {k22:.1f} in August 2022, {kr:.1f}-{ks[-1]:.1f} in December 2026'
  dim: 'Webb values converted from other filters'
- label: Same Webb filter
  value: '{S[0]:.2f} mag fainter at 1.5 micron in December 2026 than in January 2024'
  dim: '{S[1]} neighbours scatter by {S[2]:.2f} mag; largest change {S[3]:.2f} mag'
- label: Since Hubble
  value: '{d150:.1f} mag fainter at 1.5 micron than expected from the August 2017 images'
- label: Search behind it
  value: 'None of {tot:,} bright Hubble stars in two Webb fields has vanished'
credit:
  found_by: {me}
  measured_by: {me}
  observed_by: 'JWST programs 2128, 3436 and 9622; HST program 14610 (PHATTER); UKIRT (Javadi et al. 2011; UHS DR3); Spitzer; 2MASS'
data:
  survey: JWST, HST, UKIRT, Spitzer and 2MASS archives
  release: 'MAST public products and VizieR tables as of 2026-12-24'
known_check:
  date: '2026-12-25'
  sources: [Skydex and its open PRs, SIMBAD, VizieR tables, arXiv, Zenodo, GitHub, VSX]
  result: 'Known as a variable; no report of this fading found'
reproduce:
  command: python3 {code}/verify.py {code} findings/m33-hubble-webb-changed-stars.md
  files:
  - path: {code}/verify.py
    label: Recompute the numbers on this page from the tables (Python 3, no packages)
  - path: {code}/details.md
    label: Every test, failure and amendment
  - path: {code}/prereg.md
    label: Plan written before the search, with all later changes
"""
a_, b_ = front.splitlines(), want.splitlines(); ok(a_ == b_, "front matter, line by line", str([(x, y) for x, y in zip(a_, b_) if x != y][:2]) + f" {len(a_)} {len(b_)} lines")
ok([l for l in body.splitlines() if l.startswith("## ")] == [f"## {x}" for x in ("Measured", "Inferred", "Caveats", "The search", "What would settle it", "Prior work", "Reproduce")], "headings"); tl = [l for l in body.splitlines() if l.startswith("|")]
ok(tl[:2] == ["| First date | Filter then (micron) | Filter in Dec 2026 (micron) | Fading (mag) | Comparison stars | Their scatter (mag) |", "|---|---|---|---|---|---|"] and len(tl) == 9, "table header")
hs = re.search(r"commit ([0-9a-f]{40})\), as were the cuts finally used \(commit ([0-9a-f]{40})\)", body); hs = hs.groups() if hs else ("?", "?"); has(det, f"commit {hs[0]}; changed by A1-A3 after runs of the checks, commit {hs[1]}, before the search)", "commits agree with details.md")
par(f"{code}/details.md lists", f"{code}/details.md lists every test, failure and amendment. The plan was committed before the search (commit {hs[0]}), as were the cuts finally used (commit {hs[1]}).", "paragraph: reproduce"); cd = [l for l in det.splitlines() if l.startswith("Code and history: ")]; cp = [l for l in body.splitlines() if l.startswith("Code and history: ")]; ok(len(cp) == 1 and cp == cd and bool(re.fullmatch(r"Code and history: https://github\.com/lbillings-pixel/skydex/tree/[0-9a-f]{40}/analysis/m33-hubble-webb-changed-stars", cp[0])), "code link, the same as in details.md")
UO = J("uhs_offset.json"); has(det, f"so on the older scale the star was at {UO['k_seen'] - UO['offset']:.2f}.", "2018 K on the older scale")
kn = ("- **Not an", "- **Not only", "- **When:", "- **Light lost", "- **Type of", "- **A large", "- **The period", "- **K is", "- **It was", "- **Our plan spoke", "- **Two of", "We compared", "One K image", "Known as variable", "Fading is relative", f"{code}/details.md lists", "Code and history: ", "|", "## "); st_ = [l[:60] for l in body.splitlines() if l and not l.startswith(kn)]; ok(not st_, "no text on the page that is not checked here", str(st_))
ok(len({r["band"] for r in F if r["epoch"] == "Dec 2026"}) == 8, "eight Webb filters")
print(f"{n - bad} PASS, {bad} FAIL"); sys.exit(bad > 0)
