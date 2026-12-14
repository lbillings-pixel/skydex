"""verify.py - check the numbers on the Skydex page euclid-roman-edfn-white-dwarf-candidates against its attachments.

Usage: python -I -X utf8 verify.py <attachments folder> <entry .md>
Standard library only. Each stated value is read from the page by a regular expression and each computed value from
the attached CSV / txt files; a pattern that is not found is a FAIL. Exit status 1 if any line FAILs.
Tags: [csv] recomputed from catalog.csv or gaia_ids.csv; [out] recomputed from numbers in the attached printed outputs
(the per-epoch tables behind them are not attached); [page] the page against itself (front matter vs body)."""
import sys, os, re, csv, math

att, entry = sys.argv[1], sys.argv[2]
TXT = open(entry, encoding="utf-8").read()
FM, BODY = TXT.split("\n---\n", 1)
rd = lambda fn: open(os.path.join(att, fn), encoding="utf-8").read()
npass = nfail = 0


def out(ok, tag, label, comp, stated):
    global npass, nfail
    npass += bool(ok); nfail += (not ok)
    print("%s [%s] %-66s computed %-24s page %s" % ("PASS" if ok else "FAIL", tag, label, comp, stated))


def num(tag, label, comp, pat, tol=0.0, text=None, fmt="%.4g"):
    m = re.search(pat, TXT if text is None else text, re.S)
    if not m: return out(False, tag, label, fmt % comp, "NOT FOUND")
    s = float(m.group(1).replace(",", "").replace("−", "-"))
    out(abs(comp - s) <= tol + 1e-9, tag, label, fmt % comp, m.group(1))


def get(pat, text, n=1):
    m = re.search(pat, text, re.S)
    if not m: raise SystemExit("pattern not found in an attachment: " + pat)
    return float(m.group(n))


f = lambda r, k: float(r[k]) if r[k] not in ("", "nan") else float("nan")
R = list(csv.DictReader(open(os.path.join(att, "catalog.csv"), encoding="utf-8")))
B = sorted([r for r in R if r["blue_wd_candidate"] == "True"], key=lambda r: f(r, "VIS_AB"))

# ---------------- counts ----------------
num("csv", "movers in catalog.csv", len(R), r"proper motions for (\d+) point sources")
num("csv", "blue candidates (claim)", len(B), r"(\d+) blue movers at VIS")
out(all(not r["gaia_dr3_source_id"] and not r["gaia_dr4_source_id"] for r in B) and re.search(r"no\s+Gaia\s+counterpart", TXT) is not None, "csv", "none of the 12 has a Gaia ID", "0 with an ID", "no Gaia counterpart")
num("csv", "brightest candidate VIS", round(min(f(r, "VIS_AB") for r in B), 1), r"blue movers at VIS ([\d.]+)-[\d.]+", 1e-9)
num("csv", "faintest candidate VIS", round(max(f(r, "VIS_AB") for r in B), 1), r"blue movers at VIS [\d.]+-([\d.]+)", 1e-9)
pms = [f(r, "pm_masyr") for r in B]
num("csv", "slowest candidate (mas/yr)", min(pms), r"move at (\d+)–\d+ mas/yr", 0.5)
num("csv", "fastest candidate (mas/yr)", max(pms), r"move at \d+–(\d+) mas/yr", 0.5)
num("csv", "movers with a Gaia DR3 proper motion", sum(1 for r in R if r["gaia_pmra"] not in ("", "nan")), r"All (\d+) selected movers with a Gaia DR3")
num("csv", "  same, summary row", sum(1 for r in R if r["gaia_pmra"] not in ("", "nan")), r'value: "\d+/(\d+) agree within 3 sigma')
num("csv", "M_min > 8", sum(f(r, "M_VIS_min_bound") > 8 for r in B), r"600 km/s for (\d+) of the 12")
tiers = [r["wd_tier"] for r in B]
num("csv", "strict tier (summary row)", tiers.count("strict"), r"tiers: (\d+) strict")
num("csv", "probable tier (summary row)", tiers.count("probable"), r"strict, (\d+) probable")
num("csv", "blue-only tier (summary row)", tiers.count("blue"), r"probable, (\d+) blue only")

# ---------------- the table ----------------
tab = re.findall(r"^\| (\d+) \| ([\d.]+) \| ([+-][\d.]+) \| (blind|tuned) \| ([\d.]+) \| ([+-][\d.]+) \| ([\d.]+) ± ([\d.]+) \| ([\d.]+) \| (\w+) \| ([^|]*) \| ([^|]*)\|$", BODY, re.M)
out(len(tab) == 12, "csv", "rows in the table", len(tab), 12)
bad = 0
for (i, ra, de, mode, vis, vj, pm, se, mm, tier, ls, dawn), r in zip(tab, B):
    lsx = ("%+.0f mas, %.1fσ" % (f(r, "ls_dr9_offset_along_pm_mas"), f(r, "ls_dr9_sig_along"))) if r["ls_dr9_sig_along"] not in ("", "nan") else None
    ok = (ra == "%.6f" % f(r, "ra_deg") and de == "%+.6f" % f(r, "dec_deg") and (mode == "blind") == (r["tile_mode"] == "blind")
          and vis == "%.2f" % f(r, "VIS_AB") and vj == "%+.2f" % f(r, "VIS_minus_J") and pm == "%.1f" % f(r, "pm_masyr")
          and se == "%.1f" % f(r, "sigma_eff_masyr") and mm == "%.1f" % f(r, "M_VIS_min_bound") and tier == r["wd_tier"]
          and (ls.strip() == lsx if lsx else ls.strip() in ("blended", "not detected", "other source")))
    bad += not ok
    if not ok: print("   mismatch in row", i)
out(bad == 0, "csv", "table rows that differ from catalog.csv", bad, 0)
dawn_rows = sorted(int(t[0]) for t in tab if t[11].strip())
m = re.search(r"\d+ \(([#\d, ]+)\) have its flag\s+`tot`", BODY)
out(m is not None and dawn_rows == sorted(int(x) for x in re.findall(r"#(\d+)", m.group(1))), "page", "DAWN column matches the list in Confidence", dawn_rows, m.group(1) if m else "NOT FOUND")
num("page", "DAWN galaxies: count in the claim", len(dawn_rows), r"has (\d+) of the 12 in its galaxy sample")
num("page", "DAWN galaxies: summary row", len(dawn_rows), r'value: "(\d+)/12 in a published galaxy sample')
num("page", "DAWN galaxies: known-check result", len(dawn_rows), r"Cosmic DAWN catalogue has (\d+) of the 12 in its galaxy sample")
m2 = re.search(r"Cosmic DAWN galaxy sample \(tot True\): (\d+) of 12: ([#\d, ]+)", rd("cds_tables.txt"))
dawn_out = sorted(int(x) for x in re.findall(r"#(\d+)", m2.group(2)))
out(dawn_out == dawn_rows and int(m2.group(1)) == len(dawn_rows), "out", "DAWN galaxy-sample members (cds_tables.txt) match the table", dawn_out, dawn_rows)
dw = rd("dawn_totsamp.txt")
out('"selection of reliable objects"' in BODY and "#Title: selection of reliable objects in the DAWN PL Catalogue" in dw and "selection of reliable objects in the DAWN PL Catalogue" in rd("cds_check.txt"), "out", "VizieR's title of the DAWN table (dawn_totsamp.txt, cds_check.txt)", "found", "quoted")
NB = " ".join(BODY.split())
out('"Category boolean for the total sample"' in NB and "#Column\ttot\t(A5)\tCategory boolean for the total sample" in dw, "out", "VizieR's description of column tot (dawn_totsamp.txt)", "found", "quoted")
out(rd("cds_check.txt").count("J/A+A/708/A104/totsamp") == 12 and "All 12 are in table `totsamp`" in BODY, "out", "all 12 candidates have a row in the table (cds_check.txt)", rd("cds_check.txt").count("J/A+A/708/A104/totsamp"), "All 12")
drow = {int(x[0]): (x[1], x[2], x[3:]) for x in re.findall(r"^\s*(\d+)\s+[\d.]+\s+\d+\s+([\d.]+)\s+([+-][\d.]+)\s+edfn\s+(True|False)\s+(True|False)\s+(True|False)$", dw, re.M)}
out(len(drow) == 12 and sorted(i for i, v in drow.items() if v[2][0] == "True") == dawn_rows, "out", "rows with tot True (dawn_totsamp.txt) match the table", sorted(i for i, v in drow.items() if v[2][0] == "True"), dawn_rows)
out(len(drow) == 12 and all(3600 * math.hypot((float(drow[i + 1][0]) - f(r, "ra_deg")) * math.cos(math.radians(f(r, "dec_deg"))), float(drow[i + 1][1]) - f(r, "dec_deg")) < 0.5 for i, r in enumerate(B)), "csv", "each DAWN row is within 0.5 arcsec of its candidate", "12 of 12" if len(drow) == 12 else len(drow), 12)
out(all(v[2] == ("True", "True", "True") for i, v in drow.items() if i in dawn_rows) and "star-forming and quiescent flags are both set for all eight" in " ".join(BODY.split()), "out", "sf and q both True for the eight", "8 of 8", "both set for all eight")

# ---------------- Legacy Surveys ----------------
sig = [f(r, "ls_dr9_sig_along") for r in B]
n3, n5 = sum(s > 3 for s in sig), sum(s > 5 for s in sig)
num("csv", "LS offset above 5 sigma (claim)", n5, r"show the motion of (\d+) of them at more than 5 sigma")
num("csv", "LS above 5 sigma (summary row)", n5, r'value: "(\d+)/12 above 5 sigma, 1 marginal')
out(n3 - n5 == 1, "csv", "exactly one between 3 and 5 sigma", n3 - n5, 1)
num("csv", "LS above 3 sigma (body)", n3, r"put (\d+) of the 12 behind")
num("csv", "LS above 5 sigma (body)", n5, r"more\s+than 3σ\. (\d+) of those exceed 5σ")
marg = [(i + 1, s) for i, s in enumerate(sig) if 3 < s <= 5]
num("csv", "the marginal one: number", marg[0][0], r"The other one, #(\d+), is marginal")
num("csv", "the marginal one: sigma", marg[0][1], r"is marginal at ([\d.]+)σ", 1e-9)
num("csv", "#8 sigma", sig[7], r"#8 is at ([\d.]+)σ", 1e-9)
out([i + 1 for i, s in enumerate(sig) if s != s] == [6, 11, 12], "csv", "untestable in LS", [i + 1 for i, s in enumerate(sig) if s != s], "#6, #11 and #12")
# DAWN wording after reading the paper (arXiv:2504.17867v1, Sect. 3.1): no unsourced template list, flags hedged
out("Pickles" not in TXT and "Bohlin" not in TXT, "page", "the unsourced list of DAWN stellar templates is gone", "absent", "absent")
out("arXiv:2504.17867" in FM and "arXiv:2504.17867" in BODY, "page", "DAWN paper cited by arXiv number in known check and Confidence", "found", "found")
out("stellar templates of COSMOS2020 (Weaver et al. 2022), which the paper does not list" in NB and "templates of COSMOS2020 (Weaver et al. 2022), which the paper does not list" in FM, "page", "templates described as the paper describes them", "found", "found")
m4 = re.search(r"The (\d+) without `tot` are not thereby classed as stars", NB)
out(m4 is not None and int(m4.group(1)) == sum(1 for v in drow.values() if v[2][0] == "False") == 12 - len(dawn_rows), "out", "rows with tot False (dawn_totsamp.txt), said not to be classed as stars", sum(1 for v in drow.values() if v[2][0] == "False"), m4.group(1) if m4 else "NOT FOUND")
out("Reading that as membership of the paper's galaxy sample is ours" in NB and "by our reading of its flag tot" in FM, "page", "reading of tot labelled as ours", "found", "found")
# the split of the DAWN eight: motion measured twice (ours and Legacy Surveys > 5 sigma) or once
dg = [i for i in dawn_rows if sig[i - 1] > 5]; d3 = sorted(set(dawn_rows) - set(dg))
ids = lambda pat: [int(x) for x in re.findall(r"#(\d+)", re.search(pat, TXT, re.S).group(1))] if re.search(pat, TXT, re.S) else None
out([int(t[0]) for t in tab if t[11].strip() == "star"] == dg, "csv", "table: 'star' = DAWN rows above 5 sigma in LS", dg, "table")
out([int(t[0]) for t in tab if t[11].strip() == "possible galaxy"] == d3, "csv", "table: 'possible galaxy' = the other DAWN rows", d3, "table")
out(ids(r"\*Five are stars\* \(([#\d, ]+)\)") == dg and len(dg) == 5, "csv", "Confidence: the five", dg, ids(r"\*Five are stars\* \(([#\d, ]+)\)"))
out(ids(r"\*Three may be galaxies\* \(([#\d, ]+)\)") == d3 and len(d3) == 3, "csv", "Confidence: the three", d3, ids(r"\*Three may be galaxies\* \(([#\d, ]+)\)"))
out(ids(r"the other \d+ \(([#\d, ]+)\) rest on one measurement") == d3, "csv", "claim: the three", d3, ids(r"the other \d+ \(([#\d, ]+)\) rest on one measurement"))
out(ids(r'dim: "Cosmic DAWN, by our reading of its flag tot; ([#\d, ]+) may be galaxies') == d3, "csv", "summary row: the three", d3, ids(r'dim: "Cosmic DAWN, by our reading of its flag tot; ([#\d, ]+) may be galaxies'))
num("csv", "claim: measured twice", len(dg), r"(\d+) of those \d+ have their motion measured twice")
num("csv", "summary row: move twice", len(dg), r"galaxy sample; (\d+) of them move twice")
own = [f(r, "pm_masyr") / f(r, "sigma_eff_masyr") for r in B]
base = get(r"baseline to Euclid ([\d.]+)-[\d.]+ yr; measured / predicted offset: median [\d.]+ \(robust scatter [\d.]+, n 9\)", rd("ls.txt"))
o5 = [own[i - 1] for i in dg]; s5 = [sig[i - 1] for i in dg]; o3 = [own[i - 1] for i in d3]
p5 = [abs(f(B[i - 1], "ls_dr9_offset_perp_mas")) for i in dg]; r5 = [f(B[i - 1], "ls_dr9_implied_baseline_yr") / base for i in dg]
num("csv", "the five: our PM / sigma, lowest", min(o5), r"measured twice independently: here at ([\d.]+)–[\d.]+σ", 0.051)
num("csv", "the five: our PM / sigma, highest", max(o5), r"measured twice independently: here at [\d.]+–([\d.]+)σ", 0.051)
num("csv", "the five: LS sigma, lowest", min(s5), r"the Legacy Surveys at ([\d.]+)–[\d.]+σ", 1e-9)
num("csv", "the five: LS sigma, highest", max(s5), r"the Legacy Surveys at [\d.]+–([\d.]+)σ", 1e-9)
num("csv", "the five: largest LS offset across the motion (mas)", max(p5), r"at most (\d+) mas across it", 0.5)
num("csv", "the five: LS offset / predicted, lowest", min(r5), r"and at ([\d.]+)–[\d.]+ of the predicted size", 0.0051)
num("csv", "the five: LS offset / predicted, highest", max(r5), r"and at [\d.]+–([\d.]+) of the predicted size", 0.0051)
num("csv", "the three: our PM / sigma, lowest", min(o3), r"our measurement alone \(([\d.]+)–[\d.]+σ\)", 0.051)
num("csv", "the three: our PM / sigma, highest", max(o3), r"our measurement alone \([\d.]+–([\d.]+)σ\)", 0.051)
out(sig[5] != sig[5] and "#6 is blended" in BODY, "csv", "#6 has no LS measurement", "none", "blended")
num("csv", "#8 LS sigma (Confidence)", sig[7], r"#8 is at ([\d.]+)σ and #10", 1e-9)
num("csv", "#10 LS sigma (Confidence)", sig[9], r"and #10 at ([\d.]+)σ with", 1e-9)
num("csv", "#10 LS offset across the motion (mas)", abs(f(B[9], "ls_dr9_offset_perp_mas")), r"#10 at [\d.]+σ with (\d+) mas across", 0.5)
num("page", "galaxies passed by the rule (summary row vs Confidence)", float(re.search(r'value: "(\d+)/\d+ galaxies', FM).group(1)), r"rule passed (\d+) of [\d,]+ galaxies")
num("page", "  of how many", float(re.search(r'value: "\d+/(\d+) galaxies', FM).group(1)), r"rule passed \d+ of ([\d,]+) galaxies")

# ---------------- parallax ----------------
def wdrows(fn):
    t = rd(fn); zp = get(r"parallax zero-point ([+-][\d.]+) mas", t); o = []
    for ln in t.split("\n"):
        p = ln.split()
        if len(p) == 13 and re.fullmatch(r"\d+", p[0]) and 21 <= float(p[3]) < 25.5 and float(p[4]) < 0.5:
            o.append((float(p[9]) + zp, float(p[10]), fn))
    return o
P = wdrows("wd_cal.txt") + wdrows("wd_cal273.txt")
out(len(P) == 12, "out", "per-object parallaxes found in wd_*.txt", len(P), 12)
def stack(S, zp=0.0):
    w = [1 / e ** 2 for _, e, _ in S]
    return sum(wi * (v - zp) for wi, (v, _, _) in zip(w, S)) / sum(w), 1 / math.sqrt(sum(w))
raw, eraw = stack(P)
for lab, pat in (("claim", r"the raw stack is ([+-][\d.]+) \+- [\d.]+ mas"), ("body", r"raw stack of the 12 is ([+-−][\d.]+) ± [\d.]+ mas"), ("summary row", r"raw stack ([+-][\d.]+) \+- [\d.]+;"), ("corrections", r"the raw stack \(([+-−][\d.]+) ± [\d.]+ mas\)")):
    num("out", "raw stack of the 12 (%s)" % lab, raw, pat, 0.006, fmt="%+.3f")
num("out", "  its error", eraw, r"raw stack of the 12 is [+-−][\d.]+ ± ([\d.]+) mas", 0.006, fmt="%.3f")
zflat = get(r"flat blue zero-point ([+-][\d.]+) mas", rd("plxsub.txt"))
head, ehead = stack(P, zflat)
pt = rd("plxtests.txt")
num("out", "stack with the Gaia zero-point, rebuilt", head, r"The figure first posted, ([+-−][\d.]+) ± [\d.]+ mas", 0.02, fmt="%+.3f")
num("out", "  as printed in plxtests.txt", get(r"b_flat_blue\s+movers ([+-][\d.]+) \+-", pt), r"The figure first posted, ([+-−][\d.]+) ± [\d.]+ mas", 1e-9)
num("out", "  its error", ehead, r"The figure first posted, [+-−][\d.]+ ± ([\d.]+) mas", 0.006, fmt="%.3f")
num("out", "  summary row", head, r"with a Gaia zero-point ([+-][\d.]+) \+-", 0.02, fmt="%+.3f")
num("out", "zero-point applied (mas)", -zflat, r"adds a zero-point of ([+-−][\d.]+) mas", 1e-9)
num("out", "share of the first figure that is zero-point (%)", 100 * -zflat / get(r"b_flat_blue\s+movers ([+-][\d.]+) \+-", pt), r"so (\d+)% of it is that correction", 0.5)
num("out", "blue Gaia stars behind the zero-point (checks.txt)", get(r"VIS-J [+-][\d.]+ to [+-][\d.]+: n\s+(\d+)", rd("checks.txt")), r"from (\d+) blue Gaia stars")
ex = []; tile = {}
for fn in ("wd_cal.txt", "wd_cal273.txt"):
    t = rd(fn); zp = get(r"parallax zero-point ([+-][\d.]+) mas", t)
    c, ec = get(r"non-selected blue targets \(control\)\s+n\s+\d+\s+weighted mean parallax ([+-][\d.]+)", t), get(r"non-selected blue targets \(control\)\s+n\s+\d+\s+weighted mean parallax [+-][\d.]+ \+- ([\d.]+)", t)
    ex.append((c + zp, ec, int(get(r"non-selected blue targets \(control\)\s+n\s+(\d+)", t))))  # printed stacks carry the global zero-point; c + zp is raw
    mv, emv = get(r"selected blue movers\s+n\s+\d+\s+weighted mean parallax ([+-][\d.]+)", t), get(r"selected blue movers\s+n\s+\d+\s+weighted mean parallax [+-][\d.]+ \+- ([\d.]+)", t)
    tile[fn] = (mv - c, math.hypot(emv, ec), int(get(r"selected blue movers\s+n\s+(\d+)", t)))  # the zero-point cancels in the difference
wx = [1 / e ** 2 for _, e, _ in ex]; ctl = sum(wi * v for wi, (v, _, _) in zip(wx, ex)) / sum(wx); ectl = 1 / math.sqrt(sum(wx)); nctl_plx = sum(n for _, _, n in ex)
reg, ereg = raw - ctl, math.hypot(eraw, ectl)
num("out", "movers minus unselected blue sources, pooled (body)", reg, r"gives \*\*([+-−][\d.]+) ± [\d.]+ mas\*\*", 0.006, fmt="%+.3f")
num("out", "  its error", ereg, r"gives \*\*[+-−][\d.]+ ± ([\d.]+) mas\*\*", 0.006, fmt="%.3f")
num("out", "  claim", reg, r"blue sources by ([+-][\d.]+) \+- [\d.]+ mas", 0.006, fmt="%+.3f")
num("out", "  summary row", reg, r'value: "([+-][\d.]+) \+- [\d.]+ mas above unselected', 0.006, fmt="%+.3f")
num("out", "  corrections", reg, r"movers-minus-control difference\s+\(([+-−][\d.]+) ± [\d.]+ mas\)", 0.006, fmt="%+.3f")
num("out", "  export pill", reg, r"parallax ([+-][\d.]+) \+- [\d.]+ mas above unselected blue sources \(raw", 0.006, fmt="%+.3f")
num("out", "  export pill, its error", ereg, r"parallax [+-][\d.]+ \+- ([\d.]+) mas above unselected blue sources \(raw", 0.006, fmt="%.3f")
num("out", "  export pill, raw stack", raw, r"above unselected blue sources \(raw ([+-][\d.]+) \+- [\d.]+\)", 0.006, fmt="%+.3f")
out("registered test" not in TXT and "pooled" in BODY, "page", "the pooled figure is not called the registered test", "ok", "pooled")
num("out", "stationary blue sources: raw stack", ctl, r"stack to ([+-−][\d.]+) ± [\d.]+ mas raw", 0.006, fmt="%+.3f")
num("out", "  its error", ectl, r"stack to [+-−][\d.]+ ± ([\d.]+) mas raw", 0.006, fmt="%.3f")
num("out", "  n", nctl_plx, r"The (\d+) blue point sources that were not selected")
PL = rd("PLAN.md")
out("stacked parallax of selected blue movers minus stacked parallax" in PL and "FROZEN before any processing of tile 102158273 (blind confirmation)" in PL and "must be > 0" in PL,
    "out", "PLAN.md Amendment 5 registers movers minus control > 0 for the blind tile", "found", "registered for the blind tile only")
(tun, etun, ntun), (bli, ebli, nbli) = tile["wd_cal.txt"], tile["wd_cal273.txt"]
num("out", "blind tile: movers minus control (wd_cal273.txt)", bli, r"where \d+ objects give ([+-−][\d.]+) ± [\d.]+ mas", 0.006, fmt="%+.3f")
num("out", "  its error", ebli, r"where \d+ objects give [+-−][\d.]+ ± ([\d.]+) mas", 0.006, fmt="%.3f")
num("out", "  objects", nbli, r"where (\d+) objects give")
num("out", "tuned tile: movers minus control (wd_cal.txt)", tun, r"the tuned tile gives\s+([+-−][\d.]+) ± [\d.]+ mas", 0.006, fmt="%+.3f")
num("out", "  its error", etun, r"the tuned tile gives\s+[+-−][\d.]+ ± ([\d.]+) mas", 0.006, fmt="%.3f")
out("+%.2f +- %.2f and +%.2f +- %.2f" % (tun, etun, bli, ebli) in PL, "out", "both as written in PLAN.md", "+%.2f +- %.2f and +%.2f +- %.2f" % (tun, etun, bli, ebli), "PLAN.md")
num("out", "matched-subset null mean (plxtests.txt)", get(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean ([+-][\d.]+)", pt), r"unselected sources give ([+-−][\d.]+) ± [\d.]+ mas\s+and none", 1e-9)
num("out", "matched-subset null sd (plxtests.txt)", get(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean [+-][\d.]+, sd ([\d.]+)", pt), r"unselected sources give [+-−][\d.]+ ± ([\d.]+) mas\s+and none", 1e-9)
out(get(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean [+-][\d.]+, sd [\d.]+; fraction >= movers ([\d.]+)", pt) == 0.0, "out", "no matched subset reaches the candidates", "fraction 0", "none reaches")
num("out", "distance at the excess (pc)", 1000 / reg, r"puts them near (\d+) pc", 0.5)
num("out", "  near limit", 1000 / (reg + ereg), r"pc \((\d+)–\d+ pc at 1σ\)", 0.5)
num("out", "  far limit", 1000 / (reg - ereg), r"pc \(\d+–(\d+) pc at 1σ\)", 0.5)
Mv = [f(r, "VIS_AB") - 5 * math.log10(1000 / reg / 10) for r in B]
num("csv", "M_VIS range, bright end", min(Mv), r"M_VIS ([\d.]+)–[\d.]+, the luminosity", 0.051)
num("csv", "M_VIS range, faint end", max(Mv), r"M_VIS [\d.]+–([\d.]+), the luminosity", 0.051)
out("assumes the unselected sources have zero\nparallax; the parallax scale for blue sources is untested" in BODY, "page", "Inferred states its assumption", "found", "stated")
# Inferred as first posted (from the Gaia-zero-point figure), quoted in Corrections
hp = get(r"b_flat_blue\s+movers ([+-][\d.]+) \+-", pt)
co = r"Inferred: (\d+) pc \((\d+)–(\d+)\), M_VIS ([\d.]+)–([\d.]+) became (\d+) pc \((\d+)–(\d+)\),\s+([\d.]+)–([\d.]+),"
mo = re.search(co, BODY)
if not mo: out(False, "out", "Corrections: Inferred before and after", "-", "NOT FOUND")
else:
    g = [float(x) for x in mo.groups()]
    Mo = [f(r, "VIS_AB") - 5 * math.log10(1000 / hp / 10) for r in B]
    want = [1000 / hp, 1000 / (hp + ehead), 1000 / (hp - ehead), min(Mo), max(Mo), 1000 / reg, 1000 / (reg + ereg), 1000 / (reg - ereg), min(Mv), max(Mv)]
    tol = [0.5, 0.6, 1.6, 0.051, 0.051, 0.5, 0.5, 0.5, 0.051, 0.051]
    out(all(abs(a - b) <= t for a, b, t in zip(want, g, tol)), "out", "Corrections: Inferred before and after", " ".join("%.4g" % w for w in want), " ".join(mo.groups()))

# ---------------- M_min if the blue proper motions are high ----------------
def mmin(r, k=1.0):
    mu = max(k * f(r, "pm_masyr") - 3 * f(r, "sigma_eff_masyr"), 0.1)
    return f(r, "VIS_AB") - 5 * math.log10(600 / (4.74 * mu / 1000) / 10)
tier = lambda m: "strict" if m > 10 else "probable" if m > 8 else "blue"
out(all(abs(mmin(r) - f(r, "M_VIS_min_bound")) < 0.02 for r in B), "csv", "M_min rebuilt from VIS, PM and sigma", "12 of 12 within 0.02", "column M_min")
dm = [mmin(r) - mmin(r, 0.89) for r in B]
num("csv", "fall in M_min at 0.89 x PM, smallest", min(dm), r"M_min falls by ([\d.]+)–[\d.]+ mag", 0.051)
num("csv", "fall in M_min at 0.89 x PM, largest", max(dm), r"M_min falls by [\d.]+–([\d.]+) mag", 0.051)
mv = [(i + 1, tier(mmin(r)), tier(mmin(r, 0.89))) for i, r in enumerate(B) if tier(mmin(r)) != tier(mmin(r, 0.89))]
out(mv == [(8, "probable", "blue"), (12, "strict", "probable")] and "#8 drops from probable to blue and\n  #12 from strict to probable" in BODY, "csv", "tier changes at 0.89 x PM", mv, "#8 probable -> blue, #12 strict -> probable")
num("out", "LS offset / predicted, candidates (ls.txt)", get(r"baseline to Euclid [\d.]+-[\d.]+ yr; measured / predicted offset: median [\d.]+ \(robust scatter [\d.]+, n \d+\).*?measured / predicted offset: median ([\d.]+)", rd("ls.txt")), r"candidates are ([\d.]+) of those", 1e-9)

# ---------------- controls and the blind test ----------------
gn = rd("gaianull.txt")
g21 = sum(int(x) for x in re.findall(r"VIS 21-23: n\s+(\d+)", gn))
agn = 0
for fn in ("chain_cal_log.txt", "chain_cal273_log.txt"):
    t = rd(fn); t = t[t.index("== agn"):]
    agn += sum(int(n) for lo, n in re.findall(r"VIS (\d+)-[\d.]+: AGN n\s+(\d+)", t) if int(lo) >= 21)
num("out", "faint stationary Gaia stars through the rule", g21, r"\((\d+) Gaia stars, \d+ AGN; 0 selected\)")
num("out", "faint AGN through the rule", agn, r"\(\d+ Gaia stars, (\d+) AGN; 0 selected\)")
num("out", "  total", g21 + agn, r"only (\d+) stationary point sources at VIS ≥ 21")
num("out", "Gaia stars made stationary (gaianull.txt)", get(r"total: 0 of (\d+) stationary-equivalent", gn), r"Of ([\d,]+) Gaia stars made\s+stationary")
num("page", "galaxies through the rule (summary row vs body)", float(re.search(r'value: "\d+/(\d+) galaxies', FM).group(1)), r"against ([\d,]+) galaxies")
num("page", "galaxies selected (summary row vs body)", float(re.search(r'value: "(\d+)/\d+ galaxies', FM).group(1)), r"galaxies \((\d+) selected\)")
pl = rd("PLAN.md")
n272, a272, a273 = get(r"standard area [\d.]+ deg2\): selected (\d+) ->", pl), get(r"PREDICTIONS from tile 272 \(standard area ([\d.]+) deg2\)", pl), get(r"standard area ([\d.]+) deg2, high-motion area", pl)
obs, pred = get(r"Standard: selected (\d+) vs predicted ~\d+", pl), n272 * a273 / a272
num("out", "movers selected on the blind tile (PLAN.md)", obs, r"selected (\d+) movers on the blind tile")
num("out", "predicted (PLAN.md: density x area)", pred, r"against about (\d+) predicted", 0.6)
zb = (obs - pred) / math.sqrt(pred + n272 * (a273 / a272) ** 2)
num("out", "miss in sigma, Poisson error of count and prediction", zb, r"a\s+miss of ([\d.]+)σ with the counting error", 0.051)
num("out", "  corrections", zb, r'"outside 2 sigma", is ([\d.]+)σ\.', 0.051)
num("out", "blind-tile movers with Gaia motions (PLAN.md)", get(r"(\d+) of the 67 have Gaia PMs and all agree", pl), r"All (\d+) of them with Gaia motions agree")

# ---------------- front matter and the 2026-12-14 re-check ----------------
num("csv", "fastest candidate (known check)", max(pms), r"The 12 move at most (\d+) mas/yr", 0.5)
num("csv", "  corrections", max(pms), r'"at most 53 mas/yr" now reads (\d+)', 0.5)
e5 = math.hypot(f(B[4], "pmra_euclid_only"), f(B[4], "pmdec_euclid_only"))
out(abs(max(math.hypot(f(r, "pmra_euclid_only"), f(r, "pmdec_euclid_only")) for r in B) - 53) < 0.5, "csv", "53 mas/yr is the largest Euclid-only motion", "%.1f" % e5, "53 was a Euclid-only value")
out(re.search(r"^claim_type: new discovery \(candidates\)$", FM, re.M) is not None and re.search(r"^status: candidate$", FM, re.M) is not None, "page", "claim type and status", "found", "new discovery (candidates); candidate")
sd = re.search(r'^short_description: "(.*)"$', FM, re.M).group(1)
out("unconfirmed white-dwarf candidates" in sd and "stars" not in sd and "pc" not in sd, "page", "short description: no 'stars', no distance", "ok", sd[:40] + "...")
rc = rd("recheck_2026-12-14.txt")
nchk = len(re.findall(r"^  J/\S+\s+control at .*: 1 row\(s\)\s+CHECKED$", rc, re.M))
ncat = len(set(re.findall(r"^  (J/[^/]+/[^/]+/[^/\s]+)/\S+\s+control", rc, re.M)))
ntar = len(re.findall(r'^  #\d+\s+RA [\d.]+ Dec [+-][\d.]+  answered True  rows within 5": 0$', rc, re.M))
num("out", "re-check: VizieR tables with a positive control (recheck file)", nchk, r'no row within 5\\" in (\d+) tables of \d+ catalogues')
num("out", "re-check: catalogues", ncat, r'no row within 5\\" in \d+ tables of (\d+) catalogues')
out(ntar == 12, "out", "re-check: candidates answered with 0 rows within 5 arcsec", ntar, 12)
tp = {(t[1], t[2]) for t in tab}
out({(a, b) for a, b in re.findall(r"^  #\d+\s+RA ([\d.]+) Dec ([+-][\d.]+)", rc, re.M)} == tp, "out", "re-check: positions are the table's", "12 match" , 12)
out("control ok: True" in rc and "the control, these 12 candidates" in rc and 'rows within 5" of any of the 12 candidates: 0' in rc, "out", "re-check: SIMBAD control returned, 0 within 5 arcsec", "found", "no object within 5\"")
out('known_check:\n  date: "2026-12-14"' in FM and "recheck_2026-12-14.txt" in FM.split("reproduce:")[1] and "`recheck_2026-12-14.txt`" in BODY and "dawn_totsamp.txt" in FM.split("reproduce:")[1], "page", "re-check dated, attached and in Corrections", "ok", "2026-12-14")
out("was not a rebuild" in BODY and "has not been rerun" in BODY, "page", "Reproduce says the correction was not a rebuild", "found", "stated")

# ---------------- Gaia IDs ----------------
G = list(csv.DictReader(open(os.path.join(att, "gaia_ids.csv"), encoding="utf-8")))
for rel, kid, kpm in (("DR3", "gaia_dr3_source_id", "gaia_pmra"), ("DR4", "gaia_dr4_source_id", "gaia_dr4_pmra")):
    g = {r["source_id"]: r for r in G if r["release"] == rel}
    ids = [r for r in R if r[kid]]
    okid = sum(r[kid] in g for r in ids)
    okpm = sum(r[kid] in g and (r[kpm] in ("", "nan") or abs(float(g[r[kid]]["pmra"]) - float(r[kpm])) < 0.00051) for r in ids)
    oksep = sum(r[kid] in g and 3600 * math.hypot((float(g[r[kid]]["ra"]) - f(r, "ra_deg")) * math.cos(math.radians(f(r, "dec_deg"))), float(g[r[kid]]["dec"]) - f(r, "dec_deg")) < 1.5 for r in ids)
    num("csv", "%s IDs in catalog.csv" % rel, len(ids), r"of (\d+) Gaia DR3 IDs" if rel == "DR3" else r"of (\d+) DR4 IDs")
    out(okid == len(ids), "csv", "  each is an exact ID in gaia_ids.csv", okid, len(ids))
    out(okpm == len(ids), "csv", "  with the same pmra as the catalogue row", okpm, len(ids))
    out(oksep == len(ids), "csv", "  within 1.5 arcsec of the mover", oksep, len(ids))
    out(not all(int(r[kid]) % 256 == 0 for r in ids), "csv", "  not all multiples of 256 (the float signature)", "ok", "exact")
g3 = {r["source_id"]: r for r in G if r["release"] == "DR3"}
wd = re.findall(r"DR3 (\d{19}) \(G ([\d.]+), ([\d.]+) mas/yr\)", BODY)
out(len(wd) == 3, "page", "unused Gaia white-dwarf candidates named with G and PM", len(wd), 3)
for s, gm, pm in wd:
    r = g3.get(s)
    out(r is not None and "%.2f" % float(r["phot_g_mean_mag"]) == gm and "%.1f" % math.hypot(float(r["pmra"]), float(r["pmdec"])) == pm, "csv", "  %s: G and PM from gaia_ids.csv" % s,
        "missing" if r is None else "%.2f, %.1f" % (float(r["phot_g_mean_mag"]), math.hypot(float(r["pmra"]), float(r["pmdec"]))), "%s, %s" % (gm, pm))
    if r is not None:
        mg = float(r["phot_g_mean_mag"]) + 5 * math.log10(float(r["parallax"]) / 100)
        print("INFO   %s: Gaia parallax %.2f +- %.2f mas, M_G %.1f, BP-RP %s" % (s, float(r["parallax"]), float(r["parallax_error"]), mg, r["bp_rp"]))
print("\n%d PASS, %d FAIL" % (npass, nfail))
sys.exit(1 if nfail else 0)
