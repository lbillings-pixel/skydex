"""verify.py - recompute the numbers on the Skydex page euclid-roman-edfn-white-dwarf-candidates from its attachments.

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
dawn_rows = sorted(int(t[0]) for t in tab if t[11].strip() == "galaxy")
m = re.search(r"galaxy sample\s+\(([#\d, ]+)\)", BODY)
out(m is not None and dawn_rows == sorted(int(x) for x in re.findall(r"#(\d+)", m.group(1))), "page", "DAWN column matches the list in Confidence", dawn_rows, m.group(1) if m else "NOT FOUND")
num("page", "DAWN galaxies: count in the claim", len(dawn_rows), r"classes (\d+) of the 12 as galaxies")
num("page", "DAWN galaxies: summary row", len(dawn_rows), r'value: "(\d+)/12 are galaxies')
m2 = re.search(r"Cosmic DAWN galaxy sample \(tot True\): (\d+) of 12: ([#\d, ]+)", rd("cds_tables.txt"))
dawn_out = sorted(int(x) for x in re.findall(r"#(\d+)", m2.group(2)))
out(dawn_out == dawn_rows and int(m2.group(1)) == len(dawn_rows), "out", "DAWN galaxy-sample members (cds_tables.txt) match the table", dawn_out, dawn_rows)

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
dg = [i for i in dawn_rows if sig[i - 1] > 5]
out(len(dg) == 5 and "Five of those eight move" in BODY, "csv", "DAWN galaxies moving at > 5 sigma in LS", len(dg), "Five")
out(sorted(set(dawn_rows) - set(dg)) == [6, 8, 10] and "For #6, #8 and #10" in BODY, "csv", "DAWN galaxies not above 5 sigma", sorted(set(dawn_rows) - set(dg)), "#6, #8 and #10")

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
ex = []
for fn in ("wd_cal.txt", "wd_cal273.txt"):
    t = rd(fn); zp = get(r"parallax zero-point ([+-][\d.]+) mas", t)
    c, ec = get(r"non-selected blue targets \(control\)\s+n\s+\d+\s+weighted mean parallax ([+-][\d.]+)", t), get(r"non-selected blue targets \(control\)\s+n\s+\d+\s+weighted mean parallax [+-][\d.]+ \+- ([\d.]+)", t)
    ex.append((c + zp, ec, int(get(r"non-selected blue targets \(control\)\s+n\s+(\d+)", t))))  # printed stacks carry the global zero-point; c + zp is raw
wx = [1 / e ** 2 for _, e, _ in ex]; ctl = sum(wi * v for wi, (v, _, _) in zip(wx, ex)) / sum(wx); ectl = 1 / math.sqrt(sum(wx)); nctl_plx = sum(n for _, _, n in ex)
reg, ereg = raw - ctl, math.hypot(eraw, ectl)
num("out", "movers minus stationary blue sources (body)", reg, r"gives \*\*([+-−][\d.]+) ± [\d.]+ mas\*\*", 0.006, fmt="%+.3f")
num("out", "  its error", ereg, r"gives \*\*[+-−][\d.]+ ± ([\d.]+) mas\*\*", 0.006, fmt="%.3f")
num("out", "  claim", reg, r"blue sources by ([+-][\d.]+) \+- [\d.]+ mas", 0.006, fmt="%+.3f")
num("out", "  summary row", reg, r'value: "([+-][\d.]+) \+- [\d.]+ mas above unselected', 0.006, fmt="%+.3f")
num("out", "  corrections", reg, r"movers-minus-control test\s+\(([+-−][\d.]+) ± [\d.]+ mas\)", 0.006, fmt="%+.3f")
num("out", "stationary blue sources: raw stack", ctl, r"stack to ([+-−][\d.]+) ± [\d.]+ mas raw", 0.006, fmt="%+.3f")
num("out", "  its error", ectl, r"stack to [+-−][\d.]+ ± ([\d.]+) mas raw", 0.006, fmt="%.3f")
num("out", "  n", nctl_plx, r"The (\d+) blue point sources that were not selected")
out("stacked parallax of selected blue movers minus stacked parallax" in rd("PLAN.md"), "out", "that test is the one written in PLAN.md", "found", "registered test")
num("out", "matched-subset null mean (plxtests.txt)", get(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean ([+-][\d.]+)", pt), r"of those give ([+-−][\d.]+) ± [\d.]+ mas\s+and none", 1e-9)
num("out", "matched-subset null sd (plxtests.txt)", get(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean [+-][\d.]+, sd ([\d.]+)", pt), r"of those give [+-−][\d.]+ ± ([\d.]+) mas\s+and none", 1e-9)
out(get(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean [+-][\d.]+, sd [\d.]+; fraction >= movers ([\d.]+)", pt) == 0.0, "out", "no matched subset reaches the candidates", "fraction 0", "none reaches")
bl, ebl = stack([p for p in P if p[2] == "wd_cal273.txt"], zflat)
num("out", "blind tile alone", bl, r"blind tile alone \(3 objects\): ([+-−][\d.]+) ± [\d.]+ mas", 0.02, fmt="%+.3f")
num("out", "  its error", ebl, r"blind tile alone \(3 objects\): [+-−][\d.]+ ± ([\d.]+) mas", 0.02, fmt="%.3f")
num("out", "distance at the excess (pc)", 1000 / reg, r"puts them near (\d+) pc", 0.5)
num("out", "  near limit", 1000 / (reg + ereg), r"pc \((\d+)–\d+ pc at 1σ\)", 0.5)
num("out", "  far limit", 1000 / (reg - ereg), r"pc \(\d+–(\d+) pc at 1σ\)", 0.5)
Mv = [f(r, "VIS_AB") - 5 * math.log10(1000 / reg / 10) for r in B]
num("csv", "M_VIS range, bright end", min(Mv), r"M_VIS ([\d.]+)–[\d.]+, the luminosity", 0.051)
num("csv", "M_VIS range, faint end", max(Mv), r"M_VIS [\d.]+–([\d.]+), the luminosity", 0.051)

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
obs, pred = get(r"Standard: selected (\d+) vs predicted ~\d+", pl), get(r"selected 96 -> ~(\d+) per deg2", pl) * get(r"standard area ([\d.]+) deg2, high-motion area", pl)
num("out", "movers selected on the blind tile (PLAN.md)", obs, r"selected (\d+) movers on the blind tile")
num("out", "predicted (PLAN.md: density x area)", pred, r"against about (\d+) predicted", 0.6)
num("out", "Poisson z of the miss", (obs - pred) / math.sqrt(pred), r"a\s+miss of about (\d+)σ", 0.5)
num("out", "blind-tile movers with Gaia motions (PLAN.md)", get(r"(\d+) of the 67 have Gaia PMs and all agree", pl), r"All (\d+) of them with Gaia motions agree")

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
