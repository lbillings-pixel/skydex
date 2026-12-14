"""verify.py for the Skydex entry roman-1020-lens-search-null (version corrected 2026-12-14).
Standard library only. Usage: python verify.py [attachments_folder [entry.md]]
With no arguments it reads the folder this file is in and ../../roman-1020-lens-search-null.md.
Recomputes the page's numbers from the attached CSV and text files and compares them with what the page says.
Prints PASS / FAIL per number (SKIP where the inputs are not attached); exits 1 on any FAIL.
Both sides are read in code: the page by regular expression, the other side from the attachments."""
import csv, math, os, re, sys
ATT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
ENTRY = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ATT, "..", "..", "roman-1020-lens-search-null.md")
rd = lambda f: open(os.path.join(ATT, f), encoding="utf-8").read()
tab = lambda f: list(csv.DictReader(open(os.path.join(ATT, f), newline="", encoding="utf-8")))
E = open(ENTRY, encoding="utf-8").read()
res = {"PASS": 0, "FAIL": 0, "SKIP": 0}
def out(status, name, entry_val, got, note=""):
    res[status] += 1; print(f"{status:4s} | {name:62s} | page {entry_val} | recomputed {got}" + (f" | {note}" if note else ""))
def ent(pat, cast=float, n=1):
    m = re.search(pat, E, re.S)
    if not m: return None
    g = [x if cast is str else cast(x.replace(",", "").rstrip(".")) for x in m.groups()]; return g[0] if n == 1 else g
def chk(name, entry_val, got, tol=None, note=""):
    if entry_val is None: return out("FAIL", name, "NOT FOUND ON PAGE", got, note)
    if isinstance(entry_val, (list, tuple)): ok = len(entry_val) == len(got) and all((a == b) if isinstance(a, str) else abs(a - b) <= (tol or 0) + 1e-9 for a, b in zip(entry_val, got))
    elif isinstance(entry_val, str): ok = entry_val == got
    else: ok = abs(entry_val - got) <= (tol or 0) + 1e-9
    out("PASS" if ok else "FAIL", name, entry_val, got if not isinstance(got, float) else round(got, 4), note)
def skip(name, entry_val, why): out("SKIP", name, entry_val, "-", why)
fm = lambda pat, f, cast=float: [cast(x.rstrip(".")) for x in re.search(pat, rd(f), re.S).groups()]
def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; hw = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return c - hw, c + hw

# ---------- cells and coverage (lenscov.txt, knownrecov.txt, colourloss.txt) ----------
LC = rd("lenscov.txt"); hdr = LC.splitlines()[0].split()[3:11]; rows = {}
for m in re.finditer(r"^(\d{3}[mp]\d{2})\s+(\d+)\s+\([^)]*\)\s+(.+)$", LC, re.M):
    rows[m.group(1)] = (int(m.group(2)), [tuple(map(int, x.split("/"))) for x in m.group(3).split()])
ncell = sum(v[0] for v in rows.values())
chk("searched cells (claim)", ent(r"pixel search of (\d+) Roman"), ncell, 0, "sum of n_cells in lenscov.txt")
chk("searched cells (summary row)", ent(r'value: "(\d+) sky cells'), ncell, 0)
c2, c3 = ent(r"round 2 \((\d+) cells", int), ent(r"round 3 \(the other (\d+) cells", int)
chk("round 2 + round 3 cells = searched cells", float((c2 or 0) + (c3 or 0)), float(ncell), 0)
chk("round-3 cells", c3, fm(r"nominal area: (\d+) cells", "r3_final.txt", int)[0], 0)
none6 = [f for f, v in rows.items() if all(b == 0 for _, b in v[1])]
des = [i for i, h in enumerate(hdr) if not h.startswith("J_ApJ_894") and not h.startswith("J_ApJ_909")]
desf = sorted(f for f, v in rows.items() if any(v[1][i][1] > 0 for i in des))
chk("fields reached by DES/DELVE lists, of searched fields", ent(r"DES/DELVE lists reach (\d+) of the (\d+) searched fields", int, 2), [len(desf), len(rows)], 0)
chk("fields (cells) with no list entry within 6 deg", ent(r"; (\d+) fields \((\d+) cells\) have no entry of any list", int, 2), [len(none6), sum(rows[f][0] for f in none6)], 0)
KR = rd("knownrecov.txt"); nent = [int(x) for x in re.findall(r"^J/\S+.*?\s(\d+) entries", KR, re.M)]
chk("lens catalogues, entries (known_check)", ent(r"2026-12-10: (\d+) lens-candidate catalogues .*?Zaborowski\+2023\), ([\d,]+) entries", int, 2), [len(nent), sum(nent)], 0)
chk("lens catalogues (body)", ent(r"the only entry of (\d+) lens catalogues"), len(nent), 0)
chk("entries inside a searched cell", ent(r"(\d+) entry inside a searched cell"), sum(int(x) for x in re.findall(r"entries inside a searched cell: (\d+)", KR)), 0)
ng, nn = fm(r"A/B/C-graded reals \(both rounds\): (\d+); within 3\" of any catalogue entry: (\d+)", "knownrecov.txt", int)
chk("A/B/C-graded galaxies", ent(r"none within 3\\\" of the (\d+) A/B/C-graded galaxies"), ng, 0)
jr, jd = fm(r"'ra': ([.\d]+), 'dec': ([-.\d]+)", "knownrecov.txt")
chk("Jacobs+2019 candidate RA, Dec", ent(r"Jacobs\+2019 table 5 \(RA ([\d.]+), Dec ([-\d.]+)\)", float, 2), [jr, jd], 1e-7)
cl_n, cl_kept, cl_lost = fm(r"cuts: (\d+) .*?\(kept\): (\d+) .*?lost to the 3 px match: (\d+)", "colourloss.txt", int)
chk("colour-match loss: lost, of, percent", ent(r"([\d,]+) of ([\d,]+) catalogue rows \(([.\d]+)%\) passing the other cuts", float, 3), [cl_lost, cl_n, 100 * cl_lost / cl_n], 0.05)
u, a = ent(r"the ([\d,]+) of ([\d,]+) cells not searched", int, 2) or (None, None)
chk("unsearched = all cells - searched (arithmetic only; cells.csv not attached)", float(u) if u else None, float(a - ncell) if a else float("nan"), 0)

# ---------- 2026-12-14 audit: unique area and galaxies never scored (dedup_audit.txt, dedup_audit_fields.csv) ----------
DA = rd("dedup_audit.txt"); FL = tab("dedup_audit_fields.csv")
u_all = sum(float(r["union_deg2"]) for r in FL); u_r2 = sum(float(r["union_r2_deg2"]) for r in FL); u_r3 = sum(float(r["union_r3_deg2"]) for r in FL)
chk("fields in the audit table = searched fields; cells sum", [float(len(FL)), float(sum(int(r["cells"]) for r in FL))], [float(len(rows)), float(ncell)], 0)
chk("unique area, round 3 adds (body) from the per-field table", ent(r"Unique area ([.\d]+) deg2; round 3 adds ([.\d]+)", float, 2), [u_all, u_all - u_r2], 0.006)
chk("unique area (claim)", ent(r"sky cells \(([.\d]+) deg2\)"), u_all, 0.05); chk("unique area (summary row)", ent(r'sky cells, ([.\d]+) deg2"'), u_all, 0.006)
chk("unique area (Corrections)", ent(r"more than once; it is ([.\d]+)\."), u_all, 0.006)
chk("audit text totals agree with its per-field table", fm(r"union of all searched cells: ([.\d]+) deg2.*?union of round-2 cells ([.\d]+) deg2; union of round-3 cells ([.\d]+) deg2", "dedup_audit.txt"), [u_all, u_r2, u_r3], 0.002)
scale = fm(r"pixel scale from the fits: median ([.\d]+) arcsec/px", "dedup_audit.txt")[0]
chk("pixel scale: page against the audit's own fits", ent(r"the WCS gives ([.\d]+):"), scale, 0.0005)
chk("nominal area first quoted (Corrections)", ent(r"\*\*Area\*\* was ([.\d]+) deg2"), ncell * (5000 * scale / 3600) ** 2, 0.01)
ST = rd("r3_stats.txt")
t2, k2, p2, i2 = fm(r"round 2: targets (\d+), kept (\d+), passing arc>=16.6: (\d+) .*?injections (\d+)", "r3_stats.txt", int)
t3, k3, p3, i3 = fm(r"round 3: targets (\d+), kept (\d+), passing arc>=16.6: (\d+) .*?injections (\d+)", "r3_stats.txt", int)
u3, u23 = fm(r"round 3: kept \d+ rows = (\d+) unique.*?rounds 2\+3: kept \d+ rows = (\d+) unique", "r3_final.txt", int)
n_sc = sum(int(r["scored"]) for r in FL); n_hi = sum(int(r["never_scored"]) for r in FL)
chk("scored galaxies: audit table against r3_stats.txt target rows", float(n_sc), float(t2 + t3), 0)
chk("scored, kept after vetoes (body)", ent(r"F087 match: ([\d,]+) target rows scored, ([\d,]+) unique galaxies kept", int, 2), [t2 + t3, u23], 0)
chk("unique galaxies (claim, short description, summary row)", [ent(r"around ([\d,]+) bright smooth galaxies"), ent(r"Lens search around ([\d,]+) galaxies in early"), ent(r'dim: "([\d,]+) unique galaxies kept of')], [u23] * 3, 0)
rows_cat, removed = fm(r"\(o3/colourloss.txt\): (\d+); rows removed by the de-duplication: (\d+)", "dedup_audit.txt", int)
chk("audit's catalogue rows = colourloss.txt kept rows; removed = rows - scored", [float(rows_cat), float(removed)], [float(cl_kept), float(cl_kept - n_sc)], 0)
reps = fm(r"scored galaxies in a further searched zone (\d+); never-scored galaxies in a second searched zone (\d+); two-key objects (\d+)", "dedup_audit.txt", int)
n_lo = removed - sum(reps); p_lo, p_hi = 100 * n_lo / (n_lo + n_sc), 100 * n_hi / (n_hi + n_sc)
chk("never scored: lower %, upper %, lower n, upper n (body)", ent(r"That lost (\d+)-(\d+)% of eligible galaxies inside searched cells \(([\d,]+)-([\d,]+); bounds", float, 4), [p_lo, p_hi, n_lo, n_hi], 0.5)
chk("never scored % (claim)", ent(r"among scored galaxies; (\d+)-(\d+)% of eligible", float, 2), [p_lo, p_hi], 0.5)
chk("never scored % (summary row, Corrections)", (ent(r"F158 16.5-20.5 · (\d+)-(\d+)% of eligible", float, 2) or [None, None]) + (ent(r"\*\*Never scored\*\* galaxies \((\d+)-(\d+)%\)", float, 2) or [None, None]), [p_lo, p_hi, p_lo, p_hi], 0.5)
chk("audit text bounds agree with this arithmetic", fm(r"UPPER estimate \(geometry\): (\d+) /.*?LOWER bound: .*? = (\d+) galaxies", "dedup_audit.txt"), [n_hi, n_lo], 0)

# ---------- recall (r3_final.txt, r3_unblind.txt, r3_inj_min.csv, r3_real_min.csv, r3_psf_borrow.csv, entry_recall_table.csv) ----------
chk("round-3 injections (body, summary row)", [ent(r"round 3; ([\d,]+) injected SIS"), ent(r'dim: "round 3, ([\d,]+) injected')], [i3, i3], 0)
sr, sb, sf = fm(r"score recall \(hosts not passing alone\): all ([.\d]+), arcs <23.5 ([.\d]+), >=23.5 ([.\d]+)", "r3_final.txt")
R = tab("r3_real_min.csv"); I = tab("r3_inj_min.csv"); host = {(r["cell"], r["k"]): float(r["arc"]) for r in R}
S = [r for r in I if host[(r["cell"], r["k"])] < 16.6]; rec = lambda sel: sum(float(r["arc"]) >= 16.6 for r in sel) / len(sel)
chk("injections: csv rows against r3_stats.txt", float(len(I)), float(i3), 0)
chk("score recall bright / faint (body), recomputed from the injection table", ent(r"Score recall is ([.\d]+) for arcs brighter than 23.5 and ([.\d]+) fainter", float, 2),
    [rec([r for r in S if float(r["m158_arc"]) < 23.5]), rec([r for r in S if float(r["m158_arc"]) >= 23.5])], 0.0006)
chk("score recall all / bright / faint: r3_final.txt against the injection table", [sr, sb, sf], [rec(S), rec([r for r in S if float(r["m158_arc"]) < 23.5]), rec([r for r in S if float(r["m158_arc"]) >= 23.5])], 0.0006)
chk("score recall bright / faint (summary row)", ent(r'value: "([.\d]+) \(arcs < 23.5\) · ([.\d]+) \(fainter\)"', float, 2), [sb, sf], 0.005)
UB = rd("r3_unblind.txt"); ebk, ebn = [int(v) for v in re.search(r"arc mag 22-23.5: (\d+)/(\d+)", UB).groups()]; efk, efn = [int(v) for v in re.search(r"arc mag 23.5-25.5: (\d+)/(\d+)", UB).groups()]
eak, ean = [int(v) for v in re.search(r"eye recall \(A/B\) on viewed injections: (\d+)/(\d+)", UB).groups()]
lo, hi = wilson(ebk, ebn); fhi = wilson(efk, efn)[1]
chk("eye recall counts, Wilson 95% interval, faint upper limit (body)", ent(r"Eye recall is (\d+)/(\d+) for bright arcs \(95% interval ([.\d]+)-([.\d]+)\) and (\d+)/(\d+) for faint \(upper limit ([.\d]+)\)", float, 7), [ebk, ebn, lo, hi, efk, efn, fhi], 0.005)
chk("eye recall (summary row)", ent(r'value: "(\d+)/(\d+) bright · (\d+)/(\d+) faint"', int, 4), [ebk, ebn, efk, efn], 0)
chk("eye recall interval (summary row)", ent(r'dim: "95% interval ([.\d]+)-([.\d]+) bright', float, 2), [lo, hi], 0.005)
cb, cbh, ca = sb * ebk / ebn, sb * hi, sr * eak / ean
chk("combined recall: bright, at most, all (body)", ent(r"Combined recall for bright arcs: ([.\d]+), at most ([.\d]+); ([.\d]+) over all injected arcs", float, 3), [cb, cbh, ca], 0.005)
chk("combined recall (claim)", ent(r"round-3 recall at ([.\d]+) \(optimistic; at most ([.\d]+)\) for lensed arcs", float, 2), [cb, cbh], 0.005)
chk("combined recall (summary row)", ent(r'value: "([.\d]+), at most ([.\d]+) \(arcs < 23.5\)"\n\s+dim: "round 3, scored galaxies only; ([.\d]+) over all', float, 3), [cb, cbh, ca], 0.005)
chk("combined recall (Corrections): old 'at most', new limit", ent(r'"at most ([.\d]+)" was the point estimate; the limit is ([.\d]+)\.', float, 2), [cb, cbh], 0.005)
chk("combined all / bright: r3_final.txt against score x eye", fm(r"combined \(upper bound; viewing not effectively blind\): all ([.\d]+), arcs <23.5 ([.\d]+)", "r3_final.txt"), [ca, cb], 0.0006)
te = fm(r"round 3:.*?theta_E 0.5-1.0: recall ([.\d]+).*?theta_E 1.0-1.5: recall ([.\d]+).*?theta_E 1.5-2.0: recall ([.\d]+)", "r3_stats.txt"); bo = fm(r"round 3:.*?borrowing cells: recall ([.\d]+).*?own-PSF cells: recall ([.\d]+)", "r3_stats.txt")
brc = {r["cell"] for r in tab("r3_psf_borrow.csv")}; tb = lambda sel, a: rec([r for r in sel if a <= float(r["theta_e"]) < a + 0.5])
chk("recall splits first published (all injections) against r3_stats.txt", ent(r"by theta_E \(([.\d]+) / ([.\d]+) / ([.\d]+) for 0.5-1.0 / 1.0-1.5 / 1.5-2.0\"\) and PSF \(([.\d]+) borrowed against ([.\d]+) own\)", float, 5), te + bo, 0.0005)
chk("those splits recomputed over all injections", te + bo, [tb(I, 0.5), tb(I, 1.0), tb(I, 1.5), rec([r for r in I if r["cell"] in brc]), rec([r for r in I if r["cell"] not in brc])], 0.0006, "r3_stats.txt against the injection table")
chk("recall splits, host-excluded (Corrections)", ent(r"Host-excluded: ([.\d]+) / ([.\d]+) / ([.\d]+) and ([.\d]+) against ([.\d]+)\.", float, 5),
    [tb(S, 0.5), tb(S, 1.0), tb(S, 1.5), rec([r for r in S if r["cell"] in brc]), rec([r for r in S if r["cell"] not in brc])], 0.0006)
T = tab("entry_recall_table.csv"); x = [float(r["arc_F158_bin_centre"]) for r in T]; p = [float(r["score_recall"]) for r in T]; se = [float(r["binomial_se"]) for r in T]; n = [int(r["n_injections"]) for r in T]
chk("recall table: n sums to the host-excluded injections", float(sum(n)), float(len(S)), 0)
chk("recall table values recomputed", p, [rec([r for r in S if xi - 0.25 <= float(r["m158_arc"]) < xi + 0.25]) for xi in x], 0.0006)
pts = re.search(r"Score recall at the frozen cut.*?points:\n((?:\s+- \[[^\]]+\]\n)+)", E, re.S)
plot = [[float(v) for v in re.findall(r"\d+(?:\.\d+)?", l)] for l in pts.group(1).strip().splitlines()] if pts else None
chk("plotted score-recall points", [v for r in plot for v in r] if plot else None, [v for i in range(len(T)) for v in (x[i], p[i], se[i])], 1e-9)
ep = re.search(r"Eye recall, A/B grades.*?points:\n\s+- \[([\d.]+), ([\d.]+), ([\d.]+)\]", E, re.S)
chk("plotted eye-recall point", [float(ep.group(2)), float(ep.group(3))] if ep else None, [ebk / ebn, math.sqrt(ebk / ebn * (1 - ebk / ebn) / ebn)], 0.0006)
rate = fm(r"rough expectation: ([.\d]+) grade-A/B lenses per deg2", "r3_final.txt")[0]
ex = ent(r"found about ([.\d]+) grade-A/B lenses per deg2: about (\d+) in round 3's ([.\d]+) deg2, and about (\d+) after", float, 4)
chk("expected number: rate, before losses, round-3 unique area", ex[:3] if ex else None, [rate, rate * u_r3, u_r3], 0.5)
e_lo, e_hi = rate * u_r3 * ca * (1 - p_hi / 100), rate * u_r3 * ca * (1 - p_lo / 100)
out("PASS" if ex and e_lo - 0.5 <= ex[3] <= e_hi + 0.5 else "FAIL", "expected after combined recall and the never-scored range", ex[3] if ex else None, f"{e_lo:.2f}-{e_hi:.2f}")
chk("expected after losses (Corrections): new, old", ent(r"Expected lenses after losses: about (\d+), not (\d+)\.", float, 2), [e_lo, rate * c3 * (5000 * scale / 3600) ** 2 * ca], 0.5, "old = rate x nominal round-3 area x combined recall")

# ---------- grades and vetting (r3_unblind.txt, view keys, grade files, r3_zoomlist.csv, r2_vet.txt, r3_vet.txt, v006b_numbers.txt) ----------
g3 = dict(zip("ABCN", (int(v) for v in re.search(r"real\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", UB).groups())))
G2 = {r["view_id"]: r["grade"] for r in tab("grades_clean.csv")}; K2 = [r for r in tab("view_key.csv") if not r["iid"]]
g2 = {g: sum(G2.get(r["view_id"], "N") == g for r in K2) for g in "ABCN"}
chk("grades A, B, C over both rounds (body)", ent(r"\*\*Grades\.\*\* (\d+) A, (\d+) B \(\d+ galaxies\), (\d+) C", int, 3), [g2["A"] + g3["A"], g2["B"] + g3["B"], g2["C"] + g3["C"]], 0)
chk("grades (summary row); B + C = graded galaxies of knownrecov.txt", (ent(r'value: "0 A · (\d+) B · (\d+) C"', int, 2) or [None, None]) + [float(ng)], [g2["B"] + g3["B"], g2["C"] + g3["C"], float(g2["B"] + g3["B"] + g2["C"] + g3["C"])], 0)
skip("distinct B galaxies", ent(r"B \((\d+) galaxies\)", str), "needs target coordinates (targets.csv, not attached)")
Z = tab("r3_zoomlist.csv")
chk("round-3 C's zoomed, of", ent(r"Only (\d+) of round 3's (\d+) C's were zoomed", int, 2), [sum(r["grade"] == "C" for r in Z), g3["C"]], 0)
def lastblocks(f, pre):
    d = {}
    for blk in re.split(rf"\n(?={pre}\d{{3}}:)", rd(f)):
        m = re.match(rf"({pre}\d{{3}}):", blk)
        if m: d[m.group(1)] = [float(v) for v in re.search(r"sagitta ([.\d]+)\".*?would give ([.\d]+)\"", blk).groups()] + ["WARNING" in blk]
    return d
V2 = lastblocks("r2_vet.txt", "v"); V3 = {k: v for k, v in lastblocks("r3_vet.txt", "w").items() if k != "w175"}
v6 = fm(r"sagitta ([.\d]+)\".*?centred on the lens over this length: ([.\d]+)\"", "v006b_numbers.txt")
ratio = {k: v[0] / v[1] for k, v in V3.items()}; ratio.update(v006=v6[0] / v6[1], v204=V2["v204"][0] / V2["v204"][1])
syn = [float(v) for v in re.findall(r"-> ratio ([.\d]+)", rd("w172_sagcheck.txt"))]
chk("bow ratios of measured B features: min, max", ent(r"bow only ([.\d]+)-([.\d]+) as much", float, 2), [min(ratio.values()), max(ratio.values())], 0.005)
chk("estimator on synthetic centred arcs: min, max", ent(r"reads low \(([.\d]+)-([.\d]+) on synthetic", float, 2), [min(syn), max(syn)], 0.005)
soft = sorted(k for k, v in ratio.items() if v >= min(syn)); m = re.search(r"so (w\d{3}) \(([.\d]+)\) is not securely straight; the others \(at most ([.\d]+)\) fall below that range", E)
chk("features inside the estimator's range for a centred arc", [m.group(1)] if m else None, soft)
chk("its ratio; largest ratio among the others", [float(m.group(2)), float(m.group(3))] if m else None, [ratio[soft[0]], max(v for k, v in ratio.items() if k not in soft)], 0.005)
m = re.search(r"(v\d{3}) and (v\d{3}) could not be measured", E)
chk("round-2 B's not measurable = masks flagged in r2_vet.txt", ", ".join(sorted(m.groups())) if m else None, ", ".join(sorted(k for k, v in V2.items() if v[2])))

# ---------- w172 (r3view_key.csv, r3_grades_full.csv, r3_real_min.csv, w172_*.txt/csv, dedup_audit.txt) ----------
key = {r["view_id"]: r for r in tab("r3view_key.csv")}["w172"]; gr = {r["view_id"]: r for r in tab("r3_grades_full.csv")}["w172"]
kept = [float(r["arc"]) for r in R if not r["veto"]]; me = host[(key["cell"], key["k"])]; rank = 1 + sum(a > me for a in kept)
chk("round-3 kept targets: r3_real_min.csv against r3_stats.txt", float(len(kept)), float(k3), 0)
chk("w172 arc score, rank, kept round-3 targets (body)", ent(r"scored ([.\d]+) \(rank (\d+) of ([\d,]+) kept round-3 targets\)", float, 3), [me, rank, len(kept)], 0.05)
chk("w172 arc score (summary row)", ent(r"arc score ([.\d]+) against a cut of 16.6"), me, 0.05)
chk("w172 grade and note as first given; real target; not zoomed", [ent(r'was graded (\w) \("', str), ent(r'was graded \w \("([^"]+)"\)', str), key["kind"], str("w172" in {r["view_id"] for r in Z})], [gr["grade"], gr["note"], "real", "False"])
VD = rd("w172_verdict.txt"); vra, vdec = [float(v) for v in re.search(r"w172 \(RA ([.\d]+), Dec \+([.\d]+), cell (\S+)\)", VD).groups()[:2]]
chk("w172 RA, Dec, catalogue F158", ent(r"The galaxy at RA ([.\d]+), Dec \+([.\d]+) \(F158 ([.\d]+)\)", float, 3), [vra, vdec, float(re.search(r"catalogue F158 ([.\d]+)", rd("w172_measure.txt")).group(1))], 0.006)
FT = {r["feature"]: r for r in tab("w172_features.csv")}
chk("w172 feature radii", ent(r"three blue tangential features at ([.\d]+)\", ([.\d]+)\" and ([.\d]+)\"", float, 3), [float(FT[f]["r_mean"]) for f in ("f3", "f1", "f2")], 0.006)
d062 = [float(re.search(rf"{f} minus outskirts: f062 -([.\d]+) ", rd("w172_measure.txt")).group(1)) for f in ("f1", "f2", "f3")]
chk("w172 features bluer than the galaxy in F062-F158: min, max", ent(r"and [.\d]+\", ([.\d]+)-([.\d]+) mag bluer than the galaxy in F062-F158", float, 2), [min(d062), max(d062)], 0.05)
chk("w172 re-vet grade", ent(r"on 2026-12-14 grades it (\w):", str), re.search(r"Grade from the zoomed view \(o3/r3_rubric.md\): (\w)\.", VD).group(1))
m = re.search(r"J162850\+750754 \(roman-j162850-750754\): \[\('(\S+?)', 'round 2'\), \('(\S+?)', 'round 3'\)\]; nearest list galaxy (\S+) at ([.\d]+) arcsec", DA)
chk("w172 cells: the one named by the other page, the one that scored it; same galaxy key", [ent(r"colour match in cell (\S+); ", str), ent(r"scored in the overlapping cell (\S+) and lost", str), key["k"], key["cell"]], [m.group(1), m.group(2), m.group(3), m.group(2)])
m = re.search(r"1020_A \(roman-wfi-lens-candidates-hendrik\): \[\('(\S+?)', 'round 2'\), \('(\S+?)', 'round 3'\)\]; nearest list galaxy \S+ at ([.\d]+) arcsec", DA)
chk("1020_A: searched cells holding it", [ent(r"lies in searched cells (\S+) and \S+\.", str), ent(r"lies in searched cells \S+ and (\S+)\.", str)], [m.group(1), m.group(2)])
chk("1020_A: nearest target (arcsec)", ent(r"nearest target ([.\d]+)\" away"), float(m.group(3)), 0.05)
skip("which cut removed 1020_A's galaxy; the other pages' own numbers (3.5\", red arc)", "stated as not checked / quoted", "no catalogue for those cells is attached")
chk("w172's cell has east at -x (cutout north up, east left); the cell the re-vet borrowed from is mirrored", [str("all north up, east left" in E)] + [re.search(rf"orientation {c}: .*? east is ([-+]x)", DA).group(1) for c in ("248p76x51y44", "248p76x42y47")], ["True", "-x", "+x"])
KC = rd("known_recheck_20261214.txt")
chk("prior-work re-check: tables, catalogues", ent(r"2026-12-14: (\d+) tables of (\d+) lens and lens-candidate catalogues", int, 2), [int(v) for v in re.search(r"catalogues (\d+); tables checked (\d+)", KC).groups()][::-1], 0)
chk("prior-work re-check: both targets answered with no rows; SIMBAD none", [str(len(re.findall(r"^target w17[25]: .* answered True hits 0$", KC, re.M))), str("lens targets with an object inside: 0" in KC)], ["2", "True"])

# ---------- w175 (w175_*.txt, w175_followup_rule.md) ----------
T12 = rd("w175_tests12.txt"); T3 = rd("w175_test3.txt"); RG = rd("w175_ridge.txt")
ci = dict(re.findall(r"test 2 \[(\w+) mask, arc F158 [.\d]+, r [.\d]+\", AR [.\d]+ \(measured\)\].*?predicted/limit ([.\d]+) sigma", T12))
chk("test 2 predicted/limit, clipped and wide mask", ent(r"too faint to test \(([.\d]+)-([.\d]+) sigma, 5 needed\)", float, 2), [float(ci["clipped"]), float(ci["wide"])], 0.05)
sig = lambda lab: [abs(float(v)) for v in re.findall(r"\(([-+.\d]+)sig\)", re.search(re.escape(lab) + r"(.+)", T3).group(1))]
chk("test 3 max sigma vs hook, vs outskirts", ent(r"an SED within ([.\d]+) sigma of the hook that continues the arc and ([.\d]+) of the galaxy's outskirts", float, 2), [max(sig("vs hook")), max(sig("vs outskirts"))], 0.05)
def sed(lab):
    m = re.search(re.escape(lab) + r"\s+(.+)", T3); return [(float(a), float(b) if b else 0.0) for a, b in re.findall(r"([\d.]+)(?:\(([-+][\d.]+)(?:\+-[\d.]+)?\))?", m.group(1)) if a]
arc, hook = sed("arc (grow 2px, 4 rot)"), sed("hook (grow 2px, 2 rot)"); tot = -2.5 * math.log10(10 ** (-arc[4][0] / 2.5) + 10 ** (-hook[4][0] / 2.5))
chk("w175 feature F158, arc + hook (body, highlight_x)", [ent(r"\"; F158 ([.\d]+); [.\d]+ mag bluer"), ent(r"highlight_x: ([.\d]+)")], [tot, tot], 0.005)
vg = re.search(r"vs galaxy r<1\"(.+)", T3).group(1); dm = dict(re.findall(r"(f\d{3}): ([-+.\d]+) \(", vg)); ds = dict(re.findall(r"(f\d{3}): [-+.\d]+ \(([-+.\d]+)sig\)", vg))
chk("w175 bluer than the galaxy in F062-F158: mag, sigma", ent(r"; ([.\d]+) mag bluer than the galaxy in F062-F158 \(([.\d]+) sigma\), outside", float, 2), [abs(float(dm["f062"])), abs(float(ds["f062"]))], 0.005)
chk("w175 F087-F158 outside the injected range (-0.3 to +0.3)", "True", str(not -0.3 <= arc[1][1] <= 0.3), note=f"arc F087-F158 {arc[1][1]:+.2f}")
rw = [(int(a), float(r), float(s)) for a, r, s in re.findall(r"^\s+([-+\d]+)\.\.\s*[-+\d]+ \| ([.\d]+) \|\s+([-.\d]+) \| \*", RG, re.M) if float(r) > 0.9]; sc = scale / 0.056
chk("w175 azimuth span; ridge radius start, end (WCS scale)", ent(r"over (\d+) deg, ridge radius falling from ([.\d]+)\" to ([.\d]+)\"", float, 3), [rw[-1][0] + 10 - rw[0][0], rw[0][1] * sc, rw[-1][1] * sc], 0.006)
RULE = rd("w175_followup_rule.md"); dn, up = [int(v) for v in re.search(r"OUTCOME \(by the rule\): (\d+) DOWN, (\d+) UP", RULE).groups()]
chk("w175 tally as logged: for, against", ent(r"rule written before 4 tests: (\d+) for; (\d+) or 1 against by reading", int, 2), [up, dn], 0)
chk("test 3 read literally counts against: rule text has the hook criterion and the arc matches the hook", "True", str("DOWN: arc SED matches hook/outskirts within errors" in RULE and max(sig("vs hook")) < 1.0))
# ---------- additions after the independent review of 2026-12-14 ----------
chk("fields: with none never scored, total, with more never scored than scored", ent(r"The loss is uneven: (\d+) of (\d+) fields have none, and at the upper count (\d+) have more", int, 3), [sum(int(r["never_scored"]) == 0 for r in FL), len(FL), sum(int(r["never_scored"]) > int(r["scored"]) for r in FL)], 0)
G3F = {r["view_id"]: r for r in tab("r3_grades_full.csv")}; K3R = {r["view_id"]: r for r in tab("r3view_key.csv")}; ZID = {r["view_id"] for r in Z}; VT3 = rd("r3_vet.txt")
b3 = sorted(k for k, r in G3F.items() if r["grade"] == "B" and K3R[k]["kind"] == "real")
unm = sorted(k for k in b3 if k + ":" not in VT3 and k != "w325")
m = re.search(r"; (w\d{3}), (w\d{3}) and (w\d{3}) were zoomed and set aside by eye as edge-on galaxies", E)
chk("round-3 real B's with no measurement in r3_vet.txt (w325 was measured as v006)", sorted(m.groups()) if m else None, unm)
chk("those three were zoomed; their grade notes say straight", "True", str(all(k in ZID and "straight" in G3F[k]["note"] for k in unm)))
chk("round-3 real B's", float(len(b3)), float(g3["B"]), 0)
chk("v054 is a round-2 C and is named on the page", "C" if "v054, a C" in E else None, G2["v054"])
chk("pixel-scale sentence excepts w172, whose script uses the WCS scale", str("other than w175's and w172's are about 2% large" in E), str("PIX = 0.055" in rd("w172_measure.py")))
chk("attached w172 outputs open with the east-west note", "True", str(all(rd(f).startswith("NOTE added 2026-12-14") and "mirrored east-west" in rd(f).split("\n")[0] for f in ("w172_verdict.txt", "w172_measure.txt"))))
for nm, val, why in (("w175 catalogue lookups of 2026-12-10 (DES, Legacy Surveys, NED)", "in known_check", "w175_test4_*.txt are not attached"),
                     ("lens rate per deg2 against its literature source", ent(r"found about ([.\d]+) grade-A/B lenses per deg2", str), "typed into o3_r3_final.py; no source table attached"),
                     ("@montnyc's and Hendrik's own measurements; merge times", "quoted", "their pages, not recomputed here"),
                     ("w172 re-vet measurements themselves", "from w172_measure.txt", "w172_measure.py is attached; its pixel stamps are not")):
    skip(nm, val, why)
print(f"\nPASS {res['PASS']}  FAIL {res['FAIL']}  SKIP {res['SKIP']} (inputs not attached, or noted without a comparison)")
sys.exit(1 if res["FAIL"] else 0)
