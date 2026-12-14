"""verify.py -- re-computation of the numbers of the Skydex entry (version of 2026-12-14)
"26 T-dwarf candidates in the Roman PFAC deep field" from its attachments (standard library only).

usage: python -I verify.py <attachments folder> <entry .md>
Prints PASS / FAIL per number (computed from the attachments vs the number written in the entry text),
NOTE lines for things that are not numbers, and exits non-zero if any check FAILs.
"""
import sys, os, re, csv, json, hashlib, statistics

A, ENTRY = sys.argv[1], sys.argv[2]
TXT = open(ENTRY, encoding="utf8").read()
BODY = TXT[TXT.index("\n## Summary"):]
FM = TXT[:TXT.index("\n## Summary")]
npass = nfail = 0


def rd(name, mode="r"):
    p = os.path.join(A, name)
    return open(p, "rb").read() if mode == "rb" else open(p, encoding="utf8", errors="replace").read()


def rows(name):
    return list(csv.DictReader(open(os.path.join(A, name), encoding="utf8", newline="")))


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def grab(pattern, text=None, flags=re.S):
    """Numbers captured by `pattern` in the entry text (commas removed); None if the text is not found."""
    m = re.search(pattern, TXT if text is None else text, flags)
    if not m:
        return None
    out = []
    for g in m.groups():
        try:
            out.append(float(g.replace(",", "")))
        except ValueError:
            out.append(g)
    return out


def check(label, computed, quoted, tol=0.0):
    """computed / quoted: number, string or list of them. quoted None = the entry text was not found."""
    global npass, nfail
    c = computed if isinstance(computed, (list, tuple)) else [computed]
    q = quoted if isinstance(quoted, (list, tuple)) else [quoted]
    ok = quoted is not None and len(c) == len(q)
    if ok:
        for a, b in zip(c, q):
            if isinstance(a, str) or isinstance(b, str):
                ok = ok and str(a) == str(b)
            else:
                ok = ok and (a == a) and abs(a - b) <= tol + 1e-9
    if ok:
        npass += 1
    else:
        nfail += 1
    show = lambda v: ", ".join(("%.6g" % x) if not isinstance(x, str) else x for x in v) if v is not None else "TEXT NOT FOUND"
    print(f"{'PASS' if ok else 'FAIL'}  {label}: computed {show(c)} | entry {show(q if quoted is not None else None)}")


# ---------------------------------------------------------------- catalogue
C = rows("catalog.csv")
for r in C:
    r["short"] = r["name"].split("x", 1)[1]
tier = lambda t: [r for r in C if r["tier"] == t]
TA, TB, TC = tier("A"), tier("B"), tier("C")
check("number of candidates (front matter batch_count)", len(C), grab(r"batch_count: (\d+)"))
check("claim and body: candidates found", [len(C), len(C)], [(grab(r"gives (\d+) photometric T-dwarf candidates", FM) or [None])[0], (grab(r"gives \*\*(\d+) photometric T-dwarf candidates\*\*", BODY) or [None])[0]])
check("summary row: tiers A + B + C", [len(C), len(TA), len(TB), len(TC)], grab(r'value: "(\d+) \((\d+) \+ (\d+) \+ (\d+)\)"'))
check("body: tiers A, B, C", [len(TA), len(TB), len(TC)], grab(r"\(tiers A (\d+), B (\d+), C (\d+)\)"))
check("tier A/B/C labels consistent with F158 < 25 and F087 coverage (number of inconsistent rows)",
      sum(1 for r in C if (r["tier"] == "A") != (fl(r["F158_AB_catalogue"]) < 25 and r["F087_F129_kind"] != "no F087 pixels")
          or (r["tier"] == "C") != (r["F087_F129_kind"] == "no F087 pixels")), 0)

# galaxy / quasar chi-square differences
d = lambda r, k: fl(r[k]) - fl(r["chi2_T_templates"])
pl = [d(r, "chi2_galaxy_plausible") for r in TA]; an = [d(r, "chi2_galaxy_any") for r in TA]; qs = [d(r, "chi2_quasar") for r in TA]
check("body: tier A, plausible galaxies and quasars worse by >= (floors of the minima)", [int(min(pl)), int(min(qs))], grab(r"fits a T template better, by chi2 >= (\d+) and >= (\d+)"))
check("summary row: tier A >= galaxies / quasars", [int(min(pl)), int(min(qs))], grab(r'value: "tier A: chi2 worse by >= (\d+) / >= (\d+)"'))
anB = [d(r, "chi2_galaxy_any") for r in TB]
check("tier B: fit some galaxy model at least as well", sum(1 for x in anB if x <= 0), grab(r"(\d+) of tier B fit some galaxy model at least as well"))
b311 = [r for r in C if r["short"] == "41y66_311"][0]
check("summary row: 41y66_311 distance and range, F129", [fl(b311["d_pc_best"]), fl(b311["F129_AB"]), fl(b311["d_pc_lo"]), fl(b311["d_pc_hi"])],
      grab(r"prism type, ~(\d+) pc; first reported by M. Horava\"\s+dim: \"F129 ([\d.]+) .*?range (\d+)-(\d+) pc"), 0.005)
check("front matter coordinates of 41y66_311", [fl(b311["ra_deg"]), fl(b311["dec_deg"])], grab(r"ra_deg: ([\d.]+)\s+dec_deg: ([\d.]+)"), 1e-6)

# prior_match.csv: the 26 against the earlier lists
PM = {r["name"]: r for r in rows("prior_match.csv")}
check("prior_match.csv: rows, and rows whose name or position differs from catalog.csv",
      [len(PM), sum(1 for r in C if r["name"] not in PM or abs(fl(PM[r["name"]]["ra_deg"]) - fl(r["ra_deg"])) > 2e-6 or abs(fl(PM[r["name"]]["dec_deg"]) - fl(r["dec_deg"])) > 2e-6)], [26, 0])
inH = [r for r in C if PM[r["name"]]["horava_name"]]; noH = [r["short"] for r in C if not PM[r["name"]]["horava_name"]]
nA_ = sum(1 for r in C if PM[r["name"]]["pmcao_stageA_name"]); nF_ = sum(1 for r in C if PM[r["name"]]["pmcao_in_final_catalogue"] == "True")
nP_ = sum(1 for r in C if PM[r["name"]]["hendrik_label"])
check("Horava's list: how many of the 26 it holds (body, summary row, claim)", [len(inH)] * 3,
      [(grab(r"Its list of 24 holds (\d+) of our 26") or [None])[0], (grab(r'value: "(\d+) of 26 in M. Horava\'s list') or [None])[0], (grab(r"first listed (\d+) of the 26") or [None])[0]])
check("largest separation of a Horava match (arcsec) is below 0.05 (1 = yes)", int(max(fl(PM[r["name"]]["horava_sep_arcsec"]) for r in inH) < 0.05), 1)
q = re.search(r"- (\d+) candidates in no earlier list: ([\w, ]+)\.", BODY)
check("candidates in no earlier list: number and names", [len(noH)] + sorted(noH), ([fl(q.group(1))] + sorted(q.group(2).split(", "))) if q else None)
check("candidates in no earlier list are also absent from the @pmcao final catalogue (number present)", sum(1 for r in C if r["short"] in noH and PM[r["name"]]["pmcao_in_final_catalogue"] == "True"), 0)
check("Horava's entries for 311, 515, 764: grade A with a T-dwarf prism spectrum; no spectrum; 'contaminated' (1 = yes each)",
      [int(PM[b311["name"]]["horava_grade"] == "A" and "T-dwarf" in PM[b311["name"]]["horava_spectrum"]),
       int([PM[r["name"]]["horava_spectrum"] for r in C if r["short"] == "39y69_515"][0] == ""),
       int("contaminated by overlapping traces" in [PM[r["name"]]["horava_spectrum"] for r in C if r["short"] == "42y67_764"][0])], [1, 1, 1])
check("@pmcao: of the 26 in its stage-A list, in its final catalogue (body)", [nA_, nF_], [(grab(r"has (\d+) of the 26 in its stage-A list and none in its final catalogue", BODY) or [None])[0], 0])
check("@pmcao stage-A count in the summary row", nA_, grab(r"(\d+) of 26 in @pmcao's stage-A list"))
check("difference-imaging entry: of the 26 under 'P' labels", nP_, grab(r"lists (\d+) of the 26 under \"P\" labels"))
check("smallest number of F158 dates of a candidate", min(int(PM[r["name"]]["f158_dates"]) for r in C), grab(r"detected in F158 on at least (\d+) dates"))
# the Measured table, row by row
n_m = bad_m = 0
for r in TA:
    m = re.search(r"^\| " + r["tier"] + r" \| " + re.escape(r["short"]) + r" \| ([\d.]+) \| (T[\d:]+) \| (\d+) \| (\w+) \| (yes|no) \|$", BODY, re.M)
    if not m:
        bad_m += 1; continue
    n_m += 1; g = m.groups(); p = PM[r["name"]]
    if not (abs(fl(g[0]) - fl(r["F129_AB"])) <= 0.0051 and g[1] == r["phot_type_best"].replace(".0", "") and fl(g[2]) == fl(r["d_pc_best"])
            and g[3] == (p["horava_grade"] or "no") and g[4] == ("yes" if p["pmcao_stageA_name"] else "no")):
        bad_m += 1
check("Measured table (tier A): rows found, rows that differ from catalog.csv / prior_match.csv, table rows in the body", [n_m, bad_m, len(re.findall(r"^\| [ABC] \| ", BODY, re.M))], [len(TA), 0, len(TA)])
# optional: recompute the @pmcao and 'P'-label matches when the two other entries' folders sit beside this one
_sep = lambda a, b, c, e_: __import__("math").hypot((a - c) * __import__("math").cos(__import__("math").radians(b)), b - e_) * 3600
_o1, _o2 = os.path.join(A, "..", "roman-wfi-t-dwarf-candidates"), os.path.join(A, "..", "roman-pfac-diff-transients-hendrik", "known_checks", "skydex_crossmatch.txt")
if os.path.exists(os.path.join(_o1, "stageA_all.csv")) and os.path.exists(_o2):
    sa = [(fl(r["ra"]), fl(r["dec"])) for r in csv.DictReader(open(os.path.join(_o1, "stageA_all.csv"), encoding="utf8"))]
    fc = [(fl(r["ra"]), fl(r["dec"])) for r in csv.DictReader(open(os.path.join(_o1, "catalog.csv"), encoding="utf8"))]
    hp = [(fl(m.group(1)), fl(m.group(2))) for m in re.finditer(r"^P\d+\s+([\d.]+) \+([\d.]+)\s+<30\": \[\(0\.0, 'origin/main', 'findings/code/roman-pfac-t-dwarf-candidates/catalog\.csv'", open(_o2, encoding="utf8").read(), re.M)]
    near = lambda r, T: any(_sep(fl(r["ra_deg"]), fl(r["dec_deg"]), a, b) < 0.5 for a, b in T)
    check("recomputed from the two other entries' files (0.5 arcsec): @pmcao stage A, @pmcao final, 'P' labels",
          [sum(near(r, sa) for r in C), sum(near(r, fc) for r in C), sum(near(r, hp) for r in C)], [nA_, nF_, nP_])
else:
    print("NOTE  the other two entries' folders are not beside this one: the @pmcao and 'P'-label matches are read from prior_match.csv only")

# ---------------------------------------------------------------- selection trail and printed outputs
sel = rd("select.txt")
S2 = rows("stage2.csv")
n_auto = sum(1 for r in S2 if r["pass_auto"] == "True")
check("count trail: five-band sources, catalogue cuts, forced photometry, final (select.txt, stage2.csv, catalog.csv)",
      [fl(re.search(r"deduplicated\s+(\d+)", sel).group(1)), fl(re.search(r"C4 F087-F129\s+(\d+)", sel).group(1)), n_auto, len(C)],
      grab(r"([\d,]+) five-band sources, (\d+) pass the catalogue cuts, (\d+) pass forced photometry, (\d+) remain after two vetoes"))
check("stage2.csv rows = stage-1 passes", len(S2), fl(re.search(r"C4 F087-F129\s+(\d+)", sel).group(1)))
qc = rd("q5_compact.txt"); qb = {m.group(1): fl(m.group(2)) for m in re.finditer(r"^compact F158 (\d+)-\d+: n=\d+, removed by Q5 ([\d.]+)", qc, re.M)}
check("constancy cut: per cent of point-like sources removed at F158 23-24, 22-23, 21-22 (q5_compact.txt)", [round(100 * qb["23"]), round(100 * qb["22"]), round(100 * qb["21"])],
      grab(r"(\d+)% of point-like sources \(half-light radius 0\.10-0\.15.\) at F158 23-24, (\d+)% at 22-23 and (\d+)% at 21-22"))
check("q5_compact.txt reproduces the two pass rates printed by the pipeline in select.txt (all sources; point sources brighter than 24)",
      [fl(re.search(r"all Q2\+Q3 sources: n=\d+, Q5 pass ([\d.]+)", qc).group(1)), fl(re.search(r"compact F158 < 24: n=\d+, Q5 pass ([\d.]+)", qc).group(1))],
      [fl(re.search(r"all Q2\+Q3: n=\d+, Q4 pass [\d.]+, Q5 pass ([\d.]+)", sel).group(1)), fl(re.search(r"point-source locus \(r50 0\.10-0\.15, F158 < 24\): n=\d+, Q5 pass ([\d.]+)", sel).group(1))])
inj = [rows(f) for f in ("spec311_inject_summary.csv", "spec_s10_515_inject_summary.csv", "spec_s10_764_inject_summary.csv", "spec_s11_845_inject_summary.csv")]
check("injection controls of the four unblindings: T5 returned T (of 6 each); other kinds returned T",
      [sum(1 for I in inj for r in I if r["kind"] == "T5" and r["decision"] == "T"), sum(1 for I in inj for r in I if r["kind"] == "T5"), sum(1 for I in inj for r in I if r["kind"] != "T5" and r["decision"] == "T")],
      [24, 24, 0] if "6 of 6 injected T5 spectra returned T; no injected M5, L5, flat or empty spectrum did" in BODY else None)
LO = rows("left_out.csv")
q5 = [r for r in LO if "Q5" in r["reason"]]
c229 = [r for r in q5 if r["name"].endswith("40y64_229")]
check("left_out.csv: 40y64_229 fails only the constancy cut and is not in the catalogue (1 = yes)",
      int(len(c229) == 1 and c229[0]["reason"].startswith("fails only Q5") and not any(r["short"] == "40y64_229" for r in C)), 1 if "40y64_229, which is Horava's Roman J173353.8+725707" in BODY else None)
rf = rd("recall_folded.txt")
m = re.search(r"T4-T9: expected passing stage 1 = ([\d.]+) \(.*?: ([\d.]+) - ([\d.]+); with the flux scale.*?: ([\d.]+) - ([\d.]+)\)", rf)
check("expected number of T4-T9 at stage 1, its widest range, and the number found", [round(fl(m.group(1)), 1), round(fl(m.group(4)), 1), round(fl(m.group(5)), 1), len(S2)],
      grab(r"\*\*Expected number:\*\* ([\d.]+) T4-T9 dwarfs at stage 1 \(range ([\d.]+)-([\d.]+)\), against (\d+) found"), 0.0501)
cs = rd("contam_sed.txt"); cp = rd("contam_sed_prior.txt")
check("model grids: plausible galaxy models, quasar models", [fl(re.search(r"physical subset: (\d+) of", cp).group(1)), fl(re.search(r"quasars: (\d+) models", cs).group(1))],
      grab(r"against ([\d,]+) plausible galaxy and ([\d,]+) quasar models"))
sn = rd("size_null.txt")
ex = re.search(r"conditioned: candidates in the window: (\d+) of 26; expected ([\d.]+)", sn)
pt = re.search(r'r50 <= 0.17": all 26 P\(>= 21 of 26\) = ([\d.e+-]+)', sn)
q = grab(r"(\d+) of 26 have a half-light radius in the stellar window \(0\.115-0\.135.\), against ([\d.]+) expected for compact sources of the same brightness \(P ([\d.e+-]+)\)")
check("size: in the window, expected (size_null.txt)", [fl(ex.group(1)), round(fl(ex.group(2)), 1)], q[:2] if q else None, 0.0501)
check("size: exact P (log10)", round(__import__("math").log10(fl(pt.group(1))), 2), round(__import__("math").log10(q[2]), 2) if q else None, 0.011)
check("summary row: N in the stellar r50 window", [fl(ex.group(1)), 26], grab(r'value: "(\d+)/(\d+) in the stellar r50 window"'))
check("stellar window 0.115-0.135 arcsec recounted from catalog.csv", sum(1 for r in C if 0.115 <= fl(r["r50_F158_arcsec"]) <= 0.135), fl(ex.group(1)))

# ---------------------------------------------------------------- spectra
def roll(name):
    out = []
    for r in rows(name):
        out.append((fl(r["lam"]), fl(r["f"]), fl(r["sig"])))
    return out


def chi0(name):
    v = [(f / s) ** 2 for lam, f, s in roll(name) if 950 <= lam <= 1750 and f == f and s == s and s > 0]
    return sum(v), len(v)


SPEC = {"311": ("spec311_result.json", "spec311_roll%s.csv", "spec311_types.txt"), "515": ("spec_s10_515_result.json", "spec_s10_515_roll%s.csv", "spec_s10_515_types.txt"),
        "764": ("spec_s10_764_result.json", "spec_s10_764_roll%s.csv", "spec_s10_764_types.txt"), "845": ("spec_s11_845_result.json", "spec_s11_845_roll%s.csv", None)}
RES = {k: json.loads(rd(v[0])) for k, v in SPEC.items()}
sc = lambda k, s: RES[k]["classifier"]["scopes"][s]
for k in SPEC:
    for rl in ("1088", "1084"):
        c, n = chi0(SPEC[k][1] % rl)
        j = RES[k]["chi2_zero"][rl]
        check(f"{k} visit {rl}: zero-flux chi2 and bins recomputed from the attached spectrum vs result.json", [round(c, 1), n], [round(j[0], 1), j[1]], 0.06)
mn311 = min(sc("311", s)["dchi_nonT_minus_T"] for s in ("1088", "1084"))
check("311: delta-chi2 >= (floor of the smaller per-visit value)", int(mn311), grab(r"every non-T template is worse by delta-chi2 >= (\d+)\."))
mn2 = min(sc(k, s)["dchi_nonT_minus_T"] for k in ("515", "764") for s in ("1088", "1084"))
check("515 and 764: delta-chi2 >= (floor of the smallest per-visit value)", int(mn2), grab(r"every non-T template worse by >= (\d+) in each visit"))
check("summary row: delta-chi2 >= vs every non-T template", int(min(mn2, mn311)), grab(r"a T standard best in each visit, delta-chi2 >= (\d+) vs every non-T template"))
check("each visit of 311, 515, 764 has a T standard as its best template (number that do not)",
      sum(1 for k in ("311", "515", "764") for s in ("1088", "1084", "all") if not sc(k, s)["best"].startswith("T")), 0)
check("rule decisions in the result files (311, 515, 764, 845)", [RES[k]["decision"] for k in ("311", "515", "764", "845")], ["T", "T", "T", "inconclusive (contaminated)"])
bt = lambda k: sc(k, "all")["best"].replace(".0", "")
check("prism types of 311, 515, 764 = best standard of both visits together (body, summary row)", [bt("311"), bt("515"), bt("764")] * 2,
      (grab(r"Prism types: 41y66_311 (T\d), 39y69_515 (T\d), 42y67_764 (T\d), each") or [None] * 3) + (grab(r'value: "41y66_311 (T\d), 39y69_515 (T\d), 42y67_764 (T\d) \(\+- 1\)"') or [None] * 3))
check("each visit of 311 has the same best standard (number of different ones)", len({sc("311", s)["best"] for s in ("1088", "1084")}), 1)
check("845: delta-chi2, best non-T minus best T (1088 to 0.1; 1084 to 1)", [round(sc("845", "1088")["dchi_nonT_minus_T"], 1), round(sc("845", "1084")["dchi_nonT_minus_T"])],
      grab(r"a T template fits best \(delta-chi2 \+([\d.]+) and \+(\d+)\)"), 1e-6)
check("845: rule result quoted in the body", RES["845"]["decision"], (grab(r'so the rule returns "([^"]+)"') or [None])[0])
check("845: correction line gives the same value", round(sc("845", "1088")["dchi_nonT_minus_T"], 1), grab(r"program-1088 delta-chi2: \+144 -> \+(\d+\.\d)"), 1e-6)
# exposures of 311
ex = [l.split() for l in rd("spec311_explist.txt").splitlines() if re.match(r"\s+10(84|88) r", l)]
e88 = [l for l in ex if l[0] == "1088"]; e84 = [l for l in ex if l[0] == "1084"]
used = lambda L: sum(1 for l in L if l[8] == "True")
drop = [len(e88) - used(e88), len(e88), sum(1 for l in e88 if l[7] == "SUSPECT"), sum(1 for l in e88 if "hull" in " ".join(l)), sum(1 for l in e88 if "rule)" in " ".join(l) and ("width" in l or "flux" in l))]
check("311: program-1088 exposures not used, of; flagged SUSPECT; outside the calibrating stars; width or flux rules (spec311_explist.txt)", drop,
      grab(r"(\d+) of (\d+) program-1088 exposures were not used \((\d+) flagged SUSPECT by the pipeline, (\d+) outside the stars that calibrate the trace, (\d+) failing"))
check("311: the three reasons add up to the exposures not used", drop[2] + drop[3] + drop[4], drop[0])
check("correction line: SUSPECT exposures", drop[2], grab(r"flagged SUSPECT: 0 -> (\d+)"))
# blank-position noise
bl = [r for r in rows("spec311_inject_summary.csv") if r["kind"].lower().startswith("blank")]
z = {"1084": [], "1088": []}
for r in bl:
    for part in r["chi2_zero"].split(";"):
        rl, v = part.split(":"); a, b = v.split("/"); z[rl].append((fl(a), fl(b)))
worst = max(z["1088"], key=lambda t: t[0] / t[1])
check("311: largest blank-position chi2 per bin in program 1088 ('up to N x'); its chi2 and bins", [round(worst[0] / worst[1], 1), worst[0], worst[1]],
      grab(r"underestimated by up to ([\d.]+)x in chi2 \((\d+) over (\d+) bins\)"), 0.0501)
check("correction line: blank-position noise", [round(worst[0] / worst[1], 1), worst[1]], grab(r'"3\.4x over 57 bins" -> ([\d.]+)x over (\d+)'), 0.0501)

# ---------------------------------------------------------------- pre-registration hashes
plan = rd("PLAN.md", "rb")
logs = {68036: "spec311_unblind_log.txt", 82817: "spec_s10_515_unblind_log.txt", 104830: "spec_s11_845_unblind_log.txt"}
for cut, log in logs.items():
    h = hashlib.sha256(plan[:cut]).hexdigest(); lh = re.search(r"input pf/PLAN.md ([0-9a-f]{64})", rd(log)).group(1)
    check(f"sha256 of the first {cut} bytes of PLAN.md = hash logged by the unblinding run ({log})", h, lh)
check("sha256 of PLAN.md logged by the 764 run = that of the 515 run", re.search(r"input pf/PLAN.md ([0-9a-f]{64})", rd("spec_s10_764_unblind_log.txt")).group(1),
      re.search(r"input pf/PLAN.md ([0-9a-f]{64})", rd("spec_s10_515_unblind_log.txt")).group(1))
for lst, pref in (("spec311_SHA256SUMS.txt", ""), ("spec_s10_SHA256SUMS.txt", "s10_"), ("spec_s11_SHA256SUMS.txt", "s10_")):
    n = bad = 0
    for l in rd(lst).splitlines():
        m = re.match(r"([0-9a-f]{64}) \*?(\S+)", l)
        if not m:
            continue
        n += 1
        p = next((x for x in (pref + m.group(2), m.group(2)) if os.path.exists(os.path.join(A, x))), None)
        if p is None or hashlib.sha256(rd(p, "rb")).hexdigest() != m.group(1):
            bad += 1
    check(f"{lst}: scripts listed, scripts whose attached bytes do not match", [n, bad], [8 if pref == "" else 11, 0])

# ---------------------------------------------------------------- PLAN.md statements quoted in the entry
pl = plan.decode("utf8", "replace").replace("\r\n", "\n")
i_res = pl.find("### SPECTRA RESULT: 261p72x41y66_311 UNBLINDED"); q1 = "remains a CANDIDATE until a spectrum with\nindependent data (or proper motion) confirms it"
i_q = pl.find(q1); i_w = pl.find('WORDING CORRECTION to the CAVEATS above: "remains a CANDIDATE until a spectrum ... confirms it" is withdrawn')
check("PLAN.md: the 'remains a CANDIDATE' sentence and its withdrawal both follow the result heading, in that order (1 = yes); sentence quoted in the entry (1 = yes)",
      [int(0 <= i_res < i_q < i_w), int(q1.replace("\n", " ") in BODY)], [1, 1])
t311 = re.search(r"### SPECTRA RESULT: 261p72x41y66_311 UNBLINDED \(2026-12-11 ~(\d\d[:]\d\d) UTC", pl); t10 = re.search(r"### SPECTRA AMENDMENT S10 \(2026-12-11 ~(\d\d[:]\d\d) UTC", pl)
check("PLAN.md clock stamp of the first spectrum result, as quoted in the Corrections", "~" + t311.group(1) + " UTC", (grab(r'the plan dates that result "(~[\d:]+ UTC)"') or [None])[0])
check("PLAN.md clock stamps are out of order: the later amendment S10 is stamped earlier than the result it uses (1 = yes)", int(t10.group(1) < t311.group(1)), 1)
nw = len(BODY.split()); qw = grab(r"to about ([\d,]+); the earlier text")
check("body length in words (to 30)", nw, qw[0] if qw else None, 30)
print("NOTE  not checkable from the attachments: the time of Horava's Zenodo record (10.5281/zenodo.25061490, created 2026-12-10 16:35 UTC), its proper-motion significance, "
      "the merge time of this entry, and the commit time 2026-12-11 07:46 UTC quoted in the Corrections.")
print("NOTE  most PASS lines compare the entry with attached outputs. Recomputed here from attached data: everything from catalog.csv, stage2.csv, left_out.csv, the zero-flux chi2 of the "
      "spectra, the exposure counts and all sha256 hashes. The delta-chi2 values are only read from the attached result files.")
print("NOTE  not recomputable from the attachments: template chi2 values (SpeX standards and model grids are not attached), the stage-1 catalogue cuts, the recall simulation, "
      "the size null, the extraction itself (raw prism frames), and the Horava match (his table is not attached; prior_match.csv holds the result).")
print(f"\n{npass} PASS, {nfail} FAIL")
sys.exit(1 if nfail else 0)
