"""Correction of 2026-12-14 to the Skydex entry euclid-roman-edfn-white-dwarf-candidates.

eu_entry.py builds the page from the per-tile tables, which were deleted after publication (they can be rebuilt from
the public data with the attached scripts). This script therefore starts from the published page and attachments and
changes only what the correction needs:
  1. catalog.csv: every Gaia DR3 / DR4 source ID replaced by the exact ID (eu_ids.py; the published IDs had passed
     through 64-bit floats). No other cell changes. gaia_ids.csv lists the Gaia cone rows used.
  2. The page: claim, three summary rows and the known-check date in the front matter; the body rewritten (shorter),
     with every number below computed here from catalog.csv and the attached printed outputs.
Usage (from the roman-survey working folder, with eu/gaia_1042.csv and eu/gaia4/dr4_*.csv present):
    python -I tools/eu_entry_correct.py <repo_root>"""
import sys, os, re, csv, math, glob, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from eu_ids import exact_ids

ID = "euclid-roman-edfn-white-dwarf-candidates"
repo = sys.argv[1]
page = os.path.join(repo, "findings", ID + ".md"); code = os.path.join(repo, "findings", "code", ID)
rd = lambda fn: open(os.path.join(code, fn), encoding="utf-8").read()
def grab(pat, s, n=1, cast=float):
    m = re.search(pat, s, re.S)
    if not m: raise SystemExit(f"pattern not found: {pat}")
    return cast(m.group(n))

# ---------- 1. exact Gaia IDs ----------
cpath = os.path.join(code, "catalog.csv")
rows = list(csv.DictReader(open(cpath, encoding="utf-8", newline=""))); cols = list(rows[0].keys())
D = pd.DataFrame({k: [r[k] for r in rows] for k in ("gaia_dr3_source_id", "gaia_dr4_source_id")})
for k in ("gaia_pmra", "gaia_dr4_pmra"):
    D[k] = [float(r[k]) if r[k] not in ("", "nan") else float("nan") for r in rows]
E, n3, n4 = exact_ids(D)
n3all, n4all = int((D.gaia_dr3_source_id != "").sum()), int((D.gaia_dr4_source_id != "").sum())
for r, a, b in zip(rows, E.gaia_dr3_source_id, E.gaia_dr4_source_id):
    r["gaia_dr3_source_id"], r["gaia_dr4_source_id"] = a, b
with open(cpath, "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, cols, lineterminator="\n"); w.writeheader(); w.writerows(rows)
g3 = pd.read_csv("eu/gaia_1042.csv", dtype={"source_id": str})
g4 = pd.concat([pd.read_csv(f, dtype={"source_id": str}) for f in sorted(glob.glob("eu/gaia4/dr4_*.csv"))]).drop_duplicates("source_id")
WD_IDS = ["1440735749967761280", "1440755712975894400", "1440769937907573376", "1441022207106047616", "1440758225532172032"]
keep3 = g3[g3.source_id.isin(set(E.gaia_dr3_source_id) | set(WD_IDS))].assign(release="DR3")
keep4 = g4[g4.source_id.isin(set(E.gaia_dr4_source_id))].assign(release="DR4")
gc = ["release", "source_id", "ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp"]
pd.concat([keep3[gc], keep4[gc]]).to_csv(os.path.join(code, "gaia_ids.csv"), index=False, lineterminator="\n")
print(f"catalog.csv: DR3 ids {n3all}, corrected {n3}; DR4 ids {n4all}, corrected {n4}")

# ---------- 2. numbers for the page ----------
f = lambda r, k: float(r[k]) if r[k] not in ("", "nan") else float("nan")
B = sorted([r for r in rows if r["blue_wd_candidate"] == "True"], key=lambda r: f(r, "VIS_AB"))
assert len(B) == 12 and len(rows) == 163
sig = [f(r, "ls_dr9_sig_along") for r in B]
n3s, n5s = sum(s > 3 for s in sig), sum(s > 5 for s in sig)
assert (n3s, n5s) == (8, 7)
marg = [(i + 1, s) for i, s in enumerate(sig) if 3 < s <= 5]; assert len(marg) == 1
# parallax: per-object values printed in wd_*.txt carry a global zero-point; raw = printed + that zero-point
def wdrows(fn):
    t = rd(fn); zp = grab(r"parallax zero-point ([+-][\d.]+) mas", t); o = []
    for ln in t.split("\n"):
        p = ln.split()
        if len(p) == 13 and re.fullmatch(r"\d+", p[0]) and 21 <= float(p[3]) < 25.5 and float(p[4]) < 0.5:
            o.append((float(p[9]) + zp, float(p[10])))
    return o
P = wdrows("wd_cal.txt") + wdrows("wd_cal273.txt"); assert len(P) == 12
w = [1 / e ** 2 for _, e in P]; raw = sum(wi * v for wi, (v, _) in zip(w, P)) / sum(w); eraw = 1 / math.sqrt(sum(w))
zflat = grab(r"flat blue zero-point ([+-][\d.]+) mas", rd("plxsub.txt"))
pt = rd("plxtests.txt")
head, ehead = grab(r"b_flat_blue\s+movers ([+-][\d.]+) \+- [\d.]+ mas", pt), grab(r"b_flat_blue\s+movers [+-][\d.]+ \+- ([\d.]+) mas", pt)
assert abs((raw - zflat) - head) < 0.02
nullm, nulls = grab(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean ([+-][\d.]+)", pt), grab(r"b_flat_blue\s+movers [+-][\d.]+; matched control subsets: mean [+-][\d.]+, sd ([\d.]+)", pt)
# the registered test (PLAN.md): selected blue movers minus non-selected blue targets, per tile, then inverse-variance
ex = []
for fn in ("wd_cal.txt", "wd_cal273.txt"):
    t = rd(fn); zp = grab(r"parallax zero-point ([+-][\d.]+) mas", t)
    c, ec = grab(r"non-selected blue targets \(control\)\s+n\s+\d+\s+weighted mean parallax ([+-][\d.]+)", t), grab(r"non-selected blue targets \(control\)\s+n\s+\d+\s+weighted mean parallax [+-][\d.]+ \+- ([\d.]+)", t)
    ex.append((c + zp, ec, int(grab(r"non-selected blue targets \(control\)\s+n\s+(\d+)", t))))  # printed stacks carry the global zero-point; c + zp is raw
wx = [1 / e ** 2 for _, e, _ in ex]; ctl = sum(wi * v for wi, (v, _, _) in zip(wx, ex)) / sum(wx); ectl = 1 / math.sqrt(sum(wx)); nctl_plx = sum(n for _, _, n in ex)
reg, ereg = raw - ctl, math.hypot(eraw, ectl)
# M_min if the blue proper motions are 11% high (Legacy Surveys ratio 0.89)
def mmin(r, k=1.0):
    mu = max(k * f(r, "pm_masyr") - 3 * f(r, "sigma_eff_masyr"), 0.1)
    return f(r, "VIS_AB") - 5 * math.log10(600 / (4.74 * mu / 1000) / 10)
pms = [f(r, "pm_masyr") for r in B]; n_bound = sum(f(r, "M_VIS_min_bound") > 8 for r in B); n_gaia = sum(r["gaia_pmra"] not in ("", "nan") for r in rows)
dlo, dmid, dhi = 1000 / (reg + ereg), 1000 / reg, 1000 / (reg - ereg)
Mv = [f(r, "VIS_AB") - 5 * math.log10(dmid / 10) for r in B]
tier = lambda m: "strict" if m > 10 else "probable" if m > 8 else "blue"
dm = [mmin(r) - mmin(r, 0.89) for r in B]
assert all(abs(mmin(r) - f(r, "M_VIS_min_bound")) < 0.02 for r in B)
moved = [(i + 1, tier(mmin(r)), tier(mmin(r, 0.89))) for i, r in enumerate(B) if tier(mmin(r)) != tier(mmin(r, 0.89))]
assert moved == [(8, "probable", "blue"), (12, "strict", "probable")]
# faint stationary point-source controls
gn = rd("gaianull.txt"); g21 = sum(int(x) for x in re.findall(r"VIS 21-23: n\s+(\d+)", gn))
agn = 0
for fn in ("chain_cal_log.txt", "chain_cal273_log.txt"):
    t = rd(fn); t = t[t.index("== agn"):]
    agn += sum(int(n) for lo, n in re.findall(r"VIS (\d+)-[\d.]+: AGN n\s+(\d+)", t) if int(lo) >= 21)
nctl = g21 + agn
# blind test
pred, obs = 41.5, 67
assert "selected 67 vs predicted ~42" in rd("PLAN.md")
zblind = (obs - pred) / math.sqrt(pred)
# Gaia white dwarfs not used as controls
W = g3.set_index("source_id").loc[WD_IDS[:4]]
wdtxt = "; ".join(f"DR3 {s} (G {float(r.phot_g_mean_mag):.2f}, {math.hypot(float(r.pmra), float(r.pmdec)):.1f} mas/yr)" for s, r in W.iloc[:3].iterrows())
w4 = W.iloc[3]
DAWN = {int(x) for x in re.findall(r"#(\d+)", re.search(r"Cosmic DAWN galaxy sample \(tot True\): 8 of 12: ([#\d, ]+)", rd("cds_tables.txt")).group(1))}
assert len(DAWN) == 8
dawn_txt = ", ".join(f"#{i}" for i in sorted(DAWN)); dawn5 = sorted(i for i in DAWN if sig[i - 1] > 5); dawn_rest = sorted(DAWN - set(dawn5))
assert len(dawn5) == 5 and dawn_rest == [6, 8, 10]

def lscell(i, r):
    if r["ls_dr9_sig_along"] not in ("", "nan"):
        return f"{f(r, 'ls_dr9_offset_along_pm_mas'):+.0f} mas, {f(r, 'ls_dr9_sig_along'):.1f}σ"
    return {6: "blended", 11: "not detected", 12: "other source"}[i]
trow = "\n".join(
    f"| {i} | {f(r, 'ra_deg'):.6f} | {f(r, 'dec_deg'):+.6f} | {'blind' if r['tile_mode'] == 'blind' else 'tuned'} | {f(r, 'VIS_AB'):.2f} | {f(r, 'VIS_minus_J'):+.2f} | "
    f"{f(r, 'pm_masyr'):.1f} ± {f(r, 'sigma_eff_masyr'):.1f} | {f(r, 'M_VIS_min_bound'):.1f} | {r['wd_tier']} | {lscell(i, r)} | {'galaxy' if i in DAWN else ''} |"
    for i, r in enumerate(B, 1))

claim = (f"In two Euclid Deep Field North tiles (0.31 deg2), Euclid DR1's 26 epochs plus Roman commissioning images give proper motions for 163 point sources. "
         f"12 blue movers at VIS 21.6-25.0 with no Gaia counterpart are white-dwarf candidates, from catalogue data alone. For: Legacy Surveys positions from about 2018 "
         f"show the motion of {n5s} of them at more than 5 sigma (one more is marginal at {marg[0][1]:.1f} sigma), and their stacked parallax exceeds that of unselected blue sources by "
         f"{reg:+.2f} +- {ereg:.2f} mas (the raw stack is {raw:+.2f} +- {eraw:.2f} mas). Against: a published SED fit (Cosmic DAWN) classes 8 of the 12 as galaxies. "
         f"There are no spectra, no white dwarf of known motion was recovered as a positive control, and no images were inspected.")

body = f"""
## Evidence

- **Method.** 26 Euclid DR1 catalogue epochs per tile (2023-09 to 2025-05) and Roman program 1042 (2026-10 to 12) are
  registered on compact galaxies; each point source gets a five-parameter fit. The selection rule (`PLAN.md`) was tuned
  on tile 102158272 and run once, frozen, on tile 102158273. The 12 candidates move at {min(pms):.0f}–{max(pms):.0f} mas/yr.
- **Gaia check.** All {n_gaia} selected movers with a Gaia DR3 proper motion agree within 3σ. Of 1,607 Gaia stars made
  stationary by subtracting Gaia's motion, 0 pass the rule.
- **Earlier epoch.** Legacy Surveys DR9 positions (about 2017.9) put {n3s} of the 12 behind along their motion by more
  than 3σ. {n5s} of those exceed 5σ. The other one, #{marg[0][0]}, is marginal at {marg[0][1]:.1f}σ. #8 is at {sig[7]:.1f}σ; #6,
  #11 and #12 cannot be tested. This check was added after the rule was frozen.
- **Parallax.** The raw stack of the 12 is {raw:+.2f} ± {eraw:.2f} mas, not significant on its own. The {nctl_plx} blue point sources that were not selected
  stack to {ctl:+.2f} ± {ectl:.2f} mas raw, so the frame has a negative zero-point at these colours. The registered test,
  movers minus those sources, gives **{reg:+.2f} ± {ereg:.2f} mas**. The figure first posted, {head:+.2f} ± {ehead:.2f} mas, instead
  adds a zero-point of {-zflat:+.2f} mas from 235 blue Gaia stars, so {100 * -zflat / head:.0f}% of it is that correction. Both say
  the 12 are nearer than unselected sources of the same colour: with that zero-point, 20,000 matched subsets of those give {nullm:+.2f} ± {nulls:.2f} mas
  and none reaches the candidates' {head:+.2f}. The blind tile alone (3 objects): +2.02 ± 1.33 mas, on that same zero-point.
- **Luminosity bound.** At the 3σ lower limit of its motion, a source brighter than M_VIS 8 would need more than
  600 km/s for {n_bound} of the 12 (column M_min).

## Measured

| # | RA | Dec | tile | VIS | VIS−J | PM (mas/yr) | M_min | tier | Legacy Surveys, along −PM | DAWN SED class |
|---|---|---|---|---|---|---|---|---|---|---|
{trow}

Positions are at the Euclid epoch (about 2024.6). All 163 movers are in `catalog.csv`. No object moving faster than
0.2″/yr was found.

## Inferred

If the 12 share one distance, the parallax excess puts them near {dmid:.0f} pc ({dlo:.0f}–{dhi:.0f} pc at 1σ) with
M_VIS {min(Mv):.1f}–{max(Mv):.1f}, the luminosity of white dwarfs. Individual distances are not measured.

## Confidence

- **No spectra** exist for any of the 12 (DESI DR1, SDSS DR18).
- **A published SED fit disagrees.** The Cosmic DAWN catalogue (A&A 708, A104) keeps 8 of the 12 in its galaxy sample
  ({dawn_txt}). Five of those eight move in the Legacy Surveys at more than 5σ, which no galaxy
  can. For #6, #8 and #10 the galaxy reading is not excluded.
- **No positive control.** No white dwarf of known motion was recovered. The one tested, Gaia DR3 {WD_IDS[4]}, is
  saturated in VIS and fails the rule. Three fainter Gaia white-dwarf candidates in the two tiles were not used:
  {wdtxt}. They move too slowly to be selected but would test the proper motions and the parallax zero-point. A
  fourth, DR3 {WD_IDS[3]} ({math.hypot(float(w4.pmra), float(w4.pmdec)):.0f} mas/yr), is in tile 102158584, which was not processed.
- **No images were inspected.** Everything comes from catalogue positions and fluxes.
- **Few faint point-source controls:** only {nctl} stationary point sources at VIS ≥ 21 went through the rule
  ({g21} Gaia stars, {agn} AGN; 0 selected), against 20,641 galaxies (11 selected).
- **The blind count missed.** The frozen rule selected {obs} movers on the blind tile against about 42 predicted, a
  miss of about {zblind:.0f}σ. All 33 of them with Gaia motions agree with Gaia.
- **Blue proper motions may be about 10% high.** The Legacy Surveys offsets of the candidates are 0.89 of those
  predicted (red movers: 1.01). If so, M_min falls by {min(dm):.1f}–{max(dm):.1f} mag, #8 drops from probable to blue and
  #12 from strict to probable.
- **Weakest:** #6 (blended in the Legacy Surveys) and #12 (brighter Roman neighbour at 1.14″).

## Left out

VIS-undetected sources, individual parallaxes, stars brighter than VIS 18–19, tile 102158584.

## Open questions

- A spectrum of any candidate would settle it; #1 to #5 are the brightest.
- A white dwarf of known motion in a Euclid deep field would give the missing positive control; the three named above
  are the nearest thing on hand.
- Cool white-dwarf models fitted to the DAWN photometry would test the galaxy classification.

## Reproduce

Scripts and the printed output of every check are in the code folder; `PLAN.md` gives the order. `verify.py` recomputes
the numbers on this page from the attachments. The per-tile tables are not attached.

## Corrections

- 2026-12-10: SIMBAD and VizieR, unreachable at publication, were checked through the CfA mirrors (`cds_check.txt`,
  `cds_tables.txt`). No known-object identification. New: 8 of the 12 are in the Cosmic DAWN galaxy sample. #1 is a
  Legacy Surveys BHB candidate (P 0.23), which its motion rules out.
- 2026-12-11: the targeted VizieR cones of 12-10 had no positive controls; rerun with one per table
  (`cds_targeted_v2.txt`), same result. Kepler et al. 2021, whose VizieR positions are too coarse for a cone, was
  checked from the full table (`kepler21_full.txt`).
- 2026-12-14, after an audit:
  - The claim now states the DAWN classification and the lack of spectra, positive control and image inspection.
  - Parallax: the raw stack ({raw:+.2f} ± {eraw:.2f} mas) and the registered movers-minus-control test
    ({reg:+.2f} ± {ereg:.2f} mas) are now given; {head:+.2f} ± {ehead:.2f} mas was mostly a zero-point correction.
  - "Motion confirmed for 8" now reads {n5s} above 5σ and one marginal.
  - The blind-count miss, described as "outside 2 sigma", is about {zblind:.0f}σ.
  - The text said blue proper motions 10% too high would raise M_min by 0.2 mag. It lowers it.
  - "The only Gaia white dwarf in the area" was wrong: three more lie in the two tiles.
  - `catalog.csv`: {n3} of {n3all} Gaia DR3 IDs and {n4} of {n4all} DR4 IDs were off by 128 (float rounding) and are now
    exact (`gaia_ids.csv`). No other value changed.
  - The text was shortened; the first posting is in the page history.
"""

# ---------- 3. front matter ----------
T = open(page, encoding="utf-8").read()
assert "2026-12-14" not in T, "page already corrected: start from the first posting"
fm, _ = T.split("\n---\n", 1)
def rep(a, b):
    global fm
    assert fm.count(a) == 1, (a[:60], fm.count(a)); fm = fm.replace(a, b)
old_claim = re.search(r'^claim: "(.*)"$', fm, re.M).group(1)
rep(f'claim: "{old_claim}"', f'claim: "{claim}"')
rep('    value: "8/12 confirmed"\n    dim: "Legacy Surveys DR9 (~2018) offset along -PM > 3 sigma; offset / predicted 0.89 (red validation 1.01)"',
    f'    value: "{n5s}/12 above 5 sigma, 1 marginal ({marg[0][1]:.1f})"\n    dim: "Legacy Surveys DR9 (~2018) offset along -PM; offset / predicted 0.89 (red validation 1.01)"')
rep('    value: "+1.88 +- 0.64 mas"\n    dim: "12 candidates; matched controls -0.21 (sd 0.40); Euclid alone +1.92"',
    f'    value: "{reg:+.2f} +- {ereg:.2f} mas above unselected blue sources"\n    dim: "raw stack {raw:+.2f} +- {eraw:.2f}; with a Gaia zero-point {head:+.2f} +- {ehead:.2f} (matched controls on that zero-point {nullm:+.2f}, sd {nulls:.2f})"')
rep('  - label: Gaia check', '  - label: against\n    value: "8/12 are galaxies in a published SED fit"\n    dim: "Cosmic DAWN; no spectra; no white-dwarf positive control; no images inspected"\n  - label: Gaia check')
rep('known_check:\n  date: "2026-12-10"', 'known_check:\n  date: "2026-12-14"')
rep('  result: "No catalogue identifies',
    '    - "Re-checked 2026-12-14 (CfA mirrors, each table with a positive control): SIMBAD, no object within 5\\" of any of the 12; VizieR, no row within 5\\" in 19 white-dwarf and ultracool-dwarf tables"\n  result: "No catalogue identifies')
att = [("verify.py", "Check: recomputes the numbers on the page from the attachments (standard library only)"),
       ("gaia_ids.csv", "Gaia DR3 / DR4 rows behind the source IDs in catalog.csv, and the white dwarfs named on the page"),
       ("eu_entry_correct.py", "Script: the correction of 2026-12-14 (exact Gaia IDs, shorter page)"),
       ("eu_ids.py", "Script: exact Gaia source IDs")]
m = re.search(r"^(\s*)- path: findings/code/" + ID + r"/eu_entry\.py\n(\s*)label: .*$", fm, re.M); assert m
fm = fm.replace(m.group(0), m.group(0).replace('"Builds this page"', '"Builds the first posting of this page (superseded by eu_entry_correct.py)"'))
m = re.search(r"^(\s*)- path: findings/code/" + ID + r"/eu_entry\.py\n(\s*)label: .*$", fm, re.M)
rep("python -I tools/eu_entry.py <repo_root>   #", "python -I tools/eu_entry.py <repo_root>; python -I tools/eu_entry_correct.py <repo_root>   #")
m = re.search(r"^(\s*)- path: findings/code/" + ID + r"/eu_entry\.py\n(\s*)label: .*$", fm, re.M)
ins = "".join(f"\n{m.group(1)}- path: findings/code/{ID}/{n}\n{m.group(2)}label: \"{l}\"" for n, l in att)
fm = fm[:m.end()] + ins + fm[m.end():]
open(page, "w", encoding="utf-8", newline="\n").write(fm + "\n---\n" + body)
here = os.path.dirname(os.path.abspath(__file__))
for n in ("eu_entry_correct.py", "eu_ids.py", "eu_entry.py"):
    shutil.copyfile(os.path.join(here, n), os.path.join(code, n))
if os.path.exists(os.path.join(here, "eu_verify.py")):  # verify.py is kept under this name beside the other tools
    shutil.copyfile(os.path.join(here, "eu_verify.py"), os.path.join(code, "verify.py"))
print(f"raw {raw:+.3f} +- {eraw:.3f}; registered {reg:+.3f} +- {ereg:.3f}; head {head} zflat {zflat}; controls {g21}+{agn}; z blind {zblind:.2f}; dM {min(dm):.2f}-{max(dm):.2f}; body words {len(body.split())}")
