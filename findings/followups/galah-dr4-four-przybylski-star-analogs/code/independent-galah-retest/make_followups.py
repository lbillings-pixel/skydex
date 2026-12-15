"""Write the two Skydex follow-up pages (one per parent entry) from the A3 tables; every number comes from
verify.py facts(), which verify.py then checks against the pages.

Usage: python -I make_followups.py <dir with verify.py (or verify_a3.py) and the a3_*.json tables> <prereg commit>
                                    <A2 commit> <A3 commit> <out dir> [<code and history URL>]
Writes <out dir>/galah-dr4-four-przybylski-star-analogs.md and <out dir>/galah-dr4-seven-przybylski-star-analogs.md
"""
import importlib.util
import sys

sys.dont_write_bytecode = True
from pathlib import Path

D = Path(sys.argv[1])
PREREG, A2, A3 = sys.argv[2:5]
OUT = Path(sys.argv[5])
HIST = sys.argv[6] if len(sys.argv) > 6 else "PUBLIC_HISTORY_LINK"
vf = D / "verify.py" if (D / "verify.py").exists() else D / "verify_a3.py"
spec = importlib.util.spec_from_file_location("verify_mod", vf)
V = importlib.util.module_from_spec(spec)
spec.loader.exec_module(V)
res = V.compute(D)
P1712, P1749 = "galah-dr4-four-przybylski-star-analogs", "galah-dr4-seven-przybylski-star-analogs"
SLUG = "independent-galah-retest"
CODE = f"findings/followups/{P1712}/code/{SLUG}"
FILES = [("verify.py", "Standard-library verifier: recomputes every number on both pages from the tables and checks it against them (< 1 s)"),
         ("a3_C1_p90.json", "Per-star line EWs with every ensemble member's EW, continuum C1 (90th percentile); controls and injection rows"),
         ("a3_C2_p80.json", "The same under continuum C2 (80th percentile)"),
         ("a3_C3_lin.json", "The same under continuum C3 (straight line through per-1-A 90th percentiles)"),
         ("a3_summary.json", "Stage-1 gate, binarity data, both entries' own values (read from their catalog.csv)"),
         ("measure.py", "Line measurement from GALAH DR4 spectra (all continua, stages 1 and 2)"),
         ("build_sets.py", "Control, ensemble and target selection (GALAH DR4 catalogue, Renson & Manfroid 2009)"),
         ("gate_a3.py", "Pre-registered stage-1 gate across the three continua"),
         ("make_tables_a3.py", "Builds the tables from the measurement outputs"),
         ("make_followups.py", "Writes both pages from the tables"),
         ("RULES_A3.json", "Pre-registered rules (A3); copy with the repository owner's name replaced"),
         ("prereg.md", "Pre-registration with amendments A1-A3 and the stage-1 control log; copy with the owner's name replaced")]
DATA = ("GALAH DR4 analysis_products_single spectra and allspec catalogue (Data Central); Renson & Manfroid 2009 "
        "(VizieR III/260); Ghazaryan et al. 2019 roAp list (J/MNRAS/487/5922); Gaia DR3 (ESA TAP)")
HEAD = ("| Star | Robust (continua passed) | Eu II 6645 z | Nd III 5852 z | Pr/Nd III 5844 z | Pr III 6707 z | Pr III 7782 z | "
        "Nd III 5852 excess (mA) | Eu II minus claimed twin (mA) | {ba} z | O I z |\n|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")


def front(parent, title, summary, evidence, plot_t, plot_r, series_label):
    assert 24 <= len(summary) <= 280, (len(summary), summary)
    assert 8 <= len(title) <= 140
    ev = "\n".join(f'  - label: "{a}"\n    value: "{b}"' for a, b in evidence)
    files = "\n".join(f'    - path: "{CODE}/{f}"\n      label: "{lab}"' for f, lab in FILES)
    return f"""---
parent: {parent}
id: {SLUG}
title: "{title}"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "{summary}"
evidence:
{ev}
plot:
  mode: timeseries
  x_label: "Nd III 5852 excess over matched normal stars (mA), continuum C1"
  y_label: "Pr III 7782 excess (mA)"
  series:
  - label: "{series_label}"
    style: points
    color: "#dc2626"
    points:
{plot_t}
  - label: "REE-strong catalogued Ap stars in GALAH (incl. roAp HD 69013)"
    style: points
    color: "#2563eb"
    points:
{plot_r}
reproduce:
  command: "python3 {CODE}/verify.py {CODE} findings/followups/{P1712}/{SLUG}.md findings/followups/{P1749}/{SLUG}.md"
  files:
{files}
  data_inputs: "{DATA}"
---
"""


def pts(names, which):
    out = []
    for n in names:
        s = res["targets"][n]["per"]["C1_p90"]["scores"] if which == "t" else res["reference"]["C1_p90"]["scores"][n]
        if "PrIII_7782" in s:
            out.append(f"    - [{s['NdIII_5852']['excess']:.1f}, {s['PrIII_7782']['excess']:.1f}]")
    return "\n".join(out)


METHOD = """We re-measured each star from its GALAH DR4 spectrum with our own code (own line windows and equivalent widths),
against its 30 nearest normal GALAH stars in (Teff, log g, [Fe/H], v sin i) and a 100-star ensemble spanning +-500 K.
A line holds at z >= 5 against both ensembles with the excess centred on the line (0.15 A). A star is reproduced if
Eu II 6645, Nd III 5852 and a Pr feature hold. Because z depends on how the continuum is set, every star was measured
under three continuum definitions fixed before measurement; "robust" means reproduced under all three."""

REF = """The comparison set is the {ref_pass} (Sr/Cr/Eu types) that pass the same rule under C1:
HD 69013 (Renson 19140; the only star of the Ghazaryan et al. 2019 roAp list found in GALAH; two members without a Renson position not checked), Renson 28270, Renson 14110 and
HD 161459 (Renson 45500, V834 Ara; roAp, Martinez, Kurtz & Kauffmann 1991). HD 101065 is not in GALAH.{ref_extra}"""


def method_notes(F):
    return f"""## Method notes and deviations
Pre-registered (commit {PREREG}). Our first control rules failed before any target was measured; amendment A2 (commit
{A2}) changed the line rule, the positive control and the classification after we saw the controls. Amendment A3
(commit {A3}) added the seven stars of `{P1749}` and the three-continuum rule after we had seen our results for the
four stars of `{P1712}` and three reviewers' re-measurements, but before any spectrum of the seven was downloaded.
A3 is therefore not blind with respect to the method. Controls under A3: {F['controls']}; {F['hd69013']}; the second
roAp control used by `{P1749}` (roAp, Holdsworth et al. 2014), {F['tic']} (its Eu II 6645 excess is near our detection limit), so a
"partial" verdict is not evidence against an REE excess. Injected lines are {F['ratio']}; {F['ew90']} (90% detection) depending on
line and continuum. Under our first (raw-EW) classification TYC 5417-664-1 was borderline (see prereg.md and the
history). RULES_A3.json and prereg.md are attached with the repository owner's name replaced, so the sha256 in the
pre-registration commit messages does not match the copies."""


def page(which):
    F = V.facts(res, which)
    T = [n for n, d in res["targets"].items() if d["info"]["set"] == which]
    assert all(res["targets"][n]["status"] == "partial" for n in ("TYC 8894-243-1", "TYC 8242-3256-1"))
    assert res["targets"]["UCAC4 566-009455"]["status"] == "not_reproduced"
    refn = list(res["reference"]["C1_p90"]["scores"])
    other = P1749 if which == "1712" else P1712
    if which == "1712":
        parent = P1712
        title = "Independent re-test: REE excess reproduced, at the level of REE-strong catalogued Ap stars in GALAH"
        summary = (f"Own-code GALAH DR4 re-measurement under three continuum choices: REE line excess {F['robust']} "
                   f"(TYC 8894-243-1 in {res['targets']['TYC 8894-243-1']['n_rep']} of 3); 0 of {res['controls']['C1_p90']['null_n']} null stars pass; none stronger than 4 REE-strong catalogued Ap "
                   f"stars incl. roAp HD 69013. Analog label not supported.")
        ev = [("Excess reproduced", f"{F['robust']}; {F['partial']}; {F['twins']}"),
              ("Not distinctive", f"Nd III 5852 excess {F['tg_nd']} vs {F['ref_nd']} in the 4 REE-strong Ap stars; {F['none_extreme']}"),
              ("Weaker than claimed", f"{F['oi']}; {F['ba']}; {F['pr6707']}"),
              ("Controls", f"{F['controls']}; {F['hd69013']}")]
        specific = f"""- **Weakest case.** {F['weak']} under the three continua: it passes under two.
- **Other REE lines.** {F['other_lines']}.
- **Weaker than the entry says.** Against ensembles of normal stars (star-to-star scatter included, not only pixel
  noise): {F['oi']}; {F['ba']}; {F['pr6707']}."""
        ba = "Ba II 6497"
    else:
        parent = P1749
        W = "zero one two three four five six seven".split()
        nrob = sum(1 for n in T if res["targets"][n]["status"] == "robust")
        title = f"Independent re-test: REE excess reproduced in {W[nrob]} of {W[len(T)]}, at the level of REE-strong catalogued Ap stars"
        summary = (f"GALAH DR4, three continua: REE excess {F['robust']}, 1 partial; {F['u566_tiny']}. "
                   f"Vs 4 REE-strong catalogued Ap stars incl. roAp HD 69013, {F['hd314622_short']}; none is extreme.")
        ev = [("Excess reproduced", f"{F['robust']}; {F['partial']}; not reproduced under our rule: {F['u566_short']}; {F['twins']}"),
              ("Not distinctive", f"Nd III 5852 excess {F['tg_nd']} vs {F['ref_nd']} in the 4 REE-strong Ap stars; {F['none_extreme']}"),
              ("Weaker than claimed", f"{F['oi']}; {F['ba']}; {F['pr6707']}"),
              ("Controls", f"{F['controls']}; {F['hd69013']}")]
        specific = f"""- **UCAC4 566-009455 fails our rule narrowly.** {F['u566_held']} hold under all three continua, but its
  {F['u566']}; its Pr III 7782 and O I lines fall in a detector gap. It shows an REE excess in
  some lines but does not pass the pre-registered test. Conversely, {F['u251']}.
- **Closest to the reference.** {F['hd314622']} (Renson 28270 is stronger), so it does not meet our pre-registered
  "extreme" test, which needs Nd III 5852 and a Pr line.
- **Other REE lines.** {F['other_lines']}. The extreme test uses Nd III 5852 and the Pr lines only, as pre-registered; margins of a few mA depend on the
  measurement method (an independent reviewer's re-measurement put HD 314622 below Renson 28270 in Nd III 5802).
- **Weaker than the entry says.** Against ensembles of normal stars (star-to-star scatter included, not only pixel
  noise): {F['oi']}; {F['ba']}; {F['pr6707']}.
- **Binarity.** {F['rvflag']}; RV variability in Ap stars can also come from spots."""
        ba = "Ba II 6497"
    body = f"""
## Evidence
{METHOD}

- **The rare-earth excess is real** in most of these stars: {F['robust']}, {F['partial']}. {F['twins']}.
- **It is not unusual for an Ap star in GALAH.** {REF.format(ref_pass=F['ref_pass'], ref_extra=(' ' + F['ref_extra'] + '.') if 'ref_extra' in F else '')} The {len(refn)} reference stars' Nd III 5852 excess is {F['ref_nd']}; these stars have
  {F['tg_nd']}, and {F['none_extreme']}.
{specific}

## Measured
z against the 30-star ensemble, continuum C1; excess = EW minus the ensemble median. In brackets: the entry's values
({"for Ba, its median over Ba II lines" if which == "1712" else "for Ba, its Ba II 6496"}).

{HEAD.format(ba=ba)}
{F['table']}

## Inferred
These are REE-rich chemically peculiar (Ap-type) stars. On GALAH spectra their Nd III, Pr III and Eu II lines are as
strong as those of the REE-strong catalogued Ap stars observed by the same survey, and none meets our pre-registered
"extreme" test, so these spectra do not support calling any of them a Przybylski's Star analog. Whether any is extreme needs abundances from higher-resolution spectra.
The same analysis covers the stars of `{other}` (companion follow-up).

## Prior work
The stars were reported by @SinatrasC (`{P1712}`) and @rpinho (`{P1749}`). GALAH DR3 (Buder et al. 2021) already
lists strongly enhanced La and Eu, Nd or Sm abundances for all eleven stars (`{P1712}` itself quotes DR3 [Lan/Fe]),
with no chemically-peculiar classification; none is in an Ap, CP or roAp catalogue we checked. The Zenodo record of `{P1749}` (@rpinho, 10.5281/zenodo.25245136) says its pipeline recovered the four
stars of `{P1712}` as positive controls (no per-star numbers) and keeps the analog label; we found no other re-test of
either entry. @WoshuaJolk's audits of two other claimed analogs (TYC 9263-765-1, UCAC4 300-080651) reached a similar
conclusion for those stars ("ordinary cool roAp" and "ordinary Ap (CrEu)", not Przybylski analogs);
`bps-cs-22959-0126-and-ree-ap-r2-survey` ranked GALAH DR4 REE line strength against HD 69013 and V834 Ara.

## Left out and not checked
Abundances, magnetic fields, TESS photometry, BPS CS 22959-0126, tellurics near Pr III 7782. One GALAH visit per star, so no second-epoch test. {F['ruwe']} (the entries quote Gaia DR4); {F['rvflag']}.
{(F['shared_twin'] + ' (counted once per target).') if 'shared_twin' in F else ''}
{F['measurable']}.

{method_notes(F)}

## Reproduce
`python3 {CODE}/verify.py {CODE} findings/followups/{P1712}/{SLUG}.md findings/followups/{P1749}/{SLUG}.md`
(standard library, offline). Code and history: {HIST}
"""
    plot_t = pts(T, "t")
    plot_r = pts(refn, "r")
    n_pts = plot_t.count("- [")
    lab = "Claimed analogs in this entry" if n_pts == len(T) else \
        f"Claimed analogs in this entry ({n_pts} of {len(T)}; " + ", ".join(
            n for n in T if "PrIII_7782" not in res["targets"][n]["per"]["C1_p90"]["scores"]) + " has no Pr III 7782 coverage)"
    return front(parent, title, summary, ev, plot_t, plot_r, lab) + body


OUT.mkdir(parents=True, exist_ok=True)
for which, p in (("1712", P1712), ("1749", P1749)):
    txt = page(which)
    (OUT / f"{p}.md").write_text(txt, encoding="utf-8", newline="\n")
    print("wrote", p, len(txt.split()), "words")
