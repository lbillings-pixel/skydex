"""Write the follow-up page from the attached tables; every number comes from verify.compute().

Usage: python -I make_page_b.py <attachments dir> <out page.md> <pinned code-and-history URL>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify  # noqa: E402

att, out, history = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
F = verify.compute(att)
P = "bps-cs-22959-0126-and-ree-ap-r2-survey"
ID = "independent-galah-tess-retest"
CODE = f"findings/followups/{P}/code/{ID}"
FLAG = "BPS CS 22959-0126"
assert F["flag_status"] == "robust" and F["flag_label"] == "comparable" and F["flag_below_refmax"]
assert F["n_extreme"] == "0" and F["no_prior"] == [FLAG, "GALAH 200515003701040"]
assert F["notrep_names"] == ["TYC 503-1614-1", "HD 161707", "HD 182178"] and F["partial_names"] == ["GALAH 200515003701040"]
assert F["below_min_names"] == ["TYC 5607-741-1"] and F["tess_unusable"] == [102] and F["neighbours_g16"] == "0"
assert F["k2_flagged"] == ["TYC 503-1614-1"] and F["k1_stars"] == ["UCAC4 291-051814"]
ER = F["eu_z_ranges"]
DR3T = F["flag_dr3_teff"]
TITLE = (f"Re-test: BPS CS 22959-0126's REE lines and 11.15-min signal reproduced; one GALAH Ap star has stronger "
         f"Nd/Pr III; {F['n_prior']} on record")
assert 8 <= len(TITLE) <= 140, len(TITLE)
assert F["r28270_stronger"]
H = F["flag_holds_per_cont"]
assert H[0] == H[1] == 8
BM_N, BM_K = F["below_min_detail"]["TYC 5607-741-1"]


def pts(lst):
    return "\n".join(f"    - [{x}, {y}]" for x, y in lst)


files = [("verify.py", "Standard-library verifier: recomputes every z, verdict and count from the tables and checks each number on this page (< 1 s)"),
         ("b_C1_p90.json", "Per-star line EWs with every ensemble member's EW, continuum C1 (90th percentile); the 4 reference Ap stars; repeats"),
         ("b_C2_p80.json", "The same under continuum C2 (80th percentile)"),
         ("b_C3_lin.json", "The same under continuum C3 (straight line through per-1-A 90th percentiles)"),
         ("b_summary.json", "Per-star verdicts under the three continua, flagship vs HD 69013 and vs the reference set"),
         ("stage1_b_gate.json", "Pre-registered stage-1 gate (HD 69013, 495 null stars, 25 Am stars, injections)"),
         ("tess_b2.json", "TESS: per-sector peak, amplitude, S/N, random-frequency nulls and pixel localisation; HD 69013 control"),
         ("gaia_neighbours_b2.json", "Gaia DR3 sources with G < 16 within 60 arcsec of BPS CS 22959-0126"),
         ("prior_records.json", "Earlier records: GALAH DR3 [La,Ce,Nd,Eu,Sm/Fe] with flags, Gaia DR3/DR4 classes, Renson, Balona 2022"),
         ("parent_values.json", "The entry's own GALAH Eu II 6645 EWs, read from its results.json"),
         ("parent_values.py", "Reads them"),
         ("k2_binarity_b.json", "GALAH visits and Gaia DR3 binarity indicators"),
         ("measure.py", "Line measurement from GALAH DR4 spectra (unchanged from the #1769 pipeline except two guards for targets without a claimed twin)"),
         ("build_sets.py", "Control, ensemble and target selection"),
         ("gate_a3.py", "Stage-1 gate across the three continua"),
         ("combine_b.py", "Combines the three continua into per-star verdicts"),
         ("tess_check.py", "TESScut download and own aperture photometry, amplitude spectra, nulls, localisation"),
         ("gaia_neighbours.py", "Gaia DR3 neighbour query (ESA TAP)"),
         ("prior_records.py", "Earlier-record verdicts from the saved catalogue replies"),
         ("k2_binarity.py", "Binarity flags (GALAH, Gaia DR3)"),
         ("make_page_b.py", "Writes this page from the tables"),
         ("RULES_B.json", "Pre-registered rules (frozen A3 rules of #1769 with the 11 targets); copy with the repository owner's name replaced"),
         ("prereg.md", "Pre-registration with amendments B1-B4")]
fl = "\n".join(f'    - path: "{CODE}/{f}"\n      label: "{lab}"' for f, lab in files)

rows = "\n".join("| " + " | ".join(r) + f" | {F['prior_rows'][r[0]][0]} | {F['prior_rows'][r[0]][1]} |" for r in F["rows"])
refrows = "\n".join("| " + " | ".join(r) + " | - | catalogued Ap (Renson) |" for r in F["refrows"])
trows = "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in F["tess_rows"])
hd_snr = F["tess_hd_snr"]

page = f'''---
parent: {P}
id: {ID}
title: "{TITLE}"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "Frozen #1769 GALAH test: BPS CS 22959-0126 REE excess robust, 11.15-min signal on its TESS pixel in {F['tess_det']} sectors; Renson 28270 has stronger Nd III/Pr III lines (line strengths, not abundances). Track A1: robust {F['n_robust']} of {F['n_measurable']}; {F['n_prior']} already on record."
evidence:
  - label: "Flagship reproduced"
    value: "BPS CS 22959-0126: REE excess robust under all three continua (Eu II 6645 z = {F['flag_eu_z_range']}, Nd III 5852 z = {F['flag_nd5852_z_range']}); 11.15-min signal in {F['tess_det']} usable TESS sectors (S/N {F['tess_snr']}), within 1 TESS pixel (21 arcsec) of the star"
  - label: "Not the strongest Ap star"
    value: "Its excess exceeds roAp HD 69013's in {F['flag_above_hd69013']} REE features, but Renson 28270 (F5 Sr Eu) is stronger in Nd III 5852 ({F['r28270_nd5852_excess']} vs {F['flag_nd5852_excess']} mA) and in all three Pr features under every continuum. Line strengths, not abundances: the reference stars are {F['refs_hotter']} K hotter in GALAH DR4"
  - label: "Track A1"
    value: "Of {F['n_measurable']} measurable stars: robust {F['n_robust']}, partial {F['n_partial']}, not reproduced {F['n_notrep']} (TYC 503-1614-1, HD 161707, HD 182178; Eu II 6645 z <= {F['notrep_eu_zmax']}, excess {F['notrep_eu_excess']} mA, below the test's {F['ew90_eu']} mA detection level: not evidence that Eu is absent)"
  - label: "Already on record"
    value: "{F['n_prior']}: {F['prior_dr3']} with [La, Ce, Nd or Eu/Fe] >= +1.0 (flag 0) in GALAH DR3 (2021), HD 161707 a Gaia DR3 CP/roAp-class variable; none for BPS CS 22959-0126 by that rule (DR3 [Sm/Fe] {F['flag_sm']})"
plot:
  mode: timeseries
  x_label: "Nd III 5852 excess over matched normal stars (mA), continuum C1"
  y_label: "Eu II 6645 excess (mA)"
  series:
  - label: "BPS CS 22959-0126"
    style: points
    color: "#dc2626"
    points:
{pts(F['plot_flag'])}
  - label: "Other Track A1 stars"
    style: points
    color: "#f59e0b"
    points:
{pts(F['plot_targets'])}
  - label: "REE-strong catalogued Ap stars in GALAH (incl. roAp HD 69013)"
    style: points
    color: "#2563eb"
    points:
{pts(F['plot_refs'])}
reproduce:
  command: "python3 {CODE}/verify.py {CODE} findings/followups/{P}/{ID}.md"
  files:
{fl}
  data_inputs: "GALAH DR4 analysis_products_single spectra and allspec catalogue (Data Central); TESS SPOC FFI cutouts (MAST TESScut); Gaia DR3 (ESA TAP); GALAH DR3 J/MNRAS/506/150, Renson & Manfroid 2009 III/260, Balona 2022 J/MNRAS/510/5743 (VizieR); Gaia DR3 and DR4 variability classifications"
---

## Evidence
We applied the GALAH test of our earlier follow-ups (#1769), unchanged except for the targets, to the 11 Track A1
stars. Each star's own GALAH DR4 spectrum is measured with our own line windows against its 30 nearest normal GALAH
stars in (Teff, log g, [Fe/H], v sin i) and a 100-star ensemble spanning +-500 K. A line holds at z >= 5 against
both ensembles with the excess centred on the line; a star is reproduced if Eu II 6645, Nd III 5852 and a Pr
feature hold. Every star is measured under three continuum definitions; "robust" = reproduced under all three. The
pre-registered "extreme" test asks whether a star's Nd III 5852 excess and a Pr excess exceed those of a fixed set of 4
REE-strong catalogued Ap stars in GALAH (HD 69013 = Renson 19140, Renson 28270, Renson 14110, HD 161459 = Renson 45500;
chosen in #1769, where they passed the same rule).

- **BPS CS 22959-0126 is an REE-rich star with an 11.15-min signal.** All {H[0]} REE features hold under two continua and {H[2]} under the third.
  Our own aperture photometry of TESS FFI cutouts finds the signal at {F['tess_f']} d^-1 in {F['tess_det']} usable 200-s sectors
  (S/N {F['tess_snr']}, amplitude {F['tess_amp']} ppm in our aperture; {F['tess_null']} random frequencies reach S/N 4), with the strongest pixel within 1 TESS pixel (21 arcsec) of the star and no
  other Gaia DR3 source with G < 16 within 60". Our test does not localise below one pixel; the author's pixel maps
  (`tess-pixel-centroid-and-85d-wd-binary`) localise it more finely. The control roAp star HD 69013 is detected in {F['tess_hd']} of its sectors (S/N {hd_snr}).
- **One catalogued Ap star has stronger Nd III and Pr III lines.** Its line excess exceeds HD 69013's in {F['flag_above_hd69013']} REE features
  under every continuum (Pr III 6707 by {F['flag_pr6707_vs_hd69013']} mA; Pr III 7782 is weaker, {F['flag_pr7782_vs_hd69013']} mA), and it beats {F['flag_nd_beats']} reference stars in Nd III 5852.
  But Renson 28270 (F5 Sr Eu) is stronger in Nd III 5852 ({F['r28270_nd5852_excess']} vs {F['flag_nd5852_excess']} mA; the 4 reference stars span {F['refs_nd5852_range']} mA under C1)
  and in all three Pr features, so it fails the extreme test under all three continua. Its Eu II 6645 excess ({F['flag_eu_excess']} mA) is the largest of the five (references at most {F['refs_eu_excess_max']} mA).
  These are line strengths, not abundances. GALAH DR4 gives BPS CS 22959-0126 Teff = {F['flag_teff']} K and the reference stars are {F['refs_hotter']} K hotter
  (Renson 28270: {F['r28270_teff']} K); Nd III and Pr III lines weaken in cooler stars, so equal line strength in a cooler star means more Nd and Pr.
  GALAH DR3 gives BPS CS 22959-0126 Teff = {DR3T} K, so the size of this effect is uncertain.
- **The other Track A1 stars.** Of {F['n_measurable']} measurable stars, {F['n_robust']} are robust, {F['n_partial']} partial
  (GALAH 200515003701040: Eu II 6645 z = {ER['GALAH 200515003701040']}) and {F['n_notrep']} not reproduced, each for lack of an Eu II 6645
  excess over matched normal stars: TYC 503-1614-1 (z = {ER['TYC 503-1614-1']}, although its Nd III and Pr III 7782 lines hold), HD 161707 ({ER['HD 161707']}),
  HD 182178 ({ER['HD 182178']}). This is not evidence that Eu is absent: their Eu II excesses ({F['notrep_eu_excess']} mA) are below the {F['ew90_eu']} mA
  that injection tests recover 90% of the time, and our Eu II 6645 EWs agree roughly with the entry's (mA, ours vs entry: {F['notrep_ew_vs_entry']}).
  HD 161707 and TYC 6808-1379-1 sit at Teff = {F['grid_tmax']} K, the upper edge of the GALAH DR4 grid ({F['grid_n']} spectra share it), so their matched ensembles are not matched in Teff. None is extreme. TYC 5607-741-1 has only {BM_N} matched normal stars (rule minimum 15) and is reported separately: partial, {BM_K}.
- **"Previously uncatalogued" holds for {F['n_no_prior']}.** {F['n_prior']} stars already have an REE or CP record: {F['prior_dr3']} have
  [La, Ce, Nd or Eu/Fe] >= +1.0 with flag 0 in GALAH DR3 (Buder et al. 2021), and HD 161707 is a Gaia DR3 variable classed
  ACV|CP|MCP|ROAM|ROAP|SXARI. No such record for BPS CS 22959-0126 or GALAH 200515003701040, but GALAH DR3 gives BPS CS 22959-0126 [Sm/Fe] = {F['flag_sm']} (flag 0), outside our pre-registered element list.

## Measured
z against the 30-star ensemble under continuum C1; excess = EW minus the ensemble median. Earlier records: GALAH DR3
abundances meeting the rule and catalogue classes.

| Star | Robust (continua passed) | Eu II 6645 z | Nd III 5852 z | Pr/Nd III 5844 z | Pr III 6707 z | Pr III 7782 z | Nd III 5852 excess (mA) | GALAH DR3 (flag 0) | Classification |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
{rows}
{refrows}

TESS (own photometry, 3 x 3 pixel aperture; S102 has no usable flux in the cutout):

| Sector | Peak (d^-1) | Amplitude (ppm, diluted) | S/N | Strongest pixel offset (px) |
|---:|---:|---:|---:|---:|
{trows}

## Inferred
BPS CS 22959-0126 is an REE-rich chemically peculiar star with an 11.15-min signal within one TESS pixel of it: the
combination expected of a cool roAp star, as the entry says. The entry ranks it ahead of HD 69013 ("Strongest
rare-earth spectrum in the 104-star GALAH DR4 sample"), and our line-by-line comparison agrees for {F['flag_above_hd69013']}
features; but its Nd III and Pr III lines are not stronger than those of a catalogued F-type Sr-Eu star in the same
survey, so these line strengths do not support the Przybylski-analog label. Abundances, which allow for its lower
Teff, could still set it apart. Its Eu II 6645 line is the strongest of the set.
Most Track A1 stars are real REE-rich Ap stars, but {F['n_prior']} were already recorded as such.

## Prior work
The stars and the pulsation were reported by @woshuajolk (`{P}`). The author's follow-ups `tess-pixel-centroid-and-85d-wd-binary`
(pixel Fourier maps in S67, S93, S94 placing the signal on the star) and `tess-13sigma-roemer-timing-and-galex-wd`
(pulsation timing) are consistent with our TESS result; we did not test the 85-d binary. GALAH DR3 (Buder et al.
2021) and the Gaia DR3 variability classification (2022) are the earlier records above. `tyc-9263-765-1-tic-263630223-rapid-pulsator-heavy-elements`
(@0100001001101111) lists TYC 9268-1267-1 and UCAC4 243-181189 as held candidates. We found the 11.15-min pulsation of
BPS CS 22959-0126 (TIC 464490800) in no roAp catalogue or survey paper we searched (Balona 2022; VSX; Gaia DR3/DR4
classes; the source text of TESS roAp survey papers, 2019-2026); no one else has re-tested the entry.

## Left out and not checked
Abundances, magnetic fields, UVES and APOGEE spectra, Tracks A2 and B, the 85-d binary. Whether the true frequency is
129.17 d^-1 or its super-Nyquist alias 302.82 d^-1. Gaia sources fainter than G = 16 near BPS CS 22959-0126 (TESS pixels are
21"). SIMBAD reference lists (service unavailable on 2026-12-15), ADS full text and the ESO 111.2558.001 programme
description (HTTP 403) were not checked, so an earlier mention of the star's peculiarity cannot be excluded. One GALAH visit
per star except UCAC4 291-051814, whose {F['k1_n_spectra']} other spectra give z >= {F['k1_min_z']} in every REE line it passes. Gaia DR3 RV
variability (p < 0.01) flags TYC 503-1614-1. GALAH DR3 lists enhanced [Eu/Fe] for TYC 503-1614-1 and HD 182178 (table
above) although we find no Eu II 6645 excess in their DR4 spectra; we did not investigate why. The TESS data are the same FFIs the entry used (independent code, not independent data).

## Method notes and deviations
Pre-registered (commit 5cc0973d) before any target spectrum was read: the A3 rules of #1769 with only the targets
changed. Amendments: B1 (b295da1f) treats a target with fewer than 15 matched normal stars separately; B2 (8dfc65b0) set the
TESS method after only the sector list had been read; B3 (e90385ef) excluded S102, whose cutout holds no usable flux,
before any light curve was computed; B4 corrects a sentence of the pre-registration that described the line rule wrongly
(no rule or code change). The stage-1 gate passed unchanged: HD 69013 reproduced under all three continua, {F['null_any']} null stars.
The method is not blind (we designed it in #1769), but the targets' results were not seen before it was frozen. We
also wrote the time of B1 and B2 wrongly at first and corrected it to the commit times. RULES_B.json is attached with
the repository owner's name replaced, so its sha256 differs from the one in the pre-registration commit message.

## Reproduce
`python3 {CODE}/verify.py {CODE} findings/followups/{P}/{ID}.md`
(standard library, offline). Code and history: {history}
'''
out.write_text(page, encoding="utf-8", newline="\n")
print("written", out, len(page))
