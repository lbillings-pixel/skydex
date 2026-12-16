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
TITLE = F["title"]
PH, FM = F["ph"], F["fm"]
assert F["r28270_stronger"]
H = F["flag_holds_per_cont"]
assert H[0] == H[1] == 8
BM_N, BM_K = F["below_min_detail"]["TYC 5607-741-1"]


def pts(lst):
    return "\n".join(f"    - [{x}, {y}]" for x, y in lst)


files = [("verify.py", "Standard-library verifier: recomputes every z, verdict and count from the tables and checks the numbers and result-dependent wording on this page, front matter and body separately (< 1 s)"),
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

rows = "\n".join(F["table_rows"])
trows = "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in F["tess_rows"])
hd_snr = F["tess_hd_snr"]
FAIL = "; ".join(PH[f"fail:{n}"] for n in F["notrep_names"])

page = f'''---
parent: {P}
id: {ID}
title: "{TITLE}"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "Frozen #1769 GALAH test: BPS CS 22959-0126 REE excess robust, {FM['sum1']}; Renson 28270 has stronger Nd III/Pr III lines (line strengths, not abundances). {FM['sum2']}; {FM['sum3']}."
evidence:
  - label: "Flagship reproduced"
    value: "BPS CS 22959-0126: REE excess robust under all three continua ({FM['ev1']}); 11.15-min signal {FM['ev2']}"
  - label: "Not the strongest Ap star"
    value: "Its excess {FM['ev3']}, but Renson 28270 (F5 Sr Eu) is stronger in Nd III 5852 {FM['ev4']}. Line strengths, not abundances: {FM['ev5']}"
  - label: "Track A1"
    value: "Of {F['n_measurable']} measurable stars: {FM['ev6']} (TYC 503-1614-1, HD 161707, HD 182178); {FM['ev7']}; {FM['ev8']}, so not evidence that Eu is absent"
  - label: "Already on record"
    value: "{FM['ev9']} (2021), HD 161707 a Gaia DR3 CP/roAp-class variable; none for BPS CS 22959-0126 by that rule {FM['ev10']}"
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
stars: each star's GALAH DR4 spectrum against its 30 nearest normal GALAH stars in (Teff, log g, [Fe/H], v sin i) and a
100-star ensemble spanning +-500 K. A line holds at z >= 5 against both, centred on the line; a star is reproduced if
Eu II 6645, Nd III 5852 and a Pr feature hold; "robust" = reproduced under all three continuum definitions. The
"extreme" test compares the Nd III 5852 and Pr excesses with a fixed set of 4 REE-strong catalogued Ap stars in GALAH
(HD 69013 = Renson 19140, Renson 28270, Renson 14110, HD 161459 = Renson 45500; chosen in #1769).

- **BPS CS 22959-0126 is an REE-rich star with an 11.15-min signal.** {PH['holds']} (Eu II 6645 z = {F['flag_eu_z_range']}, Nd III 5852 z = {F['flag_nd5852_z_range']}).
  Our own photometry of TESS FFI cutouts finds the signal at {F['tess_f']} d^-1 in {F['tess_det']} usable 200-s sectors
  (S/N {F['tess_snr']}, amplitude {F['tess_amp']} ppm in our aperture; {F['tess_null']} random frequencies reach S/N 4), strongest pixel {PH['pix']},
  {PH['nb']}. We do not localise below one pixel; the author's pixel maps
  (`tess-pixel-centroid-and-85d-wd-binary`) do. {PH['hddet']} (S/N {hd_snr}).
- **One catalogued Ap star has stronger Nd III and Pr III lines.** The flagship's excess {PH['hd69']}
  under every continuum (Pr III 6707 only {PH['within']}; Pr III 7782 weaker, {F['flag_pr7782_vs_hd69013']} mA) and it {PH['beats']}.
  But Renson 28270 (F5 Sr Eu) {PH['r28']} ({F['r28270_nd5852_excess']} vs {F['flag_nd5852_excess']} mA; reference range {F['refs_nd5852_range']} mA under C1)
  {PH['r28pr']}, so it fails the extreme test under all three continua. Its Eu II 6645 excess ({F['flag_eu_excess']} mA)
  {PH['eu5']} (references at most {F['refs_eu_excess_max']} mA); {PH['eutop']}.
  These are line strengths, not abundances: GALAH DR4 gives the flagship Teff = {F['flag_teff']} K and {PH['hotter']}
  (Renson 28270: {F['r28270_teff']} K). Nd III and Pr III lines weaken in cooler stars, so equal lines in a cooler star mean more Nd and Pr.
  But {PH['flagsp']} and {PH['dr3teff']}, so the size of this effect is uncertain.
- **The other Track A1 stars.** {PH['counts']}
  (GALAH 200515003701040: Eu II 6645 z = {ER['GALAH 200515003701040']}) {PH['notrep']}: {FAIL}; {PH['euonly']}.
  This is not evidence that Eu is absent: their Eu II excesses ({F['notrep_eu_excess']} mA) are below the {F['ew90_eu']} mA that
  injections recover 90% of the time, and our Eu II 6645 EWs are close to the entry's (mA, ours vs entry: {F['notrep_ew_vs_entry']}).
  HD 161707 and TYC 6808-1379-1 sit at Teff = {F['grid_tmax']} K, the upper edge of the GALAH DR4 grid {PH['grid']}, so their
  ensembles are not matched in Teff. None is extreme. {PH['below']}.
- **{PH['uncat']}.** {F['n_prior']} stars already have an REE or CP record: {F['prior_dr3']} have
  [La, Ce, Nd or Eu/Fe] >= +1.0 with flag 0 in GALAH DR3 (Buder et al. 2021), and HD 161707 is a Gaia DR3 variable classed
  ACV|CP|MCP|ROAM|ROAP|SXARI. None for BPS CS 22959-0126 or GALAH 200515003701040, though GALAH DR3 gives BPS CS 22959-0126
  [Sm/Fe] = {F['flag_sm']} (flag 0), outside our pre-registered element list.

## Measured
z against the 30-star ensemble under continuum C1; excess = EW minus the ensemble median.

| Star | Robust (continua passed) | Eu II 6645 z | Nd III 5852 z | Pr/Nd III 5844 z | Pr III 6707 z | Pr III 7782 z | Nd III 5852 excess (mA) | GALAH DR3 (flag 0) | Classification |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
{rows}

TESS (own photometry, 3 x 3 pixel aperture; {PH['unusable']}):

| Sector | Peak (d^-1) | Amplitude (ppm, diluted) | S/N | Strongest pixel offset (px) |
|---:|---:|---:|---:|---:|
{trows}

## Inferred
BPS CS 22959-0126 is an REE-rich chemically peculiar star with an 11.15-min signal within one TESS pixel of it: the
combination expected of a cool roAp star, as the entry says. The entry ranks it ahead of HD 69013 ("Strongest
rare-earth spectrum in the 104-star GALAH DR4 sample"), and {PH['agrees']} (one within
errors); {PH['sample']}. But a catalogued F-type Sr-Eu star in the same survey has stronger Nd III and Pr III lines, so these line
strengths do not support the Przybylski-analog label. Abundances, which allow for its lower Teff, could still set it
apart. Most Track A1 stars are REE-rich chemically peculiar stars, {PH['recorded']}.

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
129.17 d^-1 or its super-Nyquist alias 302.82 d^-1 (the entry's barycentric test favours 129.17 d^-1; we did not repeat it). Gaia sources fainter than G = 16 near the flagship (TESS pixels are
21 arcsec). SIMBAD reference lists (service unavailable on 2026-12-15), ADS full text and the ESO 111.2558.001 programme
description (HTTP 403) were not checked, so an earlier mention of the star's peculiarity cannot be excluded. One GALAH visit
per star except UCAC4 291-051814, {PH['k1']} in every REE line it passes.
{PH['k2']}. GALAH DR3 lists enhanced [Eu/Fe] for TYC 503-1614-1 and HD 182178 (table above) although we find no
Eu II 6645 excess in their DR4 spectra; we did not investigate why. The TESS data are the FFIs the entry used
(independent code, not independent data).

## Method notes and deviations
Pre-registered (commit 8a930c11) before any target spectrum was read: the A3 rules of #1769 with only the targets
changed. Amendments: B1 (827cb2f5) reports a target with fewer than 15 matched normal stars separately; B2 (cb96378b)
set the TESS method after only the sector list had been read; B3 (c84c6180) excluded S102, whose cutout holds no usable
flux, before any light curve was computed; B4 corrects the pre-registration's description of the line rule (no rule or
code change). The stage-1 gate passed: HD 69013 reproduced under all three continua, {F['null_any']} null stars. The method
is not blind (we designed it in #1769), but no target result was seen before it was frozen. RULES_B.json is attached
with the repository owner's name replaced, so its sha256 differs from the pre-registration commit message.
Commit hashes quoted inside files of the code history (prereg.md, make_page_b.py) are those of our private working
branch; the hashes on this page are the public ones.

## Reproduce
`python3 {CODE}/verify.py {CODE} findings/followups/{P}/{ID}.md`
(standard library, offline). Code and history: {history}
'''
out.write_text(page, encoding="utf-8", newline="\n")
print("written", out, len(page))
