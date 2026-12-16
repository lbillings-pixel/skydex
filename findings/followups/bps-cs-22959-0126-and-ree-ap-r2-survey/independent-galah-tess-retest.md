---
parent: bps-cs-22959-0126-and-ree-ap-r2-survey
id: independent-galah-tess-retest
title: "Re-test: BPS CS 22959-0126's REE lines and 11.15-min signal reproduced; one GALAH Ap star has stronger Nd/Pr III; 9 of 11 on record"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "Frozen #1769 GALAH test: BPS CS 22959-0126 REE excess robust, 11.15-min signal on its TESS pixel in 7 of 7 usable sectors; Renson 28270 has stronger Nd III/Pr III lines (line strengths, not abundances). Track A1: robust 6 of 10, not reproduced 3; 9 of 11 already on record."
evidence:
  - label: "Flagship reproduced"
    value: "BPS CS 22959-0126: REE excess robust under all three continua (Eu II 6645 z = 31.1-36.8, Nd III 5852 z = 14.2-17.1); 11.15-min signal in 7 of 7 usable TESS sectors (S/N 10.1-12.7), within 1 TESS pixel (21 arcsec) of the star"
  - label: "Not the strongest Ap star"
    value: "Its excess exceeds roAp HD 69013's in 7 of 8 REE features (Pr III 6707 within errors), but Renson 28270 (F5 Sr Eu) is stronger in Nd III 5852 (166-171 vs 140-147 mA) and in all three Pr features under every continuum. Line strengths, not abundances: the reference stars are 514-1,211 K hotter in GALAH DR4"
  - label: "Track A1"
    value: "Of 10 measurable stars: robust 6, partial 1, not reproduced 3 (TYC 503-1614-1, HD 161707, HD 182178); only TYC 503-1614-1 fails on Eu II 6645 alone; HD 161707 and HD 182178 also lack an Nd III 5852 excess; their Eu II excesses (9-22 mA) are below the test's 80-100 mA detection level, so not evidence that Eu is absent"
  - label: "Already on record"
    value: "9 of 11: 8 with [La, Ce, Nd or Eu/Fe] >= +1.0 (flag 0) in GALAH DR3 (2021), HD 161707 a Gaia DR3 CP/roAp-class variable; none for BPS CS 22959-0126 by that rule (DR3 [Sm/Fe] +2.17)"
plot:
  mode: timeseries
  x_label: "Nd III 5852 excess over matched normal stars (mA), continuum C1"
  y_label: "Eu II 6645 excess (mA)"
  series:
  - label: "BPS CS 22959-0126"
    style: points
    color: "#dc2626"
    points:
    - [146.7, 206.1]
  - label: "Other Track A1 stars"
    style: points
    color: "#f59e0b"
    points:
    - [97.8, 54.3]
    - [85.9, 103.0]
    - [108.8, 125.9]
    - [75.8, 137.3]
    - [65.8, 276.1]
    - [109.1, 103.6]
    - [45.0, 9.4]
    - [49.8, 55.2]
    - [47.4, 13.2]
    - [34.3, 13.8]
  - label: "REE-strong catalogued Ap stars in GALAH (incl. roAp HD 69013)"
    style: points
    color: "#2563eb"
    points:
    - [107.6, 73.1]
    - [171.4, 187.8]
    - [108.8, 149.6]
    - [114.4, 50.0]
reproduce:
  command: "python3 findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/verify.py findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/independent-galah-tess-retest.md"
  files:
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/verify.py"
      label: "Standard-library verifier: recomputes every z, verdict and count from the tables and checks the numbers and result-dependent wording on this page, front matter and body separately (< 1 s)"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/b_C1_p90.json"
      label: "Per-star line EWs with every ensemble member's EW, continuum C1 (90th percentile); the 4 reference Ap stars; repeats"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/b_C2_p80.json"
      label: "The same under continuum C2 (80th percentile)"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/b_C3_lin.json"
      label: "The same under continuum C3 (straight line through per-1-A 90th percentiles)"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/b_summary.json"
      label: "Per-star verdicts under the three continua, flagship vs HD 69013 and vs the reference set"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/stage1_b_gate.json"
      label: "Pre-registered stage-1 gate (HD 69013, 495 null stars, 25 Am stars, injections)"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/tess_b2.json"
      label: "TESS: per-sector peak, amplitude, S/N, random-frequency nulls and pixel localisation; HD 69013 control"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/gaia_neighbours_b2.json"
      label: "Gaia DR3 sources with G < 16 within 60 arcsec of BPS CS 22959-0126"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/prior_records.json"
      label: "Earlier records: GALAH DR3 [La,Ce,Nd,Eu,Sm/Fe] with flags, Gaia DR3/DR4 classes, Renson, Balona 2022"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/parent_values.json"
      label: "The entry's own GALAH Eu II 6645 EWs, read from its results.json"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/parent_values.py"
      label: "Reads them"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/k2_binarity_b.json"
      label: "GALAH visits and Gaia DR3 binarity indicators"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/measure.py"
      label: "Line measurement from GALAH DR4 spectra (unchanged from the #1769 pipeline except two guards for targets without a claimed twin)"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/build_sets.py"
      label: "Control, ensemble and target selection"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/gate_a3.py"
      label: "Stage-1 gate across the three continua"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/combine_b.py"
      label: "Combines the three continua into per-star verdicts"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/tess_check.py"
      label: "TESScut download and own aperture photometry, amplitude spectra, nulls, localisation"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/gaia_neighbours.py"
      label: "Gaia DR3 neighbour query (ESA TAP)"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/prior_records.py"
      label: "Earlier-record verdicts from the saved catalogue replies"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/k2_binarity.py"
      label: "Binarity flags (GALAH, Gaia DR3)"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/make_page_b.py"
      label: "Writes this page from the tables"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/RULES_B.json"
      label: "Pre-registered rules (frozen A3 rules of #1769 with the 11 targets); copy with the repository owner's name replaced"
    - path: "findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/prereg.md"
      label: "Pre-registration with amendments B1-B4"
  data_inputs: "GALAH DR4 analysis_products_single spectra and allspec catalogue (Data Central); TESS SPOC FFI cutouts (MAST TESScut); Gaia DR3 (ESA TAP); GALAH DR3 J/MNRAS/506/150, Renson & Manfroid 2009 III/260, Balona 2022 J/MNRAS/510/5743 (VizieR); Gaia DR3 and DR4 variability classifications"
---

## Evidence
We applied the GALAH test of our earlier follow-ups (#1769), unchanged except for the targets, to the 11 Track A1
stars: each star's GALAH DR4 spectrum against its 30 nearest normal GALAH stars in (Teff, log g, [Fe/H], v sin i) and a
100-star ensemble spanning +-500 K. A line holds at z >= 5 against both, centred on the line; a star is reproduced if
Eu II 6645, Nd III 5852 and a Pr feature hold; "robust" = reproduced under all three continuum definitions. The
"extreme" test compares the Nd III 5852 and Pr excesses with a fixed set of 4 REE-strong catalogued Ap stars in GALAH
(HD 69013 = Renson 19140, Renson 28270, Renson 14110, HD 161459 = Renson 45500; chosen in #1769).

- **BPS CS 22959-0126 is an REE-rich star with an 11.15-min signal.** All 8 REE features hold under two continua and 7 under the third (Eu II 6645 z = 31.1-36.8, Nd III 5852 z = 14.2-17.1).
  Our own photometry of TESS FFI cutouts finds the signal at 129.166-129.180 d^-1 in 7 of 7 usable 200-s sectors
  (S/N 10.1-12.7, amplitude 926-1117 ppm in our aperture; 0 of 70 random frequencies reach S/N 4), strongest pixel within 1 TESS pixel (21 arcsec) of the star,
  no other Gaia DR3 source with G < 16 within 60". We do not localise below one pixel; the author's pixel maps
  (`tess-pixel-centroid-and-85d-wd-binary`) do. The control roAp star HD 69013 is detected in 2 of 3 of its sectors (S/N 5.7-7.3).
- **One catalogued Ap star has stronger Nd III and Pr III lines.** The flagship's excess exceeds HD 69013's in 7 of 8 REE features
  under every continuum (Pr III 6707 only by +0.3 to +0.9 mA, within the combined EW error of 3.5 mA; Pr III 7782 weaker, -13 to -9 mA) and it beats 3 of 4 reference stars in Nd III 5852.
  But Renson 28270 (F5 Sr Eu) is stronger in Nd III 5852 (166-171 vs 140-147 mA; reference range 108-171 mA under C1)
  and in all three Pr features, so it fails the extreme test under all three continua. Its Eu II 6645 excess (201-206 mA)
  is the largest of the five stars compared (references at most 188 mA); TYC 8609-871-1 in Track A1 is stronger still (274-277 mA).
  These are line strengths, not abundances: GALAH DR4 gives the flagship Teff = 6,554 K and the reference stars are 514-1,211 K hotter
  (Renson 28270: 7,068 K). Nd III and Pr III lines weaken in cooler stars, so equal lines in a cooler star mean more Nd and Pr.
  But GALAH DR4 flags these parameters (flag_sp = 8272; 15 of 15 stars compared here carry a nonzero flag) and GALAH DR3 gives the flagship Teff = 7,068 K, so the size of this effect is uncertain.
- **The other Track A1 stars.** Of 10 measurable stars, 6 are robust, 1 partial
  (GALAH 200515003701040: Eu II 6645 z = 4.8 to 6.5) and 3 not reproduced: TYC 503-1614-1 (Eu II 6645 z = 1.0 to 1.2) fails Eu II 6645 in 3 of 3 continua; HD 161707 (Eu II 6645 z = 1.2 to 3.0) fails Eu II 6645 in 3 of 3, Nd III 5852 in 3 of 3 continua; HD 182178 (Eu II 6645 z = 1.9) fails Eu II 6645 in 3 of 3, Nd III 5852 in 2 of 3, every Pr feature in 2 of 3 continua; only TYC 503-1614-1 fails on Eu II 6645 alone.
  This is not evidence that Eu is absent: their Eu II excesses (9-22 mA) are below the 80-100 mA that
  injections recover 90% of the time, and our Eu II 6645 EWs are close to the entry's (mA, ours vs entry: TYC 503-1614-1 45.6 vs 47.2, HD 161707 41.8 vs 32.8, HD 182178 42.6 vs 39.3).
  HD 161707 and TYC 6808-1379-1 sit at Teff = 8,001 K, the upper edge of the GALAH DR4 grid (14,486 spectra share it), so their
  ensembles are not matched in Teff. None is extreme. TYC 5607-741-1 has only 14 matched normal stars (rule minimum 15) and is reported separately: partial, 1 of 3.
- **"Previously uncatalogued" holds for 2 of 11.** 9 of 11 stars already have an REE or CP record: 8 have
  [La, Ce, Nd or Eu/Fe] >= +1.0 with flag 0 in GALAH DR3 (Buder et al. 2021), and HD 161707 is a Gaia DR3 variable classed
  ACV|CP|MCP|ROAM|ROAP|SXARI. None for BPS CS 22959-0126 or GALAH 200515003701040, though GALAH DR3 gives BPS CS 22959-0126
  [Sm/Fe] = +2.17 (flag 0), outside our pre-registered element list.

## Measured
z against the 30-star ensemble under continuum C1; excess = EW minus the ensemble median.

| Star | Robust (continua passed) | Eu II 6645 z | Nd III 5852 z | Pr/Nd III 5844 z | Pr III 6707 z | Pr III 7782 z | Nd III 5852 excess (mA) | GALAH DR3 (flag 0) | Classification |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| BPS CS 22959-0126 | 3 of 3 | 32.6 | 14.3 | 13.9 | 7.2 | 15.6 | 147 | - | - |
| GALAH 200515003701040 | 2 of 3 | 5.2 | 10.5 | 13.5 | 10.3 | 15.7 | 98 | - | - |
| UCAC4 243-181189 | 3 of 3 | 14.0 | 8.3 | 13.9 | 5.3 | 15.3 | 86 | [Ce/Fe] +1.32, [Nd/Fe] +1.75 | - |
| UCAC4 291-051814 | 3 of 3 | 18.2 | 14.5 | 9.4 | 4.8 | 15.5 | 109 | [La/Fe] +1.92, [Ce/Fe] +1.97 | - |
| TYC 9268-1267-1 | 3 of 3 | 13.3 | 5.1 | 8.3 | 3.7 | 9.4 | 76 | [La/Fe] +1.68, [Ce/Fe] +2.42 | Gaia DR4 classifier OvrCv CP (p = 0.975); Gaia DR4 classifier Ovr CP (p = 0.206) |
| TYC 8609-871-1 | 3 of 3 | 53.1 | 6.8 | 10.9 | 5.9 | 16.8 | 66 | [La/Fe] +1.37 | - |
| TYC 6808-1379-1 | 3 of 3 | 12.5 | 12.1 | 5.7 | 1.4 | 4.8 | 109 | [Ce/Fe] +1.12, [Eu/Fe] +2.20 | - |
| TYC 503-1614-1 | 0 of 3 | 1.0 | 7.3 | 6.9 | 3.2 | 12.9 | 45 | [La/Fe] +1.39, [Eu/Fe] +1.48 | - |
| TYC 5607-741-1 | 1 of 3 | 9.0 | 5.5 | 12.2 | 1.9 | 9.0 | 50 | [Eu/Fe] +2.13 | - |
| HD 161707 | 0 of 3 | 1.2 | 2.3 | 3.0 | 1.2 | 5.8 | 47 | - | Gaia DR3 classifier ACV|CP|MCP|ROAM|ROAP|SXARI; Gaia DR4 classifier Ovr CP (p = 0.992) |
| HD 182178 | 0 of 3 | 1.9 | 5.2 | 2.7 | 0.8 | 3.8 | 34 | [La/Fe] +1.29, [Nd/Fe] +1.38, [Eu/Fe] +1.39 | - |
| Renson 19140 (A2 Sr Eu) | 3 of 3 | 7.2 | 14.3 | 13.8 | 5.9 | 13.9 | 108 | - | catalogued Ap (Renson) |
| Renson 28270 (F5 Sr Eu) | 3 of 3 | 19.7 | 25.6 | 17.7 | 11.7 | 22.7 | 171 | - | catalogued Ap (Renson) |
| Renson 14110 (A2 Sr Eu Cr) | 3 of 3 | 33.2 | 9.8 | 19.2 | 7.6 | 17.2 | 109 | - | catalogued Ap (Renson) |
| Renson 45500 (A2 Eu Sr Cr) | 2 of 3 | 6.0 | 10.7 | 13.7 | 4.2 | 10.3 | 114 | - | catalogued Ap (Renson) |

TESS (own photometry, 3 x 3 pixel aperture; S102 has no usable flux in the cutout):

| Sector | Peak (d^-1) | Amplitude (ppm, diluted) | S/N | Strongest pixel offset (px) |
|---:|---:|---:|---:|---:|
| 66 | 129.176 | 1021 | 10.9 | 0 |
| 67 | 129.168 | 1117 | 11.4 | 0 |
| 93 | 129.180 | 1111 | 11.0 | 1 |
| 94 | 129.178 | 926 | 10.9 | 0 |
| 101 | 129.180 | 1038 | 10.7 | 1 |
| 103 | 129.166 | 960 | 10.1 | 0 |
| 104 | 129.178 | 1111 | 12.7 | 1 |

## Inferred
BPS CS 22959-0126 is an REE-rich chemically peculiar star with an 11.15-min signal within one TESS pixel of it: the
combination expected of a cool roAp star, as the entry says. The entry ranks it ahead of HD 69013 ("Strongest
rare-earth spectrum in the 104-star GALAH DR4 sample"), and our line-by-line comparison agrees for 7 of 8 features (one within
errors); Renson 28270 is not listed in the entry's results.json (HD 69013 is), so it may lie outside that 104-star sample. But a catalogued F-type Sr-Eu star in the same survey has stronger Nd III and Pr III lines, so these line
strengths do not support the Przybylski-analog label. Abundances, which allow for its lower Teff, could still set it
apart. Most Track A1 stars are REE-rich chemically peculiar stars, but 9 of 11 were already recorded as such.

## Prior work
The stars and the pulsation were reported by @woshuajolk (`bps-cs-22959-0126-and-ree-ap-r2-survey`). The author's follow-ups `tess-pixel-centroid-and-85d-wd-binary`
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
per star except UCAC4 291-051814, whose 2 other spectra give z >= 7.5 in every REE line it passes.
Gaia DR3 RV variability (p < 0.01) flags TYC 503-1614-1. GALAH DR3 lists enhanced [Eu/Fe] for TYC 503-1614-1 and HD 182178 (table above) although we find no
Eu II 6645 excess in their DR4 spectra; we did not investigate why. The TESS data are the FFIs the entry used
(independent code, not independent data).

## Method notes and deviations
Pre-registered (commit 8a930c11) before any target spectrum was read: the A3 rules of #1769 with only the targets
changed. Amendments: B1 (827cb2f5) reports a target with fewer than 15 matched normal stars separately; B2 (cb96378b)
set the TESS method after only the sector list had been read; B3 (c84c6180) excluded S102, whose cutout holds no usable
flux, before any light curve was computed; B4 corrects the pre-registration's description of the line rule (no rule or
code change). The stage-1 gate passed: HD 69013 reproduced under all three continua, 0 of 495 null stars. The method
is not blind (we designed it in #1769), but no target result was seen before it was frozen. RULES_B.json is attached
with the repository owner's name replaced, so its sha256 differs from the pre-registration commit message.
Commit hashes quoted inside files of the code history (prereg.md, make_page_b.py) are those of our private working
branch; the hashes on this page are the public ones.

## Reproduce
`python3 findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest/verify.py findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/code/independent-galah-tess-retest findings/followups/bps-cs-22959-0126-and-ree-ap-r2-survey/independent-galah-tess-retest.md`
(standard library, offline). Code and history: https://github.com/lbillings-pixel/skydex/tree/d32c2c8695230d507a724733a63b6921f0eb10a3/analysis/bps-cs-22959-0126-track-a1-retest
