---
parent: galah-dr4-seven-przybylski-star-analogs
id: independent-galah-retest
title: "Independent re-test: REE excess reproduced in five of seven, at the level of REE-strong catalogued Ap stars"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "GALAH DR4, three continua: REE excess robust in 5 of 7, 1 partial; UCAC4 566-009455 fails only on Nd III 5852 (off-centre; z 4.9 under C1). Vs 4 REE-strong catalogued Ap stars incl. roAp HD 69013, HD 314622 exceeds them in two Pr III lines but not in Nd III 5852; none is extreme."
evidence:
  - label: "Excess reproduced"
    value: "robust in 5 of 7; TYC 8242-3256-1 partial (1 of 3); not reproduced under our rule: UCAC4 566-009455 fails narrowly (Eu II 6645, Pr/Nd III 5844, Pr III 6707 excess present; Nd III 5852 excess off-centre by 0.154-0.166 A, z = 4.9-6.0); 0 of 7 claimed twins show any REE line under any continuum"
  - label: "Not distinctive"
    value: "Nd III 5852 excess 57-148 mA vs 108-171 mA in the 4 REE-strong Ap stars; none exceeds every reference star in Nd III 5852 and a Pr feature under any continuum"
  - label: "Weaker than claimed"
    value: "O I 7772-7775 z = -6.1 to -1.3 (entry: -46.1 to -4.2 sigma); Ba II 6497 z = -4.8 to 0.2 (entry: -29.4 to 9.2 sigma, 7 stars); Pr III 6707 holds in 2 of 7"
  - label: "Controls"
    value: "0 of 495 null stars and 0 of 25 Am stars pass under any of the three continua; HD 69013 (roAp) passes under all three"
plot:
  mode: timeseries
  x_label: "Nd III 5852 excess over matched normal stars (mA), continuum C1"
  y_label: "Pr III 7782 excess (mA)"
  series:
  - label: "Claimed analogs in this entry (6 of 7; UCAC4 566-009455 has no Pr III 7782 coverage)"
    style: points
    color: "#dc2626"
    points:
    - [147.9, 126.3]
    - [121.5, 201.0]
    - [81.0, 115.9]
    - [75.5, 83.2]
    - [57.3, 66.2]
    - [66.7, 95.1]
  - label: "REE-strong catalogued Ap stars in GALAH (incl. roAp HD 69013)"
    style: points
    color: "#2563eb"
    points:
    - [107.6, 142.0]
    - [171.4, 185.2]
    - [108.8, 164.2]
    - [114.4, 139.1]
reproduce:
  command: "python3 findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/verify.py findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest findings/followups/galah-dr4-four-przybylski-star-analogs/independent-galah-retest.md findings/followups/galah-dr4-seven-przybylski-star-analogs/independent-galah-retest.md"
  files:
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/verify.py"
      label: "Standard-library verifier: recomputes every number on both pages from the tables and checks it against them (< 1 s)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/a3_C1_p90.json"
      label: "Per-star line EWs with every ensemble member's EW, continuum C1 (90th percentile); controls and injection rows"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/a3_C2_p80.json"
      label: "The same under continuum C2 (80th percentile)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/a3_C3_lin.json"
      label: "The same under continuum C3 (straight line through per-1-A 90th percentiles)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/a3_summary.json"
      label: "Stage-1 gate, binarity data, both entries' own values (read from their catalog.csv)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/measure.py"
      label: "Line measurement from GALAH DR4 spectra (all continua, stages 1 and 2)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/build_sets.py"
      label: "Control, ensemble and target selection (GALAH DR4 catalogue, Renson & Manfroid 2009)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/gate_a3.py"
      label: "Pre-registered stage-1 gate across the three continua"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/make_tables_a3.py"
      label: "Builds the tables from the measurement outputs"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/make_followups.py"
      label: "Writes both pages from the tables"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/RULES_A3.json"
      label: "Pre-registered rules (A3); copy with the repository owner's name replaced"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/prereg.md"
      label: "Pre-registration with amendments A1-A3 and the stage-1 control log; copy with the owner's name replaced"
  data_inputs: "GALAH DR4 analysis_products_single spectra and allspec catalogue (Data Central); Renson & Manfroid 2009 (VizieR III/260); Ghazaryan et al. 2019 roAp list (J/MNRAS/487/5922); Gaia DR3 (ESA TAP)"
---

## Evidence
We re-measured each star from its GALAH DR4 spectrum with our own code (own line windows and equivalent widths),
against its 30 nearest normal GALAH stars in (Teff, log g, [Fe/H], v sin i) and a 100-star ensemble spanning +-500 K.
A line holds at z >= 5 against both ensembles with the excess centred on the line (0.15 A). A star is reproduced if
Eu II 6645, Nd III 5852 and a Pr feature hold. Because z depends on how the continuum is set, every star was measured
under three continuum definitions fixed before measurement; "robust" means reproduced under all three.

- **The rare-earth excess is real** in most of these stars: robust in 5 of 7, TYC 8242-3256-1 partial (1 of 3). 0 of 7 claimed twins show any REE line under any continuum.
- **It is not unusual for an Ap star in GALAH.** The comparison set is the 4 of 25 measured catalogued Ap stars (Sr/Cr/Eu types) that pass the same rule under C1:
HD 69013 (Renson 19140; the only star of the Ghazaryan et al. 2019 roAp list found in GALAH; two members without a Renson position not checked), Renson 28270, Renson 14110 and
HD 161459 (Renson 45500, V834 Ara; roAp, Martinez, Kurtz & Kauffmann 1991). HD 101065 is not in GALAH. Renson 18970 (B9 Eu Sr Si) also passes under another continuum but is not in the fixed reference set. The 4 reference stars' Nd III 5852 excess is 108-171 mA; these stars have
  57-148 mA, and none exceeds every reference star in Nd III 5852 and a Pr feature under any continuum.
- **UCAC4 566-009455 fails our rule narrowly.** Eu II 6645, Pr/Nd III 5844 and Pr III 6707 hold under all three continua, but its
  Nd III 5852 excess is centred -0.166 to -0.154 A from the line (tolerance 0.15 A), and its z is 4.9 under C1; its Pr III 7782 and O I lines fall in a detector gap. It shows an REE excess in
  some lines but does not pass the pre-registered test. Conversely, UCAC4 251-052277 passes with excess centroids up to +0.145 A from the lines, as close to the limit.
- **Closest to the reference.** HD 314622 exceeds every reference star in Pr III 7782 (by 16-22 mA) and Pr III 6707 (by 11-22 mA) under all three continua; in Nd III 5852 it exceeds 2-3 of the 4, depending on the continuum (Renson 28270 is stronger), so it does not meet our pre-registered
  "extreme" test, which needs Nd III 5852 and a Pr line.
- **Other REE lines.** In REE lines our extreme test does not use, stars that exceed every reference star: in Nd III 5802: TYC 5146-1522-1 (by 11-26 mA under all three continua), HD 314622 (by 4-7 mA under all three continua); in Eu II 6645: TYC 5146-1522-1 (under 1 of 3 continua); none in Nd III 5677, Ce II 4774. The extreme test uses Nd III 5852 and the Pr lines only, as pre-registered; margins of a few mA depend on the
  measurement method (an independent reviewer's re-measurement put HD 314622 below Renson 28270 in Nd III 5802).
- **Weaker than the entry says.** Against ensembles of normal stars (star-to-star scatter included, not only pixel
  noise): O I 7772-7775 z = -6.1 to -1.3 (entry: -46.1 to -4.2 sigma); Ba II 6497 z = -4.8 to 0.2 (entry: -29.4 to 9.2 sigma, 7 stars); Pr III 6707 holds in 2 of 7.
- **Binarity.** TYC 5146-1522-1, TYC 8242-3256-1, UCAC4 205-070015 (3 of 7) have Gaia DR3 RV chi-square p < 0.01; RV variability in Ap stars can also come from spots.

## Measured
z against the 30-star ensemble, continuum C1; excess = EW minus the ensemble median. In brackets: the entry's values
(for Ba, its Ba II 6496).

| Star | Robust (continua passed) | Eu II 6645 z | Nd III 5852 z | Pr/Nd III 5844 z | Pr III 6707 z | Pr III 7782 z | Nd III 5852 excess (mA) | Eu II minus claimed twin (mA) | Ba II 6497 z | O I z |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TYC 5146-1522-1 | 3 of 3 | 18.3 | 16.3 | 11.4 | 3.5 (11.1) | 9.9 | 148 | 208 (162) | -4.6 (-22.3) | -2.5 (-39.8) |
| HD 314622 | 3 of 3 | 10.5 | 14.9 | 16.5 | 11.1 (15.0) | 20.9 | 122 | 110 (103) | -4.8 (-29.4) | -3.2 (-46.1) |
| UCAC4 566-009455 | 0 of 3 | 7.6 | 4.9 | 7.0 | 5.8 (10.3) | - | 62 | 110 (83) | -0.5 (1.0) | - (-) |
| UCAC4 251-052277 | 3 of 3 | 5.7 | 7.4 | 7.2 | 4.6 (5.9) | 9.5 | 81 | 88 (87) | -1.1 (-6.1) | -5.0 (-20.8) |
| TYC 8242-3256-1 | 1 of 3 | 6.8 | 6.6 | 4.4 | 2.6 (5.0) | 3.7 | 76 | 117 (74) | -2.4 (-12.5) | -1.3 (-28.2) |
| UCAC4 205-070015 | 3 of 3 | 15.0 | 7.7 | 5.8 | 2.9 (2.6) | 7.7 | 57 | 100 (92) | 0.2 (4.3) | -6.1 (-27.1) |
| UCAC4 270-191388 | 3 of 3 | 8.6 | 8.4 | 3.2 | 2.9 (1.9) | 11.2 | 67 | 81 (75) | 0.0 (9.2) | -3.5 (-4.2) |
| Renson 19140 (A2 Sr Eu) | 3 of 3 | 7.2 | 14.3 | 13.8 | 5.9 | 13.9 | 108 | - | -4.2 | -3.7 |
| Renson 28270 (F5 Sr Eu) | 3 of 3 | 19.7 | 25.6 | 17.7 | 11.7 | 22.7 | 171 | - | -2.9 | -4.0 |
| Renson 14110 (A2 Sr Eu Cr) | 3 of 3 | 33.2 | 9.8 | 19.2 | 7.6 | 17.2 | 109 | - | -2.0 | -3.9 |
| Renson 45500 (A2 Eu Sr Cr) | 2 of 3 | 6.0 | 10.7 | 13.7 | 4.2 | 10.3 | 114 | - | -3.6 | -3.4 |

## Inferred
These are REE-rich chemically peculiar (Ap-type) stars. On GALAH spectra their Nd III, Pr III and Eu II lines are as
strong as those of the REE-strong catalogued Ap stars observed by the same survey, and none meets our pre-registered
"extreme" test, so these spectra do not support calling any of them a Przybylski's Star analog. Whether any is extreme needs abundances from higher-resolution spectra.
The same analysis covers the stars of `galah-dr4-four-przybylski-star-analogs` (companion follow-up).

## Prior work
The stars were reported by @SinatrasC (`galah-dr4-four-przybylski-star-analogs`) and @rpinho (`galah-dr4-seven-przybylski-star-analogs`). GALAH DR3 (Buder et al. 2021) already
lists strongly enhanced La and Eu, Nd or Sm abundances for all eleven stars (`galah-dr4-four-przybylski-star-analogs` itself quotes DR3 [Lan/Fe]),
with no chemically-peculiar classification; none is in an Ap, CP or roAp catalogue we checked. The Zenodo record of `galah-dr4-seven-przybylski-star-analogs` (@rpinho, 10.5281/zenodo.25245136) says its pipeline recovered the four
stars of `galah-dr4-four-przybylski-star-analogs` as positive controls (no per-star numbers) and keeps the analog label; we found no other re-test of
either entry. @WoshuaJolk's audits of two other claimed analogs (TYC 9263-765-1, UCAC4 300-080651) reached a similar
conclusion for those stars ("ordinary cool roAp" and "ordinary Ap (CrEu)", not Przybylski analogs);
`bps-cs-22959-0126-and-ree-ap-r2-survey` ranked GALAH DR4 REE line strength against HD 69013 and V834 Ara.

## Left out and not checked
Abundances, magnetic fields, TESS photometry, BPS CS 22959-0126, tellurics near Pr III 7782. One GALAH visit per star, so no second-epoch test. Gaia DR3 RUWE 0.74-1.15 (the entries quote Gaia DR4); TYC 5146-1522-1, TYC 8242-3256-1, UCAC4 205-070015 (3 of 7) have Gaia DR3 RV chi-square p < 0.01.
TYC 5417-664-1 and HD 314622 have the same claimed twin (GALAH 190211004301249) (counted once per target).
Only 34 of 65 catalogued Ap stars in GALAH at 6,000-9,000 K have enough matched normal stars to be measured; we used the 25 with the highest S/N.

## Method notes and deviations
Pre-registered (commit f2097637). Our first control rules failed before any target was measured; amendment A2 (commit
3c6e9476) changed the line rule, the positive control and the classification after we saw the controls. Amendment A3
(commit 3e524ae7) added the seven stars of `galah-dr4-seven-przybylski-star-analogs` and the three-continuum rule after we had seen our results for the
four stars of `galah-dr4-four-przybylski-star-analogs` and three reviewers' re-measurements, but before any spectrum of the seven was downloaded.
A3 is therefore not blind with respect to the method. Controls under A3: 0 of 495 null stars and 0 of 25 Am stars pass under any of the three continua; HD 69013 (roAp) passes under all three; the second
roAp control used by `galah-dr4-seven-przybylski-star-analogs` (roAp, Holdsworth et al. 2014), TIC 167695608 passes under 1 of 3 (its Eu II 6645 excess is near our detection limit), so a
"partial" verdict is not evidence against an REE excess. Injected lines are recovered at 92-96% of their strength; EW90 = 80-100 mA (90% detection) depending on
line and continuum. Under our first (raw-EW) classification TYC 5417-664-1 was borderline (see prereg.md and the
history). RULES_A3.json and prereg.md are attached with the repository owner's name replaced, so the sha256 in the
pre-registration commit messages does not match the copies.

## Reproduce
`python3 findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/verify.py findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest findings/followups/galah-dr4-four-przybylski-star-analogs/independent-galah-retest.md findings/followups/galah-dr4-seven-przybylski-star-analogs/independent-galah-retest.md`
(standard library, offline). Code and history: https://github.com/lbillings-pixel/skydex/tree/1f16e15d62421d2776c4c76157b6f15e5bb3607d/analysis/galah-przybylski-analogs-retest
