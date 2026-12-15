---
parent: galah-dr4-four-przybylski-star-analogs
id: independent-galah-retest
title: "Independent re-test: REE excess reproduced, at the level of REE-strong catalogued Ap stars in GALAH"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "Own-code GALAH DR4 re-measurement under three continuum choices: REE line excess robust in 3 of 4 (TYC 8894-243-1 in 2 of 3); 0 of 495 null stars pass; none stronger than 4 REE-strong catalogued Ap stars incl. roAp HD 69013. Analog label not supported."
evidence:
  - label: "Excess reproduced"
    value: "robust in 3 of 4; TYC 8894-243-1 partial (2 of 3); 0 of 4 claimed twins show any REE line under any continuum"
  - label: "Not distinctive"
    value: "Nd III 5852 excess 92-120 mA vs 108-171 mA in the 4 REE-strong Ap stars; none exceeds every reference star in Nd III 5852 and a Pr feature under any continuum"
  - label: "Weaker than claimed"
    value: "O I 7772-7775 z = -6.3 to -2.6 (entry: -29.1 to -14.1 sigma); TYC 5417-664-1 Ba II 6497 z = -3.9 to -3.4 and Ba II 5854 z = -2.1 (entry: median Ba II -12.5 sigma); Pr III 6707 holds in 2 of 4"
  - label: "Controls"
    value: "0 of 495 null stars and 0 of 25 Am stars pass under any of the three continua; HD 69013 (roAp) passes under all three"
plot:
  mode: timeseries
  x_label: "Nd III 5852 excess over matched normal stars (mA), continuum C1"
  y_label: "Pr III 7782 excess (mA)"
  series:
  - label: "Claimed analogs in this entry"
    style: points
    color: "#dc2626"
    points:
    - [91.7, 136.7]
    - [102.3, 136.1]
    - [99.0, 162.9]
    - [120.1, 109.2]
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

- **The rare-earth excess is real** in most of these stars: robust in 3 of 4, TYC 8894-243-1 partial (2 of 3). 0 of 4 claimed twins show any REE line under any continuum.
- **It is not unusual for an Ap star in GALAH.** The comparison set is the 4 of 25 measured catalogued Ap stars (Sr/Cr/Eu types) that pass the same rule under C1:
HD 69013 (Renson 19140; the only star of the Ghazaryan et al. 2019 roAp list found in GALAH; two members without a Renson position not checked), Renson 28270, Renson 14110 and
HD 161459 (Renson 45500, V834 Ara; roAp, Martinez, Kurtz & Kauffmann 1991). HD 101065 is not in GALAH. Renson 18970 (B9 Eu Sr Si) also passes under another continuum but is not in the fixed reference set. The 4 reference stars' Nd III 5852 excess is 108-171 mA; these stars have
  92-120 mA, and none exceeds every reference star in Nd III 5852 and a Pr feature under any continuum.
- **Weakest case.** TYC 8894-243-1 Eu II 6645 z = 5.2, 5.5 and 4.2 under the three continua: it passes under two.
- **Other REE lines.** In REE lines our extreme test does not use (Nd III 5677, Nd III 5802, Ce II 4774, Eu II 6645) none of these stars exceeds every reference star under any continuum.
- **Weaker than the entry says.** Against ensembles of normal stars (star-to-star scatter included, not only pixel
  noise): O I 7772-7775 z = -6.3 to -2.6 (entry: -29.1 to -14.1 sigma); TYC 5417-664-1 Ba II 6497 z = -3.9 to -3.4 and Ba II 5854 z = -2.1 (entry: median Ba II -12.5 sigma); Pr III 6707 holds in 2 of 4.

## Measured
z against the 30-star ensemble, continuum C1; excess = EW minus the ensemble median. In brackets: the entry's values
(for Ba, its median over Ba II lines).

| Star | Robust (continua passed) | Eu II 6645 z | Nd III 5852 z | Pr/Nd III 5844 z | Pr III 6707 z | Pr III 7782 z | Nd III 5852 excess (mA) | Eu II minus claimed twin (mA) | Ba II 6497 z | O I z |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TYC 8197-278-1 | 3 of 3 | 12.4 | 11.6 | 8.5 | 4.2 (10.5) | 12.0 | 92 | 118 (104) | -0.7 (0.0) | -4.3 (-18.4) |
| UCAC4 331-074622 | 3 of 3 | 19.5 | 11.3 | 9.2 | 6.8 (10.1) | 13.8 | 102 | 140 (140) | 0.6 (5.5) | -3.5 (-14.1) |
| TYC 8894-243-1 | 2 of 3 | 5.2 | 12.5 | 9.2 | 8.8 (17.0) | 14.4 | 99 | 72 (71) | 0.4 (2.0) | -2.6 (-29.1) |
| TYC 5417-664-1 | 3 of 3 | 9.6 | 10.2 | 6.3 | 3.8 (6.5) | 8.6 | 120 | 114 (89) | -3.9 (-12.5) | -6.3 (-22.1) |
| Renson 19140 (A2 Sr Eu) | 3 of 3 | 7.2 | 14.3 | 13.8 | 5.9 | 13.9 | 108 | - | -4.2 | -3.7 |
| Renson 28270 (F5 Sr Eu) | 3 of 3 | 19.7 | 25.6 | 17.7 | 11.7 | 22.7 | 171 | - | -2.9 | -4.0 |
| Renson 14110 (A2 Sr Eu Cr) | 3 of 3 | 33.2 | 9.8 | 19.2 | 7.6 | 17.2 | 109 | - | -2.0 | -3.9 |
| Renson 45500 (A2 Eu Sr Cr) | 2 of 3 | 6.0 | 10.7 | 13.7 | 4.2 | 10.3 | 114 | - | -3.6 | -3.4 |

## Inferred
These are REE-rich chemically peculiar (Ap-type) stars. On GALAH spectra their Nd III, Pr III and Eu II lines are as
strong as those of the REE-strong catalogued Ap stars observed by the same survey, and none meets our pre-registered
"extreme" test, so these spectra do not support calling any of them a Przybylski's Star analog. Whether any is extreme needs abundances from higher-resolution spectra.
The same analysis covers the stars of `galah-dr4-seven-przybylski-star-analogs` (companion follow-up).

## Prior work
The stars were reported by @SinatrasC (`galah-dr4-four-przybylski-star-analogs`) and @rpinho (`galah-dr4-seven-przybylski-star-analogs`). GALAH DR3 (Buder et al. 2021) already
lists strongly enhanced La and Eu, Nd or Sm abundances for all eleven stars (`galah-dr4-four-przybylski-star-analogs` itself quotes DR3 [Lan/Fe]),
with no chemically-peculiar classification; none is in an Ap, CP or roAp catalogue we checked. The Zenodo record of `galah-dr4-seven-przybylski-star-analogs` (@rpinho, 10.5281/zenodo.25245136) says its pipeline recovered the four
stars of `galah-dr4-four-przybylski-star-analogs` as positive controls (no per-star numbers) and keeps the analog label; we found no other re-test of
either entry. @WoshuaJolk's audits of two other claimed analogs (TYC 9263-765-1, UCAC4 300-080651) reached a similar
conclusion for those stars ("ordinary cool roAp" and "ordinary Ap (CrEu)", not Przybylski analogs);
`bps-cs-22959-0126-and-ree-ap-r2-survey` ranked GALAH DR4 REE line strength against HD 69013 and V834 Ara.

## Left out and not checked
Abundances, magnetic fields, TESS photometry, BPS CS 22959-0126, tellurics near Pr III 7782. One GALAH visit per star, so no second-epoch test. Gaia DR3 RUWE 0.91-1.23 (the entries quote Gaia DR4); no Gaia DR3 RV chi-square p < 0.01 (lowest 0.0105, TYC 8894-243-1).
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
