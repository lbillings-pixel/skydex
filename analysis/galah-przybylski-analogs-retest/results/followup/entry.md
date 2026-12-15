---
parent: galah-dr4-four-przybylski-star-analogs
id: independent-galah-retest
title: "Independent re-test: REE excess reproduced in all four, at the level of REE-strong catalogued Ap stars in GALAH"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "Re-measured GALAH DR4 spectra show the Eu II, Nd III and Pr III excess in all four (0 of 495 null stars), no stronger than 4 REE-strong catalogued Ap stars incl. roAp HD 69013. The mA excess is robust; with other continua only 2-3 of 4 pass our z >= 5 rule."
evidence:
  - label: "Line excess reproduced"
    value: "4 of 4 stars: Eu II 6645 z = 5.2-19.5, Nd III 5852 z = 10.2-12.5, Pr III 7782 z = 8.6-14.4 vs 30-star matched ensembles, centred within 0.09 A of each single line. Weakest: TYC 8894-243-1 Eu II (z = 5.2, excess 63 mA, below EW90); z is continuum-dependent at the margin, the mA excess is not"
  - label: "Not distinctive"
    value: "Nd III 5852 excess 92-120 mA vs 108-171 mA in the 4 of 25 measured catalogued Ap stars that show REE excess (incl. roAp HD 69013); none of the four exceeds the strongest. Under our first (raw-EW) rule TYC 5417-664-1 is borderline"
  - label: "Weaker than claimed"
    value: "O I 7772-7775 depletion z = -6.3 to -2.6 (entry: -29.1 to -14.1 sigma); TYC 5417-664-1 Ba II z = -2.1 (entry -12.5 sigma); Pr III 6707 holds in 2 of 4"
  - label: "Controls"
    value: "0 of 495 null stars and 0 of 25 Am stars pass; injection EW90 = 100 mA; two pre-registered control rules failed and were amended before any target was measured"
plot:
  mode: timeseries
  x_label: "Nd III 5852 excess over matched normal stars (mA)"
  y_label: "Pr III 7782 excess (mA)"
  series:
  - label: "Four claimed analogs"
    style: points
    color: "#dc2626"
    points:
    - [91.7, 136.7]
    - [102.3, 136.1]
    - [99.0, 162.9]
    - [120.1, 109.2]
  - label: "Catalogued Ap stars with REE excess (incl. roAp HD 69013)"
    style: points
    color: "#2563eb"
    points:
    - [107.6, 142.0]
    - [171.4, 185.2]
    - [108.8, 164.2]
    - [114.4, 139.1]
reproduce:
  command: "python3 findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/verify.py findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest findings/followups/galah-dr4-four-przybylski-star-analogs/independent-galah-retest.md"
  files:
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/verify.py"
      label: "Standard-library verifier: recomputes every number on this page from the two tables and checks it against the page (< 1 s)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/retest_table.json"
      label: "Per-star line equivalent widths with every ensemble member's value (targets, reference Ap stars), the entry's own values, v1 classification"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/controls_summary.json"
      label: "Controls: 25 Ap and 25 Am stars, 495 null stars, injection-recovery rows, the failed v1 control verdict"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/measure.py"
      label: "Line measurement from GALAH DR4 spectra (stage 1 controls, stage 2 targets)"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/build_sets.py"
      label: "Control, ensemble and target selection from the GALAH DR4 catalogue and Renson & Manfroid 2009"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/make_tables.py"
      label: "Builds the two tables from the measurement outputs"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/make_followup.py"
      label: "Writes this page from the two tables"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/RULES.json"
      label: "Pre-registered rules (commit 8100d2e1); copy with the repository owner's name replaced"
    - path: "findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/prereg.md"
      label: "Pre-registration with amendments A1, A2 and the stage-1 control log; copy with the owner's name replaced"
  data_inputs: "GALAH DR4 analysis_products_single spectra and allspec catalogue (Data Central); Renson & Manfroid 2009 (VizieR III/260); Ghazaryan et al. 2019 roAp list (J/MNRAS/487/5922); Gaia DR3 (ESA TAP)"
---

## Evidence
We re-measured the four stars from their GALAH DR4 spectra with our own code: our own line windows, local continuum and
equivalent widths, each star compared with its 30 nearest normal GALAH stars in (Teff, log g, [Fe/H], v sin i) and a
100-star ensemble spanning +-500 K. A line counts only at z >= 5 against both ensembles and with the excess centred on
the line. Claim type: independent reproduction of the line excess; the "Przybylski analog" label is not supported by
these spectra.

- **The rare-earth excess is real.** In all four, Eu II 6645, Nd III 5852 and Pr III 7782 hold. The entry's matched
  twins show none of it. Our Eu II excess over each claimed twin differs from the entry's by +14, +0, +1, +25 mA (table
  order). The weakest case is Eu II in TYC 8894-243-1: z = 5.2, just above our threshold, with an
  excess (63 mA) below the 100 mA our injection test detects 90% of the time;
  all three independent reviewers' re-measurements (other continuum choices) put it below z = 5.
- **z depends on the continuum choice; the excess does not.** Three reviewers re-measured the same spectra with their
  own code (scripts not attached). Their line excesses (mA) agree closely with ours and "not distinctive" holds in all
  of them, but their z values are lower: TYC 8894-243-1 fails z >= 5 in Eu II in every re-measurement, and in one of
  them TYC 5417-664-1 has no Pr feature at z >= 5. So with other continua not 4 but 2-3 of the 4 stars pass our
  pre-registered z >= 5 star rule. The excess is robust; the z >= 5 call is not for the two weakest stars.
- **REE-strong catalogued Ap stars in GALAH match it.** Of the 25 catalogued Ap (Sr/Cr/Eu) stars we measured (the
  highest-S/N 25 of 34 measurable), 4 show the same pattern, among them HD 69013, the only star of the
  Ghazaryan et al. 2019 roAp list that GALAH observed, and HD 161459 (V834 Ara), for which a Skydex entry reports a
  roAp frequency. Their Nd III 5852 excess spans 108-171 mA; the four
  stars have 92-120 mA. None of the four exceeds the strongest of them in Nd III and a Pr III line.
  HD 101065 itself is not in GALAH, so there is no direct comparison with it here.
- **Borderline under our first rule.** Our pre-registered classification compared raw EWs with every catalogued Ap
  star within 700 K. TYC 5417-664-1's raw Nd III 5852 EW (145 mA) and Pr III 6707 EW (85 mA) exceed every catalogued Ap star within 700 K (141 and 75 mA), but its stronger Pr feature, the 5844 blend, does not (182 vs 230 mA). The rule's wording ("the strongest" Pr feature) makes it not extreme; our implementation
  note ("either" Pr feature) makes it extreme. The other three are not extreme under either reading.
- **Some of the entry's significances are inflated.** Against ensembles of normal stars (which include star-to-star
  scatter, not only pixel noise) the O I 7772-7775 deficit is z = -6.3 to -2.6, not -29 to -14
  sigma; TYC 5417-664-1 shows no Ba II deficit (z = -2.1; entry
  -12.5 sigma); Pr III 6707 holds in 2 of 4 (TYC 8197-278-1 z = 4.2 vs entry 10.5 sigma; TYC 5417-664-1 z = 3.8 vs entry 6.5 sigma).

## Measured
z against the 30-star ensemble; excess = EW minus the ensemble median. In brackets: the entry's values.

| Star | Eu II 6645 z | Nd III 5852 z | Pr III 7782 z | Pr/Nd III 5844 z | Pr III 6707 z | Nd III 5852 excess (mA) | Pr III 7782 excess (mA) | Eu II minus claimed twin (mA) | O I z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TYC 8197-278-1 | 12.4 | 11.6 | 12.0 | 8.5 | 4.2 (10.5) | 92 | 137 | 118 (104) | -4.3 (-18.4) |
| UCAC4 331-074622 | 19.5 | 11.3 | 13.8 | 9.2 | 6.8 (10.1) | 102 | 136 | 140 (140) | -3.5 (-14.1) |
| TYC 8894-243-1 | 5.2 | 12.5 | 14.4 | 9.2 | 8.8 (17.0) | 99 | 163 | 72 (71) | -2.6 (-29.1) |
| TYC 5417-664-1 | 9.6 | 10.2 | 8.6 | 6.3 | 3.8 (6.5) | 120 | 109 | 114 (89) | -6.3 (-22.1) |
| Renson 19140 (A2 Sr Eu) = HD 69013, roAp | 7.2 | 14.3 | 13.9 | 13.8 | 5.9 | 108 | 142 | - | - |
| Renson 28270 (F5 Sr Eu) | 19.7 | 25.6 | 22.7 | 17.7 | 11.7 | 171 | 185 | - | - |
| Renson 14110 (A2 Sr Eu Cr) | 33.2 | 9.8 | 17.2 | 19.2 | 7.6 | 109 | 164 | - | - |
| Renson 45500 (A2 Eu Sr Cr) = HD 161459 (V834 Ara) | 6.0 | 10.7 | 10.3 | 13.7 | 4.2 | 114 | 139 | - | - |

Controls: 0 of 495 normal stars drawn from the control ensembles pass the rule; 0 of 25 Am stars do.
Injected lines are recovered at 93-95% of their strength; an injected line is detected
(z >= 5 twice) in 90% of spectra at 100 mA (Eu II 6645) and 100 mA (Nd III 5852).

## Inferred
The four stars are REE-rich chemically peculiar (Ap-type) stars. On GALAH spectra their Nd III, Pr III and Eu II lines
are as strong as those of the REE-strong catalogued Ap stars observed by the same survey (one a catalogued roAp star,
  HD 69013; another, HD 161459, with a roAp frequency reported on Skydex), so
these spectra do not single them out as Przybylski's Star analogs. Whether any is extreme needs abundances from
higher-resolution spectra, as the entry also says.

## Prior work
GALAH DR3 (Buder et al. 2021) already lists strongly enhanced La and Eu or Nd abundances for all four, without a
classification. On Skydex, @WoshuaJolk's audits of two other claimed analogs (TYC 9263-765-1, UCAC4 300-080651)
reached a similar conclusion for those stars ("ordinary cool roAp" and "ordinary Ap (CrEu)", not Przybylski analogs); `bps-cs-22959-0126-and-ree-ap-r2-survey` ranked GALAH DR4
REE line strength against HD 69013 and V834 Ara. `galah-dr4-seven-przybylski-star-analogs` (@rpinho, PR #1749, merged
2026-12-15) claims seven more analogs with the same twin method, including four peers the parent held out, and uses
HD 69013 as a positive control; its Zenodo record (25245136) says its pipeline also recovered these four. Our
comparison with catalogued Ap stars applies to its candidates too, but we did not measure them. We know of no earlier
re-measurement of these four.

## Left out and not checked
- Abundances, magnetic fields, TESS photometry (the entry's rotation periods are not re-tested), the entry's held-out
  peers, BPS CS 22959-0126 (a GALAH analog claimed elsewhere), and telluric lines near Pr III 7782.
- Repeat visits: each star has one GALAH spectrum, so we could not check the lines at a second epoch. No binarity flag
  (single-peaked GALAH CCF; Gaia DR3 RUWE 0.91-1.23; lowest Gaia RV chi-square p = 0.0105,
  TYC 8894-243-1).
- Only 34 of 65 catalogued Ap stars in GALAH at 6,000-9,000 K could be measured; of the other 31,
  all have fewer than 15 matched normal stars; 28 of them sit at GALAH's 8,001 K Teff cap (15) or have
  v sin i above 30 km/s (24; some both). Two roAp stars of the Ghazaryan list (HD 225914, TYC 3545-2756-1) have no Renson position and were not
  matched to GALAH.

## Method notes and deviations
Pre-registered before any measurement (commit 8100d2e1). Two control rules failed: Eu II held in 4 of
25 catalogued Ap stars (rule: half), and an 80 mA injected line reached z >= 5 in 87.5% of spectra
(rule: 90%). We stopped, then amended the rules (commit ae8d1b2b) after seeing the controls but before measuring any
target: (1) a robust z against the 100-star ensemble replaced a 99.5th-percentile cut that one peculiar "normal" star
could set; (2) HD 69013 became the positive control and the injection test became a sensitivity curve (EW90);
(3) the classification compares excess EW (not raw EW) with the Ap stars that pass the rule (not all Ap stars within
700 K). Under the original line rule all four targets are also reproduced; under the original classification see
"Borderline" above. RULES.json and prereg.md are attached with the repository owner's name replaced; otherwise as
committed (so the sha256 in the pre-registration commit message, taken before redaction, does not match the copy). Full log in prereg.md.

## Reproduce
`python3 findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest/verify.py findings/followups/galah-dr4-four-przybylski-star-analogs/code/independent-galah-retest findings/followups/galah-dr4-four-przybylski-star-analogs/independent-galah-retest.md` (standard library, offline).
Code and history: PUBLIC_HISTORY_LINK
