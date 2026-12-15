# Pre-registration: independent re-test of four GALAH DR4 "Przybylski's Star analogs"

Written 2026-12-15 before any line of any target, twin or control spectrum was measured. Machine-readable rules:
`RULES.json` (its sha256 is in the commit message). Before writing this, one target spectrum
(170510001801077_single_fit_spectrum.fits) was downloaded to learn the file layout; only column names and min/max
values were printed. The Renson III/260 catalogue and the GALAH DR4 allspec catalogue were downloaded whole; only
Renson's spectral-type counts were tabulated.

## Claim under test
Skydex `findings/galah-dr4-four-przybylski-star-analogs.md` (@SinatrasC, 2026-12-15): TYC 8197-278-1, UCAC4 331-074622,
TYC 8894-243-1 and TYC 5417-664-1 are "four single-star Przybylski's Star analogs", based on REE II (Eu II 6645 etc.)
and REE III (Nd III 5851, Pr III 5844/6706) line excess and O I depletion measured against one matched normal twin
per star, with a null ceiling from 18 twin pairs and 3/3 positive controls (HD 101065 in UVES, two Renson Ap stars).

## Weak points this test probes
1. One twin per star: the noise floor is set by a single comparison spectrum. We use 30-star and 100-star ensembles.
2. Twins matched on GALAH parameters, which the pipeline may get wrong for Ap stars. The broad ensemble (+-500 K)
   and a percentile test guard against a temperature mismatch producing the excess.
3. "Przybylski analog" vs ordinary Ap: cool Ap (SrCrEu, roAp) stars commonly show Eu II and Nd III/Pr III anomalies.
   The label needs the stars to stand out from catalogued Ap stars observed by the same survey; we measure those.
4. Line identity: a centroid test at each REE feature (blends with Li I 6707.8, Ba II 5853.7, other lines).
5. Single-star status: GALAH repeat spectra, the CCF peak count, and Gaia DR3 RV and astrometric indicators.

## Method (RULES.json)
Own code, own windows, own continuum, own ensembles. Features: Nd III 5677, 5802, 5852; Pr III+Nd III 5844-5845;
Pr III 6707, 7782; Ce II 4774; Eu II 6645; check features Ba II 5854 and O I 7772-7775; control features Fe I 4891,
5862, Fe II 6516, Ca I 6718. A feature HOLDS if z >= 5 against the narrow ensemble, the star is above the broad
ensemble's 99.5th percentile, and the excess is centred within 0.15 A of the line. A star is REPRODUCED if Eu II 6645
and Nd III 5852 hold and at least one Pr III feature holds.

## Order, controls and stops
1. Wavelength frame check (H-alpha core of a control ensemble median).
2. Positive controls (catalogued Ap SrCrEu stars in GALAH, plus HD 101065/HD 965/HD 217522 if GALAH has them),
   injection-recovery, null stars and Am stars are measured first. If the PC rule or the injection rule fails, the run
   stops before any target number is computed, with no claim, and the operator is asked.
3. Then the four targets, their claimed twins (as null stars), kills K1-K3 and the classification.

## Claim wording per outcome
See RULES.json "outcomes". Labels are about line strengths in GALAH spectra (R ~ 28,000), not abundances.

## Left out (decided now)
Abundance synthesis; magnetic fields; TESS photometry (the entry's rotation periods are not re-tested); the entry's
6 held-out peers and 8 binaries; the companion r-II search; HD 101065's UVES spectrum (a different instrument).

## Amendments
### A1 (2026-12-15 14:10 UTC, after building the sets, before any spectrum line was measured or any control/target spectrum beyond the layout probe was downloaded)
- **Named controls absent:** HD 101065, HD 965 and HD 217522 are not in GALAH DR4 (no allspec row within 5 arcsec). The
  PC set is therefore catalogued Renson Ap stars only; there is no Przybylski-like reference star in GALAH, so the
  `analog_extreme` test compares against ordinary catalogued Ap stars only (as RULES.json allows).
- **Measurable controls only:** 31 of the 65 Renson Ap (Sr/Cr/Eu) stars in GALAH at 6000-9000 K, and 35 of 60 Am
  stars, sit at GALAH's parameter edges (teff = 8001 K grid cap, v sin i ~ 30-40 km/s), where the flag_sp = 0 pool has
  fewer than 15 matched normal stars even after widening. Such a star cannot be measured by this method. The 25
  highest-snr MEASURABLE controls of each class (of 34 Ap and 25 Am measurable) are used instead of the 25 highest-snr
  overall. Counts from work/sets.json, corrected before commit-time text was used. Bias: the measured
  controls are cooler and slower-rotating than the full Ap list, which is closer to the four targets
  (6,600-7,800 K, v sin i 7-19 km/s). Unmeasurable controls are listed in work/sets.json (`unmeasurable_A1`).
- **Null stars scored against existing ensembles:** a claimed twin is scored against its target's ensembles, and a
  PC's random ensemble member against that PC's ensembles, each with the null star itself removed, instead of building
  new ensembles for them (they lie inside those boxes by construction).

## Control outcome log
### 2026-12-15 15:25 UTC: STAGE 1 FAILED (pre-registered stop; no target measured; no claim)
Frame check passed (H-alpha core of the PC1 ensemble median at 6562.89 A). Results in results/stage1_summary.json.
- PC rule FAILED: of 25 measurable Renson Ap (Sr/Cr/Eu) stars, Eu II 6645 holds in 4 (rule >= 50%) and any REE III
  feature holds in 6 (rule >= 30%). Three PCs meet the full "reproduced" rule (Renson 28270 F5 Sr Eu, 14110 A2 Sr Eu
  Cr, 45500 A2 Eu Sr Cr), with z up to 20-33 in Nd III, Pr III, Ce II and Eu II; most other catalogued Ap stars show no
  REE excess at all against matched normal stars (z within +-2).
- Injection FAILED narrowly: recovered/injected EW median 0.93-0.94 at 20, 40, 80 mA (within 25%: pass), but z >= 5
  in 87.5% of 80 mA injections (rule >= 90%); 20% at 40 mA, 2.5% at 20 mA.
- Null: 0 of 495 PC-ensemble members meet the "reproduced" rule.
Reading: the method finds strong REE stars without false positives, but "catalogued Ap (Sr/Cr/Eu)" was a poor proxy
for "star with a REE line excess at GALAH resolution", so the PC rule as written cannot pass; the expectation (>= 50%)
was set without data. The targets' spectra have not been measured. Waiting for the operator's decision.

## Amendments after the stage-1 stop
### A2 (2026-12-15 15:29 UTC; operator chose to re-register; written after seeing stage-1 control results, BEFORE any target, claimed-twin or repeat spectrum of a target was measured)
Everything below was decided with knowledge of the stage-1 control results (results/stage1_summary.json). It is
therefore NOT a blind pre-registration at the control step. The targets remain unmeasured.
1. **Line rule.** "EW above the 99.5th percentile of the broad ensemble" is replaced by "robust z >= 5 against the broad
   ensemble" (z_broad = (EW - median_broad) / sqrt((1.4826 MAD_broad)^2 + err^2)); z >= 5 against the narrow ensemble and
   the centroid test are unchanged. Reason: with ~100 broad members the 99.5th percentile is set by the single highest
   member, and the flag_sp = 0 "normal" pool contains uncatalogued chemically peculiar stars (one broad member of
   HD 69013's ensemble has Eu II 6645 EW 244 mA). The broad comparison was meant to guard against a temperature
   mismatch, which a robust z over a +-500 K ensemble still does.
2. **Positive control.** The PC is HD 69013 (Renson 19140, A2 Sr Eu), the only one of the 40 roAp stars in Ghazaryan et
   al. 2019 (J/MNRAS/487/5922) that is in GALAH DR4 (roap_in_galah.py; positions from Renson by HD number; HD 225914 and
   TYC 3545-2756-1 have no Renson position and were not checked). roAp stars show the Nd III/Pr III anomaly as a class,
   which makes HD 69013 a literature-defined control; but its stage-1 numbers were already seen (Nd III and Pr III
   z = 13-14), so this control is NOT blind. Rule: HD 69013 must be "reproduced" under the A2 line rule.
   The stage-1 population rule (>= 50% of catalogued Ap stars) is dropped: catalogued "Sr/Cr/Eu" Ap stars mostly show no
   REE excess at GALAH resolution against matched stars, so it tested the catalogue, not the method.
3. **Null.** At most 1% of the ~500 PC-ensemble null stars may be "reproduced" under the A2 rule (stage 1 under v1: 0%).
   Claimed twins: reported.
4. **Injection becomes a sensitivity curve.** Injected EW 20, 40, 60, 80, 100, 120, 160 mA at Nd III 5852 and Eu II
   6645; "detected" = z >= 5 and z_broad >= 5. EW90 = smallest injected EW detected in >= 90% of hosts. Required: median
   recovered/injected within 25% at >= 40 mA. A target line that does not hold is called "not reproduced" only where
   the entry's claimed excess is at least EW90 (Eu II 6645: claimed dEW from the entry's catalog.csv); otherwise "not
   confirmed (below our sensitivity)".
5. **Classification.** Reference = the PCs reproduced under A2 (strong-REE Ap stars in GALAH, HD 69013 included).
   Primary comparison on excess EW (EW - narrow-ensemble median), not raw EW, because the reference stars and targets
   differ in Teff and v sin i. "analog_extreme" if a reproduced target's excess exceeds every reference star's in
   Nd III 5852 and in at least one Pr III feature; otherwise "comparable_to_strong_REE_Ap".
6. Order unchanged: stage 1 is re-run under A2 (measure.py stage1a2) and must pass before stage 2 (stage2a2).

## A3: extension to the seven stars of `galah-dr4-seven-przybylski-star-analogs` (PR #1749)
Written and committed 2026-12-15 16:22 UTC (commit time; this line said "~16:45 UTC" until the red team found the
error, corrected afterwards with no other change) on the operator's go-ahead, after the A2 results for the four #1712 stars and three review
rounds were seen, and BEFORE any spectrum of the seven new targets or of TIC 167695608 was downloaded or measured.
Not blind with respect to the method: the reviewers' re-measurements showed that the A2 z >= 5 call depends on the
continuum choice while the mA excess does not; A3 builds that into the rule. Rules in RULES_A3.json.
Already seen and disclosed: two claimed twins of the new set are among spectra measured before (190211004301249 is
also TYC 5417-664-1's claimed twin and was measured as a null star; 170118003801293 is a member of an existing
ensemble). The seven targets were checked in the allspec catalogue only for presence, Teff, log g, [Fe/H], v sin i,
S/N, flags and number of visits (one each; so no repeat-visit test is possible).
1. **Targets.** All 11 stars: the four of #1712 (re-measured under A3) and the seven of #1749 (TYC 5146-1522-1,
   HD 314622, UCAC4 566-009455, UCAC4 251-052277, TYC 8242-3256-1, UCAC4 205-070015, UCAC4 270-191388), with the
   entry's claimed twins as null stars. Ensembles exactly as before (build_sets.py with RULES_A3.json).
2. **Three continua** fixed now (RULES_A3.json continua_A3): C1 = 90th percentile (A2, unchanged), C2 = 80th percentile,
   C3 = straight line through per-1-A-bin 90th percentiles, line windows excluded. The A2 line rule is applied under
   each. A star is "robust" if reproduced under all three, "partial" under one or two.
3. **Stage 1 again under A3, before any target:** HD 69013 must be reproduced under all three continua and at most 1%
   of null stars reproduced under any continuum; otherwise stop, no claim, check in. Reported only: Am stars, the
   second roAp control TIC 167695608 (= GALAH 170115004201017, used as a control by PR #1749; roAp status from that
   entry, not checked in the literature here), EW90 per continuum.
4. **Classification** against the 4 fixed REE-strong reference stars of A2, per continuum; "analog_extreme" only if
   extreme under all three continua, "comparable_to_strong_REE_Ap" if under none, "mixed" otherwise.
5. **Parent claims tested** (descriptive, both sets): Eu II 6645 excess over the claimed twin vs the entry's; Nd III
   5852, Pr III 6707, Ba II (5854; and 6497, added for #1749's Ba II 6496 claim), O I 7772-7775 z vs the entry's sigma.
   Binarity: GALAH CCF peaks and Gaia DR3 RUWE / RV chi-square p via ESA TAP (k2_binarity.py), flags as before.
6. **Outcome wording** (per set and combined):
   - all reproduced stars "comparable": "REE line excess reproduced (robustly in n of N, partly in m), no stronger than
     the REE-strong catalogued Ap stars in GALAH; these spectra do not support the Przybylski-analog label."
   - any "analog_extreme": "<star> exceeds every REE-strong catalogued Ap star in GALAH under all three continua: a
     candidate extreme-REE star; high-resolution abundances needed." The rest as above.
   - any "mixed": reported as "borderline" for that star.
   - stars not reproduced under any continuum: "excess not reproduced" where the entry's claimed Eu II excess is
     >= EW90 (per continuum, smallest of the three), else "below our sensitivity".
7. **Publication form:** two Skydex follow-ups, one under each parent entry, sharing the same code and tables.
