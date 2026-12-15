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
