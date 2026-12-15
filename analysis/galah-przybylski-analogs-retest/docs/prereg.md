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
(none yet)
