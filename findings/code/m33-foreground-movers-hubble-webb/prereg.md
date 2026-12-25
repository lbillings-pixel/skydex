# Pre-registration: faint stars of our own Galaxy that moved in front of M33 between Hubble (2017-18) and Webb (December 2026)

Written before any Hubble star was matched with a Webb source for this question. Seen so far for this run: column names, source counts per magnitude, signal-to-noise per magnitude, and the
common area (129.5 square arcmin).

**Not blind to everything.** The author's earlier runs on the same images are known:
- `m33-vanished-stars-hst-jwst` and `m33-hubble-webb-changed-stars` found 21 bright stars (F160W 14.8-18.3) that had moved by 0.15-0.33 arcsec, plus 7 saturated ones. Their positions, shifts and Hubble
  magnitudes were on screen when this was written. They are controls here, never results.
- No star fainter than F160W 18.3 has been tested for motion. No colour diagram of the field has been drawn.

## Question
Which faint point sources in front of M33 moved between 2017-18 and December 2026, and which of them are brown dwarfs (types L and T) or white dwarfs?

## Expected yield, fixed now
From round literature space densities (exponential disc, 300 pc scale height), 129.5 square arcmin and F160W < 22 (Vega): about 2.7 dwarfs of type L0-L5, 0.7 of L5-T2 and 0.3 of T2-T8, not all of which move
enough to be measured. So **at most a handful is expected**. A count far above this means false matches, not a discovery, until shown otherwise.

## Data
- Before: PHATTER photometry (Williams et al. 2021; GO 14610, 2017-18), six bands, Vega magnitudes, positions.
- After: calibrated mosaics of Webb program 9622, observations 007 and 009 (December 2026): F090W, F150W, F212N, F360M, F430M. The archive's band label "F444W;F405N" is wrong for these files; headers are used.
- Checks: Gaia DR4; earlier Webb images (programs 2128, 2130, 3322, 3436, 6555; 2022-24) and earlier Hubble images where they cover a candidate.

## Reference frame
M33's own stars, whose motion (about 0.05 mas/yr) is negligible. Each Webb mosaic is tied to the PHATTER positions per 60 arcsec cell (code of the earlier run), then each star is corrected by the median offset
of at least 15 M33 stars within 12 arcsec, the star itself left out.

## Sample
PHATTER sources with valid F150W and F090W pixels, |sharpness| < 0.2 and crowding < 0.6 mag in the selecting band, and either
- **R (red):** 16.0 <= F160W < 22.5, S/N >= 10 in F160W, S/N >= 5 in F110W or F814W; or
- **B (blue):** 19.0 <= F814W < 25.0, S/N >= 10 in F814W and in F475W, F475W-F814W < 1.5.

## Webb source list
Own source finder on F150W and F090W (the pipeline catalogue is incomplete below AB 22), centroids, aperture magnitudes. The Webb brightness expected for each Hubble star comes from the running median relations of M33's stars
(F150W from F160W and F110W-F160W; F090W from F814W and F814W-F160W).

## Rule for "moved"
A Hubble star X and a Webb source W are a mover pair when all of these hold:
1. separation d between 0.045 and 1.5 arcsec, and d >= 5 sigma, with sigma from the null sample below at the same brightness and crowding;
2. W has the F150W brightness expected for X to within 0.40 mag (sample B: F090W, within 0.40 mag);
3. X is not still there: no Webb source within 0.040 arcsec of X's place with a brightness within 0.75 mag of X's;
4. W is not another known star: no PHATTER star within 0.060 arcsec of W's place with a brightness within 1.0 mag of W's;
5. W is at the same place in F150W and in F090W to within 0.020 arcsec (F212N instead of F090W where F090W is too faint, S/N < 7);
6. if several pairs share X or W, the one with the smallest d is kept and the number of alternatives recorded.

## Types
Boxes in F814W-F110W, F110W-F160W, F090W-F150W and F150W-F212N, computed from published near-infrared spectra of standards (M4-T8) through the filter curves, and in F475W-F814W against F814W-F110W for white dwarfs from
published cooling models. **The boxes are committed before gate 4 is run and before any mover of unknown type is looked at.** Labels: T, L, M (M dwarfs and earlier, only counted), WD (white dwarf), other. "Halo" for a white dwarf means a
tangential speed of at least 200 km/s at its model distance.
Published M33 variables and stars with F110W-F160W above the giant branch (carbon stars) are not L dwarfs, whatever their F814W-F110W.

## Gates before unblinding
Until all gates are passed and committed, only counts, the central part of the offsets (d < 0.045 arcsec), the null sample, planted stars, Gaia stars and the 28 known movers are looked at. Not the movers of types L, T or WD, nor their number.

1. **Gaia.** Gaia DR4 stars in the field with motion errors below 1 mas/yr, predicted F150W fainter than AB 17.0: motion from this pipeline against Gaia's, median difference below 1.5 mas/yr in each axis, scatter (1.48 MAD) at most 3 mas/yr, and
   at least 80% of those that Gaia says moved by 0.06 arcsec or more, and that meet the sample cuts, found by the rule.
2. **Known movers.** At least 80% of the 21 unsaturated known movers that meet the sample cuts are found.
3. **Planted movers in the field's own mess.** Real M33 stars get a false "before" position: the PHATTER row is moved by -d (0.05-1.0 arcsec, random direction) and everything is run again, so photometric and position errors, crowding and Webb incompleteness are the real ones of both data sets. If the
   false place lies within 0.08 arcsec of a PHATTER star brighter than X + 1 mag, the plant counts as lost. Separately for all stars and for stars faint in F814W (S/N < 15), like L and T dwarfs. Pass: at least 60% found for F160W 18-21 and d 0.06-0.30 arcsec. Recall per magnitude and d is
   reported and used for the limit, whatever it is.
4. **False matches, two ways.** (a) *Null sample:* stars on M33's giant branch, in a colour box that contains no dwarf type, run through the same rule: the share that "moves" times the number of sample stars in each type box. This catches split blends. (b) *Shifts:* the Hubble stars with no Webb match are shifted by eight
   offsets of 4-8 arcsec and matched with the Webb sources that have no Hubble match. This catches chance pairs. Pass: expected false pairs, both ways added, at most 0.3 in types L and T together, at most 0.5 in WD, at most 10% of the count in M. If the outer part of the separation range fails, the range is
   cut back to where it passes, per type, before unblinding, and recorded.

If a gate fails, the rule or measurement is changed before unblinding and recorded as an amendment, once per gate; if it fails again, that class is dropped.

## Kill tests for each L, T or WD candidate
1. Hubble images: a point source at the old place in at least two bands, and nothing of that brightness at the new place. Webb images: the reverse.
2. Blend: the Webb F090W or F150W image blurred to Hubble's resolution must not put a source at the old place.
3. Same motion from F150W, F090W, F212N, F360M and F430M positions, where measurable.
4. Third date: the position predicted for 2022-24 is where the source is seen in the earlier Webb images, or in older Hubble images. No coverage is reported as such.
5. Colours in all bands agree with one type; for T dwarfs, methane (F360M much fainter than F430M).
6. A fresh subagent judges unlabelled, shuffled image pairs (candidates, still stars, planted movers) under a written rule.
7. Already known? Gaia DR4, SIMBAD, VizieR, Skydex (merged and open), Zenodo, arXiv.

## Value check, thresholds fixed now
Straight after the gates and the first count, before any review round, the operator gets a plain worth-it call. The advice is "worth a page" only if, after kill tests 1-3, there are
- at least 3 candidates of type L or T, or at least 1 of type T with methane seen; or
- at least 2 halo white dwarf candidates.
A list of moving M dwarfs alone, or a limit on the density of brown dwarfs that is weaker than published deep surveys, is not worth a page.

## Claim wording, by outcome
- L or T survivors: "N brown dwarf candidates in front of M33, found by their motion between 2017-18 and 2026, typed by colour, no spectra". "Brown dwarf" only for types later than about L4 or T; earlier L types are "ultracool dwarf candidates".
- WD survivors: "N white dwarf candidates", with "halo" only as defined above and with "candidate".
- M dwarfs: a count, never a headline.
- None: "No L or T dwarf brighter than F160W X moving faster than Y mas/yr in 129.5 square arcmin", with the recall of gate 3 and the 95% upper limit, next to the expected number. Null result.

## Amendments
Dates and times are those of the commits (git log).
- **A1 (gate 1, its one change; made after gate 1 failed).** Gaia stars that the archive itself marks `unreliable_astrometry` = true are no longer used as truth; stars without a flag stay in. Reason: gate 1 found 36 of 53
  Gaia movers (68%, needed 80%). In all 17 misses a Webb source of the expected brightness lies 1-16 mas from the Hubble place, in F150W and F090W, while Gaia predicts a shift of 60-130 mas: the stars did not move, Gaia's motion is wrong.
  The column was chosen before its values were looked at for these stars, but after the misses were understood. The rule for "moved" is not changed. First result: results/gates_1_2_first.txt.
- **A2 (gate 3, its one change; made after the second half of gate 3 failed).** Gate 3 passed for all stars (93% of 25,391) and failed for stars with F814W S/N < 15 (41% of 73, needed 60%). That class was meant to stand for L and T dwarfs
  but does not: most of its stars are redder than F110W-F160W = 1.5, where no standard of type M4-T8 lies. They are M33's dusty carbon stars, lost because their brightness changed by more than 0.40 mag. The class is replaced by the test it stood for:
  real stars planted with the F150W brightness that each L or T standard spectrum would show against the prediction made for M33's stars, and with the partner rate in F090W or F212N (rule 5) of stars as faint as that dwarf. Same threshold and ranges.
  A first version counted F090W partners only (L 70%, T 71%, also a pass); the F212N partner that rule 5 allows was then added. The rule for "moved" is not changed. First result: results/gate_3_first.txt; dwarf test: results/gate_3_dwarfs.txt.
- **A3 (gate 4, its one change; made after gate 4 failed).** Smallest accepted separation raised from 0.045 to 0.060 arcsec (the value at which the limits of gates 1 and 3 start): 0.42 false pairs of types L and T were expected below it, from split
  blends. As pre-registered, the outer range is then cut back per type: L is kept to 0.30 arcsec, T to 1.5 arcsec (T has the fewest stars and is the nearest, so the fastest). Expected false pairs of L and T together: 0.26 (limit 0.3).
  White dwarfs fail by a factor of more than a thousand (thousands of chance pairs among a million blue stars) and no change of the rule can mend that: **class dropped**. The count of moving M dwarfs fails too: **dropped**, no number will be given.
  All gates were run again with the final rule and pass (results/gates_final.txt). First result: results/gate_4_first.txt. unblind.py was written and committed before it was run.

## Changes after unblinding
The first three were asked for by the independent red team of 2026-12-25; the others were made before it. None was used to select or drop a star; the list of nine stars and their verdicts are the same.
- **Type ranges.** The range of types was "chi-squared minimum + 4". For the T star the minimum itself is 9.1 for 4 degrees of freedom, so that range (T0-T4) was too narrow. The errors are now scaled to the misfit, by the same rule for all nine
  stars: minimum + 4 max(1, minimum / degrees of freedom). For the T star this gives L1-T6. The L types that fit are ruled out by the methane colours, a judgement made after the result; the page says "roughly T0-T6".
- **Model temperature.** The page first quoted only the better of the two ATMO 2020 sets (with vertical mixing, 1100-1200 K). It now quotes the equilibrium set too (about 1400 K).
- **Recall of gate 3.** The page now also gives the first version of the L and T dwarf test (see A2).
- **Measurements not in the plan.** The F405N magnitude of the T star, the new F814W measurement at its true place, the comparison with model atmospheres, the false pairs split by the S/N of the Hubble magnitude, and the recall with larger
  Hubble position errors were all added after unblinding.
