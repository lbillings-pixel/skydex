# Pre-registration: faint trans-Neptunian objects in two more tiles of JWST GO 7700

Written before any image of these two tiles was opened. Read so far: MAST listings, the headers of one exposure per visit and detector
(pointing, times, filter), and everything about the neighbouring tile T2 (Skydex entry jwst-7700-deep-tno-stack, "run 1": five candidates).
The method and cuts are run 1's final ones. Run 1 raised its S/N cut after its candidates were known; here the cut is fixed beforehand.
Changes after this commit are logged as amendments at the end, with the reason.

## Question
Are there unreported trans-Neptunian objects (TNOs) below the single-exposure limit in these two tiles?

## Data
JWST NIRCam F150W2 `_cal` exposures of GO 7700, 8 short-wave detectors, 16 exposures of 902 s per epoch, 384 files per tile.
- T1: visit 001 of observations 1, 3, 5 (first exposures at MJD 61233.809, 61235.834, 61237.641).
- T3: visit 001 of observations 2, 4, 6 (first exposures at MJD 61234.210, 61236.461, 61238.042).
The headers show that the three visits of each tile repeat one pointing to about 0.01 arcsec. Each tile overlaps T2 by about 0.1 arcmin2;
T1 and T3 do not overlap. The fourth tile (two epochs only) is out of scope.

## Method (code in this folder, committed with this text)
1. Remove 1/f noise and sky per amplifier; align on stationary sources; resample to one grid per detector. The grid is 150 columns wider than
   in run 1, so that all 16 dithers count near the edges.
2. For each epoch subtract the median of the other two epochs. Mask DO_NOT_USE pixels, bright cores and noisy residuals.
3. Matched filter with an empirical PSF; stack along straight lines at 8,736 rates: -1.00 to +0.45 arcsec/h in RA*cos(Dec), -0.90 to +0.90 in Dec.
4. Keep single-epoch tracks with S/N >= 5, S/N >= 2.5 in both halves, no exposure above 40% of the signal.
5. Link one track per epoch, over all eight detectors of the tile, by a five-parameter orbit (zero radial velocity; JWST position from the headers):
   position residual < 0.10 arcsec rms, rates within 3 sigma (chi-square < 11.83 per epoch, rate floor 0.01 arcsec/h), bound orbit.
6. Forced photometry on the single exposures along the fitted orbit, on whichever detector the source lies, with a PSF trailed over the exposure.

## Acceptance of a candidate (all required)
- Joint S/N >= 12, S/N >= 5 in each epoch, magnitudes of the three epochs within 0.75 mag.
- Held-out test: the orbit from any two epochs predicts the third position within 0.3 arcsec.
- Forced photometry: joint S/N >= 10 and higher than each of 400 displaced copies of the path.
- Blind visual check by a fresh subagent. Rule: "a point-like source at the track centre in each of the three epoch stacks, and not on a diffraction
  spike, a subtraction residual or a detector artefact". The judge sees a shuffled set with injected and blank stamps and gets no S/N, rates or tile.
- Expected false links below 0.1 per tile at the cut, from Null 3.
Thresholds may only be RAISED, for both tiles together, if a null gives 0.1 or more per tile; they are never lowered.

## Controls
- Positive control on real data: the same code on T2 must give run 1's five candidates again. It was run before this commit; the result is below.
- Null 1: exposures shuffled in time within each epoch. Null 2: sign-flipped images. Null 3: epoch 2 displaced by 5-20 arcsec, 62 trials per tile.
- Injection: two batches of 600 simulated TNOs per tile (30-100 au, AB 26.5-30.7 before the aperture correction), spread over the whole tile including
  gaps and edges, added to the calibrated exposures before step 1. They use each exposure's own header position, light travel time and two-body
  motion, so they do not share the linker's approximations. All numerical acceptance rules apply to them. Completeness is given for all of them
  and for those on a detector in at least 8 exposures of every epoch.
- Stop rule per tile: if fewer than 50% of injected objects of AB 28.0-29.0 (before the aperture correction) with at least 8 exposures in every epoch are
  recovered, the tile is reported as not usable for this search.

## Secondary measurements (do not decide acceptance)
- F322W2 images were taken at the same time on other detectors. For each candidate, forced photometry along the same path, with displaced copies as the
  chance level. Above the highest displaced copy and S/N >= 4: "also detected in F322W2". Otherwise "not detected in F322W2", with the limit; a
  non-detection does not reject a candidate, because the colour is unknown.
- Links that fail only because an object leaves the tile are not looked for.

## Known objects and earlier claims
Each candidate is compared at its epochs with run 1's seven objects, the JPB objects (Eduardo et al., arXiv 2609.09044), JPL and SkyBoT. The Minor Planet
Center cannot be reached from this workflow, so the page says "not checked" for it. Earlier claims: Skydex (entries and pull requests), arXiv, Zenodo,
GitHub, Hugging Face.

## Claim wording, by outcome
- Candidates pass: "N candidate trans-Neptunian objects, not matched to any catalogued object we checked, in two tiles of public JWST GO 7700 images.
  4-day arcs: distances are approximate and the orbits are not secure." Never "discovery" or "confirmed". Candidates that match a known object are
  reported as independent recoveries, not counted in N.
- None pass: "No candidate trans-Neptunian object brighter than AB X (50% completeness) in two tiles of JWST GO 7700". Null result.
- A tile that meets the stop rule is named, and the claim covers the other tile only.
The GO 7700 team is named as the owner of the observation and of the planned survey.

## Result of the positive control on T2 (before this commit)
The code accepts 7 links on T2: run 1's five candidates (joint S/N 28.2, 26.0, 18.7, 15.9, 14.9) and its two brighter edge movers (97.8, 68.2), which run 1's
grid had lost in one epoch; no other link passes. While testing on T2, two choices were made: the GPU stack was rewritten for speed (a first version lost
13% of the tracks above S/N 6 and was dropped), and "both halves of the epoch" was defined as the two halves of the exposures that contain the
source. Six of the eight T2 detectors were searched before that second change, which does not alter a track seen in all 16 exposures.

## Amendments
Dates and times are those of the commits (git log).

A1 (written after the real-sky links of T1 had been seen). `prep.py`, injection branch only: simulated objects far outside a detector are skipped before the
distortion solution is called (it does not converge there and stopped the run), and the check on exposure times allows 17 s instead of 9 s, because the
two camera modules' mid-times differ by up to 11 s in one exposure (0.001 arcsec of motion). The real-sky search is not affected.

A2 (after the T1 links, before any T3 link). Code for the F322W2 measurement, `forced_lw.py`, was written now. The rule (S/N >= 4 and above every displaced copy) is unchanged,
but the width of the PSF was settled in three steps while the T1 values were visible: the first star sample was dominated by hot pixels, the second by galaxies. The final
version uses the most compact sources seen in two dithers. Under the second version one more link (T1 no. 5) had S/N 5.1 instead of 4.0. F322W2 magnitudes are not quoted.
`run_tile.sh` now runs one preparation step at a time (memory).

A3 (after the links of both tiles had been seen; the nulls and injections of T3 were still running).
- Grid. The text above says that all 16 dithers count near the edges. That holds for T2, on which the wider grid was tested, but T1 and T3 were dithered in the opposite
  direction, so the 150 extra columns lie on the side without data. As in run 1, a strip of about 120 columns on one side of each detector is searched only as far as
  the 24-column margin reaches. Nothing is gained or lost among the links; objects can be missed there. The injected objects were drawn over the columns that were meant to be covered.
  Completeness is therefore quoted for objects that were on a detector in at least 8 exposures of the middle epoch, and of every epoch, not for all that were drawn.
- `raw_phot.py` (new, not pre-registered) measures every link on the unresampled exposures, including those near the edges. It decides nothing.
- `dist_range.py` (new) gives the distance interval of each link. `blind_set.py` now fills pixels outside the detector with blanks, because one link lies at an edge.
- One T3 link (S/N 24.7, 35 au) fails the held-out rule by 0.302 against 0.300 arcsec. The rule is not relaxed: it is not a candidate here and is reported separately.

A4 (after all nulls and injections, and after an independent review of the draft page).
- Noise per epoch. In `check_tile.py` and `raw_phot.py` the noise scale of one epoch included displaced paths that had no exposure in that epoch; they entered as zeros and made the
  scale too small for two epochs (T1-5 epoch 3, T3-1 epoch 3). It now uses displaced paths with at least half the exposures of the real path. Only S/N and errors of single epochs
  change. The joint S/N, the rules and all accepted links are the same (checked by script).
- Completeness. The promised figure for all injected objects had been dropped in A3; the page now gives it first, and the other two beside it.
- Distances on the page are the best fits of `dist_range.py`, not the nodes of the linker's grid (differences below 0.6 au).
- JPB40 and JPB33 against T3-1: the page now uses the same criterion as for JPB16 (chi2 up to 10), which every random shift meets.
- Null 3 gave one link at the cut (12.05) in T3's 62 trials. That is below the limit of 0.1 per tile, so the cut stays at 12.
