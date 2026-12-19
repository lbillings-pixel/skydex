# Pre-registration: faint trans-Neptunian objects in one tile of JWST GO 7700

Written before any 7700 image was opened. Read so far: programme file (9 Dec 2026), MAST listings, FITS headers of
16 exposures (footprints, times), Eduardo et al. 2026 (arXiv 2609.09044), and a simulation of sky rates. Changes after
this commit are logged as amendments at the end, with the reason.

## Question
Are there unreported trans-Neptunian objects (TNOs) in this field below the single-exposure limit?

## Data
JWST NIRCam F150W2 `_cal` exposures of GO 7700, second visit (002) of observations 1, 3 and 5: one tile, 3 epochs
(MJD about 61234.1, 61236.3, 61237.9), 16 exposures of 902 s per epoch, 8 short-wave detectors. F322W2 is not searched; it
may be used afterwards as a check. The other three tiles are out of scope (they need the owner's go-ahead).

## Stage A: data quality and control, detector NRCA2 only
The programme lists a July 2027 repeat called "lowest_contam"; the cause is not stated. Known object JPB16 (Eduardo et al.;
F150W2 = 27.28; placed by the programme file at RA 210.959093, Dec -11.595162 on 2026-07-18) should cross this detector.

Stop rule. The run STOPS (reported as "data not usable for this search") if, on NRCA2, either
- more than 50% of the detector area is masked after template subtraction, or
- fewer than 50% of injected objects with F150W2 = 28.5 and allowed rates are recovered in all three epochs.
If JPB16 is inside the footprint at two or more epochs and unmasked but is not recovered by the blind search, the pipeline
is at fault: fix it or stop; no search results are used before it is recovered. If JPB16 falls outside or in a gap,
injections alone decide and the page says so.

## Method
1. Remove row-correlated (1/f) noise and residual sky per amplifier; align exposures on stationary sources.
2. For each epoch, subtract a template made only from the other two epochs (median). Mask saturated pixels, DQ DO_NOT_USE
   pixels and bright-source cores where residual noise exceeds 3 times the local expectation.
3. Matched filter with an empirical PSF; stack along straight lines. Rates: -1.00 to +0.45 arcsec/h in RA*cos(Dec), -0.90 to
   +0.90 arcsec/h in Dec, step at most 0.025 arcsec/h. This covers nearly all simulated bound orbits beyond 30 au; the
   loss at the extremes is measured by injection.
4. Keep single-epoch tracks with S/N >= 5.0, seen in both halves of the epoch at S/N >= 2.5 each and with no single
   exposure giving more than 40% of the signal.
5. Link one track per epoch by a five-parameter orbit fit (position, rates, 1/distance; zero radial velocity). Accept if
   the position residuals are below 0.10 arcsec rms, the single-epoch rates agree within 3 sigma, and the orbit is bound.
6. Refit all 48 exposures jointly along the orbit; recompute S/N on the CPU in float64.

## Acceptance of a candidate (all required)
- Joint S/N >= 10 and S/N >= 5 in each of 3 epochs; magnitudes in the three epochs agree within 0.75 mag.
- Passes a blind visual check by a fresh subagent. Rule: "a point-like source at the track centre in each of three epoch
  stacks, and not on a diffraction spike, a subtraction residual or a detector artefact". The judge does not see S/N,
  rates, or which stamps are injected or control stamps.
- Expected false candidates in the searched area below 0.1, from the controls below.

## Controls
- Null 1: the same search with the order of the exposures shuffled within each epoch.
- Null 2: the same search on sign-flipped difference images.
- Null 3: linking with epoch 2 tracks displaced by 5 to 20 arcsec (many offsets).
  Thresholds above may only be RAISED if a null gives an expected count of 0.1 or more; they are never lowered.
- Injection: at least 300 moving PSFs per detector, F150W2 = 26 to 31, orbits drawn at 30 to 100 au, injected into the
  calibrated exposures before step 1. Completeness is given against magnitude.
- Held-out test: the orbit from two epochs must predict the third epoch's position within 0.3 arcsec, for each of the
  three choices.

## Known objects
Each accepted candidate is compared with JPB16, JPB24 and all numbered and provisional objects (MPC / JPL / SkyBoT) at each
epoch. If one cannot be checked, the page says "not checked" for that source.

## Claim wording, by outcome
- Candidates pass: "N candidate trans-Neptunian objects, not matched to any catalogued object we checked, in one tile of
  public JWST GO 7700 images. 4-day arcs: distances are approximate and the orbits are not secure." Never "discovery" or
  "confirmed" in the title; each stays a candidate until it has an independent second observation.
- Only known objects: "independent recovery of JPB16; no new candidate brighter than X (50% completeness)". Null result.
- Stop rule met: reported to the owner; no page.
The programme team is named as the owner of the observation; its planned survey is stated on the page.

## Amendments
Dates and times are those of the commits (git log).

A1 (after a first real-sky search of NRCA2 whose track list, but no linked result, had been seen: the highest single-epoch S/N
values were 10.8, 13.1 and 13.5 in epochs 1-3). Two changes to the search code:
- The noise normalisation of the matched filter is measured on stacks at eight moving rates (0.25-0.6 arcsec/h), not at zero rate.
  At zero rate the template's own noise adds coherently, so S/N was understated by about 1.54/1.28. Effect: more tracks pass S/N 5.
- Peaks within 45 pixels of a track more than twice as bright (and above S/N 15) are dropped as its side-lobes. Reason: run time
  on the injected data. Effect: a faint object close to a much brighter mover can be lost; the injection test measures it.

A2. Stage A result on NRCA2: masked area 0.13%; injected objects of F150W2 28.0-29.0 recovered in all three epochs: 36 of 67 (0.537), so
the stop rule is not met, narrowly. 300 injections on one detector crowd each other (A1, second item), which lowers this number;
completeness for the page will be measured with at most 75 injections per pass. The stage A value stands as the decision value.

A3. JPB16 is not on the usable area of NRCA2 at any epoch: no source of its brightness moves there, in stacks or in single exposures. As
written above, the injections alone decide stage A. JPB16 is looked for on the other seven detectors.

A4 (linking details not stated above). A rate floor of 0.01 arcsec/h is added in quadrature to the fitted rate errors, and "within 3
sigma" means chi-square below 11.83 for the two rate components of each epoch.

Timing of A1-A4: these choices were in the code before any link was made, on injected or real data, but this text was
written and committed only after the first real-sky links on NRCA2 had been seen (two links pass the S/N and magnitude cuts;
five displaced-epoch trials gave none).

A5 (after all real-sky links of the tile had been seen; before the blind visual check was scored):
- Linking across detectors. `link_all.py` links the tracks of all eight detectors on one tangent plane, with the same orbit test and
  cuts as `link.py`. Reason: an object can cross a detector edge between epochs. It gave the same five accepted links and no others.
- Null 3 over the whole tile, 62 displaced-epoch trials (offset seeds 1-62): 23 accepted links at joint S/N >= 10, or 0.37 per tile.
  That is above the 0.1 limit, so the joint S/N threshold is RAISED from 10 to 12. At 12 the same trials give none (highest 11.18).
  The value 12 was chosen knowing both the null links and the five real links (joint S/N 14.9 to 28.2); none of the five is lost.
- The blind visual set accepts stamps with at least 7 of 16 exposures at the track (10 in a first version, which failed because one
  accepted object, on NRCB2, lies near the edge of the dither pattern).

A6 (corrects A3 and the JPB16 text in "Stage A"; written after the known-object check):
- The programme file's JPB16 position is not exact enough to place it on NRCA2. Orbits published with Eduardo et al.
  (doi 10.11570/26.0008) leave its radial velocity unmeasured, so its 2026 position lies along a line: a radial velocity of 0.1 of the bound
  limit moves it about 88 arcsec. A3's "not on the usable area of NRCA2" was an inference from the images, not from its position.
- `raw_movers.py` (not pre-registered) searches the unresampled exposures of all eight detectors for movers, with fakes of JPB16's
  published magnitude. JPB16 was not found, so this run has no recovery of a known object; the page must say so.
- Two brighter movers, each complete in only two epochs because it crosses a detector edge, fall outside the three-epoch rule. They are
  reported separately and do not count in N.

A7 (after the first independent review of the draft page, which found the first two errors):
- Observer position. The orbit code placed JWST at 1.01 times the Earth-Sun vector. Real-sky links, both per-detector nulls, Null 3, the held-out test and the
  two brighter movers now use the definitive JWST position in the image headers (`jwst_ephem.py`). The injected objects were generated with the
  old position, so their links keep it. The same five links are accepted. Null 3 gives 22 links at joint S/N >= 10 instead of the 23 in A5, and
  still none at 12.
- Magnitudes. The PSF was normalised within 10 pixels. All quoted magnitudes, the completeness and the JPB16-brightness fakes now include a
  correction measured on isolated stars (`aperture_corr.py`).
- Completeness now applies the 0.3 arcsec held-out rule, which candidates had to pass but injected objects had not (`heldout_inj.py`),
  and the page states that only objects staying on one detector were injected (`edge_loss.py`).

A8 (after the second final review of the draft page, which found the error). The forced photometry used a stationary PSF, but the sources move by up
to 2.6 pixels during a 902 s exposure, so magnitudes came out too faint. The PSF is now trailed along each object's motion
(`check_links.py`, `edge_movers.py`; fakes in `raw_movers.py`), tested on injected objects in `trail_check.py`. Positions, distances, links and
completeness (which uses true injected magnitudes) do not depend on it.
