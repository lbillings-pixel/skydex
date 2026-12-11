# Pre-registration C1: rotation light curves of the Dataset K asteroids (L2 images)

**Status:** committed 2026-12-11. At this point no light curve exists and no per-epoch flux of any object
has been plotted or tested for periodicity. Any change made after commit is logged in §11 with its date
and reason, and results are then reported with both the frozen and the changed method.

**Scope:** rotation periods and amplitudes from the calibrated (L2) images of Roman program 1083, visits
CAR-916.1/2/3: 120 × 294 s exposures, 18 detectors, 13.85 h. Out of scope: L1 ramp (resultant) light
curves, which need romancal and a separate pre-registration; and TNOs (pre-registration C2, later).

## 1. Questions

1. **Periods.** For which of the published asteroid tracks can a rotation period be measured, and what
   are their amplitudes?
2. **Spin barrier.** Are any objects of D ≳ 0.3 km spinning faster than the ~2.2 h barrier? Pre-registered
   label: *super-fast-rotator candidate* (§7).
3. **Fast-rotator fraction.** What fraction of the sample rotates faster than 2.2 h, after correcting for
   detection efficiency, compared with published distributions for km and sub-km asteroids? Phase E
   checks and cites the references; those marked unverified in `docs/03_phaseB_feasibility.md` §7 are
   verified before use.

## 2. Sample (frozen now, from geometry only)

- **Objects:** the 187 *pixel-confirmed* tracks of the live skydex entry `roman-ecliptic-stare-asteroids`
  (54 known, 133 unmatched). The one track the entry rejected as a static feature is excluded.
- **Geometry** (`tools/rot_sample.py` → `outputs/rotation_prereg/`). This uses only the old track fits
  and the detector footprint; no flux was read.
  - 184 of 187 have at least one filter block with ≥ 20 on-detector epochs spanning ≥ 1.7 h.
  - 113 objects qualify in 3 blocks, 42 in 2, 29 in 1.
  - Before the astrometric refit (§3.1), 138 meet the same rule on epochs where the old fit's position
    error is below 0.3 px.
- **Selection rule.** An object enters the period analysis if, after the refit, at least one block has
  ≥ 20 usable epochs (§3.4) spanning ≥ 1.7 h, with median per-epoch S/N ≥ 10 in the primary r = 2 px
  aperture in that block.
  - S/N is computed from the new photometry *before* any time-series analysis.
  - Selection never uses variability.
  - From the old photometry about 80 objects are expected to pass.
- **Development set** (named now; chosen only for brightness and coverage):
  - K0118 (58170), K0047 (81064) and K0161 (220677) are known asteroids, AB 19.1–19.7, with 48-epoch blocks.
  - Their light curves may be looked at while the pipeline is built. They are reported with a
    "development set" label and excluded from the fast-rotator fraction.
- **Disclosed beforehand: six objects.** The live entry flagged K0002, K0031, K0036, K0097, K0113 and
  K0120 as differing by > 0.6 mag between filter blocks ("may be rotation").
  - They stay in the sample under the same rules.
  - Their results are listed separately, because the possibility of variability was seen before this
    pre-registration.
- **Other things already seen.**
  - The old pipeline's per-epoch capsule fluxes (`p2_epochs.csv`, median 15 epochs per track) exist.
    Only their per-object medians (as S/N) were used, in Phase B. No flux-versus-time plot was made: the
    old tools plot image cutouts only (checked 2026-12-11).
  - The Hugging Face release rpinho1/roman-1083-ecl-moving-objects contains per-detection photometry of
    many of these asteroids. It is not opened until the pipeline is frozen (§9 R3).

## 3. Photometry

### 3.1 Astrometric refit (once per object, before photometry)

- On each usable difference image (§3.2), the trail centroid is measured with a trailed-PSF model
  (empirical PSF from the same detector and filter; trail length and direction fixed by the old fit).
- One polynomial in time (degree 1 or 2, chosen by BIC, Huber loss) is fitted to all epochs. Forced
  photometry uses this single fit.
- Per-epoch centroids are never used to place apertures, so photometry is never recentred on the object.
- Epoch-level position error: from the fit covariance, scaled by the fit's reduced χ².

### 3.2 Difference images

- **Images:** `data + dumo` of the L2 `_cal` files. Because jump detection moves most of a mover's
  flux into `dumo`, it is added back.
- **Reference** for exposure i on detector d: the pixelwise median of up to 8 exposures of the same
  block (filter) and detector, nearest in time, in which the object is at least (trail length + 14 px)
  away. A minimum of 5 is required, else the epoch is unusable.
  - The median rejects other movers.
  - No resampling: there were no dithers, and the jitter is ≤ 0.2 px.
- **Background:** the median of an annulus 8–14 px from the trail segment, in the difference image.

### 3.3 Apertures and errors

- **Apertures:** capsules of radius r = 2 px (primary) and r = 4 px (check) around the 294 s trail
  segment, as in the old pipeline.
- **Flux scale:** fluxes are converted to nJy with each file's photometric keywords. Aperture
  corrections come from the empirical PSF (EE(2 px) ≈ 0.64–0.73).
- **Per-epoch errors** come from 8 empty-sky capsules 24 px away (same shape, same difference image),
  added in quadrature to the object's Poisson term. The error scale is then calibrated on the injected
  constant trails (§5.1).

### 3.4 Usable epoch (all rules fixed in advance; none uses the object's flux)

1. The capsule (r = 4 px plus annulus) lies fully on the detector, ≥ 4 px from the edge.
2. ≤ 2 flagged pixels (DO_NOT_USE, SATURATED, or a reference-pixel / dead / hot flag) inside r = 2 px.
3. The refit position error is < 0.3 px along both detector axes.
4. **Static-source residual check:** in the reference image, the r = 2 px capsule holds less than 5×
   the object's block-median flux, and no reference pixel there is saturated.
5. **Single-pixel spike test:** no pixel in the capsule exceeds the trail model (block-median flux ×
   PSF along the trail) by more than 3× the model peak and 8 σ_pix. This catches cosmic rays, which
   also end up in `dumo`.
6. **Segments:** epochs are grouped by (block, detector). Segments with fewer than 6 usable epochs are
   dropped.

No sigma-clipping on the light curve is applied beyond these rules.

## 4. Period search

### 4.1 Model (relative flux)

f(t) = F_s × [1 + β_s (t − t_s) + Σ_{k=1,2} (a_k cos 2πkνt + b_k sin 2πkνt)]

- s labels each (block, detector) segment. F_s carries the filter colour and any detector zero-point
  difference; the trend β_s absorbs the small change in distance and phase within a block.
- **Null model:** the same without the Fourier terms.
- **Statistic:** Δχ²(ν) between null and full, with weighted least squares.
- **Fold:** ν is the rotation frequency; two harmonics fit the usual double-peaked light curve.

### 4.2 Frequency grid

- **Range:** ν from 1/T_max to 1/(0.4 h), where T_max is the longest single-block usable span of the
  object. The fastest double-peaked light curve searched (0.2 h per cycle) stays above the Nyquist limit
  of the 310 s cadence. Exposure smearing (294 s) reduces amplitudes at the fast end. That is included
  in the injections (§5.2) and amplitudes are reported corrected for it.
- **Step:** 1/(10 T_tot), where T_tot is the full span of the object's usable epochs.

### 4.3 Why periods must fit inside one block

- Each filter was observed in one contiguous block (2.06 / 4.13 / 4.13 h, with 108 and 114 min gaps).
  A free per-segment offset therefore cannot tell variation slower than a block from colour.
- **Primary periods:** P ≤ T_max (≤ 4.1 h), i.e. at least one full rotation inside a single block.
- Longer rotations are reported as lower limits (§6).

### 4.4 Uncertainty and aliases

- **Period uncertainty:** 1σ from 1,000 bootstrap resamplings of the residuals within each segment.
- **Single- versus double-peaked:** the double-peaked solution is quoted. If a one-harmonic fit at ν/2
  is within Δχ² < 9 of it, the object is flagged "P or P/2".
- **Gap aliases:** periodogram peaks within Δχ² < 9 at frequencies separated by the gap aliases
  (≈ 1/(block spacing)) are listed. If one exists, the period is labelled ambiguous.

## 5. False-alarm control and completeness

### 5.1 Null set: constant-flux trails injected into real pixels

- **Per object:** 10 synthetic trails at the object's block-median flux.
  - Same velocity and the same epochs.
  - Parallel tracks offset ±30, ±50, ±70, ±90 and ±110 px perpendicular to the motion. Offsets whose
    capsule hits a masked source or the edge are replaced by the next free offset.
- **Rendering:** the empirical PSF integrated along the trail (10× sub-sampled in time within each
  exposure), with Poisson noise for the added flux.
- Each null trail goes through the identical pipeline, including the astrometric refit (seeded with
  the true track plus the object's old-fit error).
- **Error scale:** per object, the errors are scaled so that the null trails' median reduced χ² under
  the constant model is 1.
- **FAP:** the null maxima Δχ²_max are pooled over all objects (~1,800 null light curves). They are
  fitted with the distribution of the maximum of K independent χ²₄ variables, with K a function of the
  number of epochs and the grid. An object's FAP comes from that fit and its own epochs.
- **Detection threshold:** FAP ≤ 1e-3 per object, i.e. ≲ 0.1 false periods expected in ~80 objects.
- **Empirical check:** the number of pooled null light curves above the threshold must not exceed its
  expectation by more than a factor of 2 (Poisson 95%). If it does, the threshold is raised until it
  passes, and the change is logged.

### 5.2 Completeness: variable trails injected into real pixels

- **Injected objects:** about 1,000 synthetic asteroids.
  - Rates and directions drawn from the published tracks.
  - Magnitudes spanning the sample (AB 19–26).
  - Periods log-uniform over 0.3–10 h.
  - Peak-to-peak amplitudes log-uniform over 0.05–1.0 mag.
  - Light-curve shapes from two-harmonic models.
- Each is placed on a free track in real pixels and runs through the full pipeline.
- **Recovery:** the period is recovered within 3σ, or at an alias the pipeline flags.
- **Efficiency:** tabulated against (P, amplitude, magnitude). Every fraction in §7 is
  efficiency-corrected with it.

### 5.3 Vetoes against instrumental periods

A period is vetoed (reported with a flag, and not counted) if any of these holds:

1. It is not significant at FAP ≤ 1e-2 in the r = 4 px aperture as well (the r = 2 px aperture alone
   is sensitive to pixel phase).
2. **Pixel phase:** the object's trail is shorter than 5 px per exposure (22 of 188 tracks), and ν or 2ν
   lies within one frequency resolution element of that track's x or y pixel-phase alias frequency for a
   segment holding ≥ 50% of the epochs. The alias frequencies are frozen now in
   `outputs/rotation_prereg/rot_pixel_alias_vetoes.csv`. For longer trails the coincidence is flagged
   only.
3. Three or more of the object's 10 null trails peak within one resolution element of the same
   frequency.
4. **Attitude and background:** the light curve's residuals from the null model correlate with the
   per-exposure guide-star jitter or with the local background (|Pearson r| > 0.5), and the period loses
   significance (FAP > 1e-2) once those are regressed out.
5. **Robustness:** the period is not reproduced (within 3σ) when the fit uses a Huber loss instead of
   least squares.

## 6. Classification of results

| label | requirement |
|---|---|
| **U = 3** | all of §5 passed; ≥ 2 full rotations in the usable data; significant (FAP ≤ 1e-2, at that period ±3σ) in ≥ 2 blocks separately, with a phase-consistent joint fit; no ambiguity flags |
| **U = 2** | all of §5 passed; ≥ 1 full rotation in one block; significant in that block alone (FAP ≤ 1e-2); ambiguity flags allowed |
| **U = 1** | passes the global FAP and §5.3 items 1–3 only, or rests on a single block shorter than one rotation |
| **lower limit** | no period passes; within some block the linear trend or offset change is ≥ 3σ: "P ≳ T_block, Δm ≥ observed" |
| **flat** | none of the above: amplitude upper limit (95%) from the injections |

Only U ≥ 2 counts toward periods and fractions.

## 7. Planned analyses (in order)

1. **Per object:** period, amplitude (peak-to-peak, corrected for smearing), U, flags, and the colour
   offsets F106 − F146 and F158 − F146 from the segment offsets. Colours are reported only for U ≥ 2
   objects, where the light curve has been modelled.
2. **Sizes:** H from the block-median AB magnitudes, converted to V with the entry's offsets (V − AB =
   +0.15 / +0.27 / +0.12 for F146 / F106 / F158), and the H-G relation with G = 0.15.
   - Distances come from Horizons for the 54 known objects and from the circular-orbit rate relation
     otherwise (with the Δ fix of 2026-12-11).
   - D = 1329 km/√p_V × 10^(−H/5), for p_V = 0.25 and 0.06. Both are always quoted.
3. **Super-fast-rotator candidate:** U ≥ 2, P < 2.2 h, amplitude ≥ 0.1 mag, all of §5 passed, and
   D ≥ 0.3 km even for p_V = 0.25.
   - It must also be significant in two blocks. Otherwise it is labelled "single-block super-fast-rotator
     candidate".
4. **Fast-rotator fraction** (P < 2.2 h) among U ≥ 2 objects in two size bins (D_p25 < 0.3 km and
   ≥ 0.3 km), corrected for efficiency, with binomial 68% and 95% intervals. These are compared with the
   published distributions (verified references only). The development set and the six disclosed
   objects are excluded from the fractions and reported separately.

## 8. What will not be done

- Nothing is sent to the MPC, the Asteroid Lightcurve Database or the Minor Planet Bulletin, and no
  skydex follow-up is posted, without the user's explicit go-ahead.
- The live entry `roman-ecliptic-stare-asteroids` is not changed without a go-ahead.
- No L1 ramp analysis is done under this pre-registration.

## 9. Stages, data and compute

| stage | what | data |
|---|---|---|
| R0 | this document, `tools/rot_sample.py`, frozen geometry | none (done) |
| R1 | build and debug the pipeline on the development set (K0118, K0047, K0161): reference images, refit, apertures, PSF, injections | 7 detector-blocks, 235 `_cal` files ≈ 50 GB, streamed |
| R2 | null and variable injections on the R1 detector-blocks; check of the error scale and of the FAP fit | same files |
| R3 | **freeze the code** (commit hash recorded here), then run on all objects | 2,160 `_cal` files ≈ 462 GB, streamed one detector-block at a time (≤ 48 files ≈ 10 GB on disk); deleted after use |
| R4 | period search, vetoes, classification | outputs only |
| R5 | completeness injections (§5.2) | re-streamed per detector-block, or done during R3 |
| R6 | results note (Phase E, rotation part) | — |

Only the per-epoch photometry tables, injection tables and periodograms are kept, not the images. If
they are large they stay under `_work/roman-survey/k2/rot/` (git-ignored), and their location is noted.

## 10. Caveats carried into the results

- **Commissioning data:**
  - taken before final focus (sharp core with a broad halo);
  - before payload alignment;
  - a 0.1 Hz attitude oscillation;
  - prompt-pipeline products (romancal 1.2.0, CRDS roman_0104.pmap);
  - a nonstandard, undithered stare.
- **Colour versus rotation:** each filter was observed at a different time, so colour and rotation are
  separated only for objects whose period is solved within a block.
- **Sizes:** they depend on the assumed albedo (factor 2) and, for unmatched objects, on the
  circular-orbit distance (roughly ±20%).

## 11. Change log

| date | change | reason |
|---|---|---|
| 2026-12-11 | committed | — |
