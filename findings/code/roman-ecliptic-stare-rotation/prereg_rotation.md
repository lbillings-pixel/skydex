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
  - A **segment** is one (filter block, detector) pair. Offsets, trends, spans and the selection rule
    are all defined per segment.
  - 184 of 187 have at least one segment with ≥ 20 on-detector epochs spanning ≥ 1.7 h.
  - 113 objects have 3 such segments, 42 have 2, 29 have 1.
  - Before the astrometric refit (§3.1), 138 meet the same rule on epochs where the old fit's position
    error is below 0.3 px.
- **Selection rule.** An object enters the period analysis if, after the refit, at least one segment has
  ≥ 20 usable epochs (§3.4) spanning ≥ 1.7 h, with median per-epoch S/N ≥ 10 in the primary r = 2 px
  aperture in that segment.
  - S/N is computed from the new photometry *before* any time-series analysis.
  - Selection never uses variability.
  - From the old photometry about 80 objects are expected to pass.
- **Development set** (named now; chosen only for brightness and coverage):
  - K0118 (58170), K0047 (81064) and K0161 (220677) are known asteroids, AB 19.1–19.7, with 48-epoch segments.
  - Their light curves may be looked at while the pipeline is built. They are reported with a
    "development set" label and excluded from the fast-rotator fraction.
- **Positive controls: none available.** On 2026-12-11 JPL SBDB listed no rotation period for any of
  the 54 known objects (`tools/rot_controls.py` → `outputs/rotation_prereg/rot_known_sbdb_phys.csv`).
  - Periods are therefore validated only by injections (§5) and by agreement between segments.
  - Three objects have NEOWISE diameters: K0063 2.05 km (p_V 0.067), K0113 3.8 km (0.040) and K0165
    4.9 km (0.046). They are used as a check on the size scale of §7.2, not as period controls.
- **Disclosed beforehand: six objects.** The live entry flagged K0002, K0031, K0036, K0097, K0113 and
  K0120 as differing by > 0.6 mag between filter blocks ("may be rotation").
  - They stay in the sample under the same rules, and are also listed separately, because the
    possibility of variability was seen before this pre-registration.
  - Excluding them would be selecting on variability. Every fraction in §7 is therefore reported both
    with and without them.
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
- **Search rule** (fixed, so the extension of the track is not a free choice):
  1. Start from the old fit. At each epoch, search for the centroid within a radius of max(2 px, 3σ_pred),
     capped at 4 px, where σ_pred is the predicted position error.
  2. A centroid enters the fit only if its trailed-PSF fit has S/N ≥ 5.
  3. Fit, then repeat the search once with the new fit's σ_pred (radius max(1 px, 3σ_pred), capped at
     4 px). No further iterations.
- One polynomial in time (degree 1 or 2, chosen by BIC, Huber loss) is fitted to all accepted epochs.
  Forced photometry uses this single fit at every epoch, including those without an accepted centroid.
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
   the object's segment-median flux, and no reference pixel there is saturated.
5. **Single-pixel spike test:** no pixel in the capsule exceeds the trail model (segment-median flux ×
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

- **Range:** ν from 1/T_max to 1/(0.4 h), where T_max is the longest usable span of any one segment of
  the object. The fastest double-peaked light curve searched (0.2 h per cycle) stays above the Nyquist limit
  of the 310 s cadence. Exposure smearing (294 s) reduces amplitudes at the fast end. That is included
  in the injections (§5.2) and amplitudes are reported corrected for it.
- **Step:** 1/(10 T_tot), where T_tot is the full span of the object's usable epochs.

### 4.3 Why periods must fit inside one segment

- Each filter was observed in one contiguous block (2.06 / 4.13 / 4.13 h, with 108 and 114 min gaps).
  A free per-segment offset therefore cannot tell variation slower than a segment from colour.
- **Primary periods:** P ≤ T_max (≤ 4.1 h), i.e. at least one full rotation inside a single segment.
- Longer rotations are reported as lower limits (§6).

### 4.4 Uncertainty and aliases

- **Period uncertainty:** 1σ from 1,000 bootstrap resamplings of the residuals within each segment.
- **Single- versus double-peaked:** the double-peaked solution is quoted. If a one-harmonic fit at ν/2
  is within Δχ² < 9 of it, the object is flagged "P or P/2".
- **Gap aliases:** periodogram peaks within Δχ² < 9 at frequencies separated by the gap aliases
  (≈ 1/(block spacing)) are listed. If one exists, the period is labelled ambiguous.

## 5. False-alarm control and completeness

### 5.1 Null set: constant-flux trails injected into real pixels

- **Per object:** 30 synthetic trails at the object's segment-median flux.
  - Same velocity and the same epochs.
  - Parallel tracks offset ±30, ±50, …, ±310 px perpendicular to the motion (15 on each side). An offset
    whose capsule hits a masked source or the edge is replaced by the next free offset outward.
  - Thirty trails fix each object's error scale to ~±13% (1σ), against ~±22% with ten.
- **Rendering:** the empirical PSF integrated along the trail (10× sub-sampled in time within each
  exposure), with Poisson noise for the added flux.
- Each null trail goes through the identical pipeline, including the astrometric refit (seeded with
  the true track plus the object's old-fit error).
- **Error scale:** per object, the errors are scaled so that the null trails' median reduced χ² under
  the constant model is 1.
- **FAP:** the null maxima Δχ²_max are pooled over all objects (~2,400 null light curves). They are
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
2. **Pixel phase:** the residuals from the null model are regressed on the per-epoch sub-pixel phase of
   the trail's mid-point (sin and cos of 2π × fractional x and y, from the refit track). The period is
   vetoed if that regression is significant (F-test p < 0.01) and the period's FAP rises above 1e-2
   once it is regressed out.
   - A fixed alias-frequency veto was considered and rejected: track curvature moves the alias
     frequency by 1–2 cycles/h within a block (median; up to 10), against a resolution of about
     0.25 cycles/h. The frequencies in `rot_pixel_alias_vetoes.csv` are kept as information only.
3. Five or more of the object's 30 null trails peak within one resolution element of the same
   frequency.
4. **Attitude and background:** the light curve's residuals from the null model correlate with the
   per-exposure guide-star jitter or with the local background (|Pearson r| > 0.5), and the period loses
   significance (FAP > 1e-2) once those are regressed out.
5. **Robustness:** the period is not reproduced (within 3σ) when the fit uses a Huber loss instead of
   least squares.

## 6. Classification of results

| label | requirement |
|---|---|
| **U = 3** | all of §5 passed; ≥ 2 full rotations in the usable data; significant (FAP ≤ 1e-2, at that period ±3σ) in ≥ 2 segments separately, with a phase-consistent joint fit; no ambiguity flags |
| **U = 2** | all of §5 passed; ≥ 1 full rotation in one segment; significant in that segment alone (FAP ≤ 1e-2); ambiguity flags allowed |
| **U = 1** | passes the global FAP and §5.3 items 1–3 only, or rests on a single segment shorter than one rotation |
| **lower limit** | no period passes; in some segment the within-segment trend |β| T_seg exceeds both 3σ and the 99.9th percentile of the same quantity in the object's null trails: "P ≳ T_seg, Δm ≥ observed". Offset changes between segments are not used (confounded with colour) |
| **flat** | none of the above: amplitude upper limit (95%) from the injections |

Only U ≥ 2 counts toward periods and fractions.

## 7. Planned analyses (in order)

1. **Per object:** period, amplitude (peak-to-peak, corrected for smearing), U, flags, and the colour
   offsets F106 − F146 and F158 − F146 from the segment offsets. Colours are reported only for U ≥ 2
   objects, where the light curve has been modelled.
2. **Sizes:** H from the segment-median AB magnitudes, converted to V with the entry's offsets (V − AB =
   +0.15 / +0.27 / +0.12 for F146 / F106 / F158), and the H-G relation with G = 0.15.
   - Distances come from Horizons for the 54 known objects and from the circular-orbit rate relation
     otherwise (with the Δ fix of 2026-12-11).
   - D = 1329 km/√p_V × 10^(−H/5), for p_V = 0.25 and 0.06. Both are always quoted.
3. **Super-fast-rotator candidate:** U ≥ 2, P < 2.2 h, amplitude ≥ 0.1 mag, all of §5 passed, and
   D ≥ 0.3 km even for p_V = 0.25.
   - It must also be significant in two segments. Otherwise it is labelled "single-segment
     super-fast-rotator candidate".
4. **Fast-rotator fraction.**
   - **Definition:** P < 2.2 h with peak-to-peak amplitude ≥ 0.1 mag.
   - **Formula:** f_fast = (Σ_i 1/ε_i) / N_sel. The sum runs over U ≥ 2 fast rotators above the
     amplitude floor. ε_i is the injection efficiency (§5.2) for that object's magnitude, sampling,
     period and amplitude. N_sel counts every object passing the §2 selection rule, whether or not it
     has a period.
   - The denominator is never the number of U ≥ 2 objects: only P ≲ 4 h can reach U ≥ 2, so that
     ratio would be biased high by construction.
   - It is computed in two size bins (D_p25 < 0.3 km and ≥ 0.3 km), with binomial 68% and 95%
     intervals (bootstrap over objects for the weighted sum).
   - It is compared with published distributions (verified references only), applying the same period
     and amplitude cuts to them where the publication allows.
   - The development set is excluded from the fractions. Results are given both with and without the
     six disclosed objects.

## 8. What will not be done

- Nothing is sent to the MPC, the Asteroid Lightcurve Database or the Minor Planet Bulletin, and no
  skydex follow-up is posted, without the user's explicit go-ahead.
- The live entry `roman-ecliptic-stare-asteroids` is not changed without a go-ahead.
- No L1 ramp analysis is done under this pre-registration.

## 9. Stages, data and compute

| stage | what | data |
|---|---|---|
| R0 | this document, `tools/rot_sample.py` (frozen geometry), `tools/rot_controls.py` (SBDB physical parameters) | none (done) |
| R1 | build and debug the pipeline on the development set (K0118, K0047, K0161): reference images, refit, apertures, PSF, injections | 7 detector-blocks, 235 `_cal` files ≈ 50 GB, streamed |
| R2 | null and variable injections on the R1 detector-blocks; check of the error scale and of the FAP fit | same files |
| R3 | **freeze the code** (**frozen 2026-12-11 at commit bbe60d4**: `tools/`, `../_common/romankit`, `pyproject.toml`, `uv.lock` as of that commit), then run on all objects (the 187 of §2; K0182 excluded). A crash after the freeze is fixed, logged in §11, and every stage it could affect is rerun for all objects | 2,160 `_cal` files ≈ 462 GB, streamed one detector-block at a time (≤ 48 files ≈ 10 GB on disk); deleted after use |
| R4 | period search, vetoes, classification | outputs only |
| R5 | completeness injections (§5.2) | run on the cutouts kept from R3; no second download |
| R6 | results note (Phase E, rotation part) | — |

The per-epoch photometry tables, injection tables and periodograms are kept, and so are the small
difference-image cutouts around each object (≈ 150 MB per object, ≈ 27 GB in all), which R5 needs. The
full exposures are not kept. All of it stays under `_work/roman-survey/k2/rot/` (git-ignored).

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
| 2026-12-11 | first committed (78e0299) | — |
| 2026-12-11 | amended before stage R1; no flux had been read. Changes: selection, spans and T_max defined per segment; fixed centroid search rule for the refit; 30 null trails instead of 10; fixed-frequency pixel-phase veto replaced by a sub-pixel-phase regression; lower limits from within-segment trends only; fast-rotator fraction over all selected objects with an amplitude floor and efficiency weights; six disclosed objects kept, with fractions given both ways; SBDB positive-control check (none available) | an independent review of the design before any data were measured; one check found the frozen alias frequencies imprecise (curvature) |
| 2026-12-11 | R1 (development set only): trail model weighted 6s(1−s) along the trail instead of uniformly; amplitude smearing correction uses the matching transfer function 3(sin u − u cos u)/u³ instead of a sinc | L2 slopes come from a straight-line fit to the up-the-ramp reads, which weights light arriving at time τ by τ(T − τ). Measured on development object K0161 (WFI12, block 1): fitted parabolic fraction 1.01 (0.99–1.04); model residual drops from 7.8% to 1.7% of the peak pixel. Centroids are unaffected (symmetric weighting) |
| 2026-12-11 | R1: §3.4 rule 5 (spike test) replaced. Fit the epoch's own flux scale a; reject the epoch if any capsule pixel exceeds a × model by > 6σ, with σ² = σ_pix² + a·M/(gain × t) + (0.05 a M_peak)² | The frozen rule (3× model peak) let cosmic rays through on bright objects: development nulls had heavy-tailed pulls (std 8.7). Two intermediate versions were tried and rejected: a per-pixel model term (0.05 a M), and a 3×3 high-pass. Both rejected 25–75% of the epochs of long trails (K0118, K0047), because the PSF model misses the pre-focus core by 7–16% of the peak (90th percentile). The adopted rule leaves 84/99, 71/90 and 95/96 epochs usable. Usable null pulls have core width 0.93–1.0, with a tail of ≈1% beyond 5σ (small cosmic rays under the threshold), which the null-based FAP includes. Fitting a per epoch absorbs real brightness changes |
| 2026-12-11 | R1: period uncertainty from a moving-block bootstrap (blocks of 6 consecutive epochs within each segment) instead of an iid residual bootstrap | On bright objects the residuals from a two-harmonic model are correlated; the iid bootstrap gave σ_P = 0.005 h for K0161 against 0.026 h from blocks |
| 2026-12-11 | R1: a fractional systematic error floor is added in quadrature to the relative-flux errors of real objects and of variable injections, but not of the constant null trails. The statistical error scale (§5.1) is computed from the nulls without the floor. **Floor = 0.0089**, by the rule stated before the values were computed: the median over the three development objects of the excess fractional scatter after the two-harmonic fit, sqrt(max(0, mean(resid²) − mean(σ²))). The values were 0.0014 (K0047), 0.0089 (K0161) and 0.0206 (K0118) | Injected trails do not feel flat-field or intra-pixel errors, so the nulls calibrate the statistical FAP and the floor charges real objects for systematics. Adding the floor to the nulls as well deflated their Δχ² (null χ²_ν ≈ 0.1), and through the scale factor it cancelled itself |
| 2026-12-11 | R1: the grid peak is refined to the continuous least-squares optimum before uncertainties and checks; the bootstrap peak is interpolated between grid points; the Huber check (§5.3 item 5) compares the Huber and ordinary least-squares optima from the same start, with the Huber scale set to 2 × sqrt(max(1, χ²_ν of the fit)) | The grid step 1/(10 T_tot) ≈ 0.007 cycles/h exceeded the bootstrap σ_ν (≈ 0.0007), so ν0 was quantised. With a fixed Huber scale of 2σ every point of a bright, imperfectly modelled light curve counts as an outlier, so the check tested the model rather than robustness |
| 2026-12-11 | R1 result (development set; the pipeline is not frozen yet) | K0118: P = 2.846 ± 0.005 h, 0.28 mag, U = 3. K0161: P = 3.025 ± 0.005 h, 0.35 mag, U = 3. K0047: P = 3.41 ± 0.27 h, 0.05 mag, U = 2. Null exceedances at FAP 1e-3: 8 of 90 without the floor; the §5.1 threshold rule will be applied to the pooled nulls of the full run |
| 2026-12-11 | **Correction to the previous row.** Its U = 3 labels for K0118 and K0161 were premature | The injections that row relied on counted a factor-2 error (quoted period = half the true rotation) as a recovery. Counted honestly, 39% of U = 3 injections had the wrong period, and every development period sat in the zone where it happened. See the next rows |
| 2026-12-11 | R1: §4.4 rotation period by the double-peaked convention (Harris et al. 2014). Two harmonics at ν0 fit either harmonics 1–2 or 2–4 of the rotation. The rotation frequency is half the frequency of the dominant harmonic: if the smear-corrected first-harmonic amplitude at ν0 exceeds the second, P_rot = 2 P_best, else P_rot = P_best. U = 3 needs P_rot ≤ T_max. Cycle counts use P_rot | With injected shapes that include 3rd and 4th harmonics, the periodogram's choice between ν and 2ν was nearly a coin flip whenever harmonics 1 and 4 were both weak. A significance test of the second harmonic did not help: a real 4th harmonic makes it significant at the wrong frequency. The rule rests on the convention that asteroid light curves are double-peaked; the injections share that assumption, so their error rate is a lower bound for bodies that break it |
| 2026-12-11 | R1: §4.4 text corrected: the "P or P/2" test compares two harmonics at the rotation frequency with one harmonic at twice it (the text said "at ν/2"; the code always tested the doubled frequency) | Text error |
| 2026-12-11 | R1: sixth veto, leave-one-epoch-out: drop the epoch most deviant from the null model and recompute the FAP; a detection whose FAP then exceeds 1e-2 is vetoed (also for U = 1) | All 8 of 90 development nulls with FAP ≤ 1e-3 were made by one epoch (max pull 6.4–17σ; without it FAP 0.015–0.62). The r = 4 veto (§5.3 item 1) already removes all 8, so on the development nulls this veto is redundant; it is kept as a direct guard. It removes no injection that passes the other vetoes. No null gets U ≥ 1 |
| 2026-12-11 | R1: injections now include 3rd and 4th harmonics (a3, b3 ~ N(0, 0.15); a4, b4 ~ N(0, 0.3)). "Recovered" means U ≥ 2 and the quoted rotation period matches the true one (half or double is a failure). ε in §7 uses this definition. Injections with P < 0.4 h (below the search range) are not scored | The earlier definition counted P/2 as a success; half-period errors turn slow rotators into fast ones, which biases the fast-rotator fraction upward |
| 2026-12-11 | R1/R2 result on the development set (300 injections, 282 analysed; not frozen) | Wrong rotation period among U = 3: 7 of 84 (8%); U = 2: 5 of 39 (13%). Fast-rotator claims (U ≥ 2, P_rot < 2.2 h): 94, of which 2 have a true P ≥ 2.2 h. Recovery for AB < 22 with P ≤ T_max: 0.84. Development objects: K0118 P_rot = 2.846 ± 0.005 h, 0.28 mag, U = 3. K0161: light-curve period 3.024 ± 0.005 h, single-peaked, 0.35 mag, U = 1. The rotation would be 6.05 h by the double-peaked convention only; that is longer than a segment, so it is not a primary period (§4.3), and the ± excludes the convention choice. K0047: light-curve period 3.41 h, 0.05 mag, U = 1. Open before the freeze: 2 of 90 nulls get the "lower limit" label |
| 2026-12-11 | R2: every Δχ² < 9 test (§4.4 "P or P/2", gap aliases) uses 9 × max(1, χ²_ν of the object's own fit) | Bright objects are not fitted to the noise (K0118: χ²_ν = 3.9), so their Δχ² differences are inflated by the same factor and a fixed threshold is too easy to pass |
| 2026-12-11 | R2: the one-peak / two-peak decision needs a margin. If the smear-corrected first- and second-harmonic amplitudes differ by < 3σ (from the fit covariance, inflated as above), the result is flagged ambiguous: no U = 3, and it counts as a fast rotator only if the longer reading (2 P_best) is also < 2.2 h | The A1 > A2 rule of the previous rows was a hard cut. On the fresh test set, 9 of 22 wrong-period U ≥ 2 results had a margin < 3σ and are flagged |
| 2026-12-11 | R2: §6 lower limit. The trend significance must exceed max(3, the 99.9th percentile of the trend z of the null trails pooled over all objects), and the trend must be ≥ 0.02 mag. Applied to nulls, the threshold comes from the other objects' nulls (out of sample) | The 99.9th percentile of one object's ~90 null trends is about their maximum, which let ~2% of nulls through (2 of 90). z is comparable across brightness, so pooling is valid. The 0.02 mag floor is above any change in distance or phase within one block (≲ 0.005 mag). Development pool: 240 values, threshold z = 3.73; 0 of 90 nulls get a lower limit |
| 2026-12-11 | R2: ε (§5.2, §7) counts every injection. One that yields fewer than 20 usable epochs is a failure, as N_sel counts every selected object whether or not it has a period. §5.2 injection periods are log-uniform over 0.4–10 h (the search range), shapes have four harmonics, and "recovered" means U ≥ 2 at the true rotation period. The ~1,000 R5 injections run on the cutouts kept from R3 (≈ 6 per object), so R5 needs no second download | Earlier injection tables silently dropped those 18–22 per 300, which inflated ε |
| 2026-12-11 | **R2 test on a fresh injection set** (seeds 2028/2029, not used to design any rule above): 300 injections over 0.4–10 h plus 150 over 2.2–4.4 h on the three development hosts; all 450 counted. Rates with binomial 68% intervals | Nulls: 0 of 90 get any label. Wrong rotation period at U = 3: 1/55 (main), 4/46 (2.2–4.4 h band); together 5/101 = 5% (68%: 3–8%). At U = 2: 17/119 = 14% (11–18%). Slow rotators labelled fast: of 150 injections with true P in 2.2–4.4 h, 4 (2.7%, 68%: 1.4–4.7%) were labelled fast (4/93 = 4.3% of those reaching U ≥ 2). All 4 are U = 3 (ids 1052, 1064, 1122, 1143; peak margins 3.0–7.2σ). Each was fitted as double-peaked at twice the rotation frequency, because the injected 4th harmonic was stronger than the 2nd (see the next row). Recovery at AB < 22 with P ≤ T_max: 0.67–0.89 by amplitude bin; at AB 22–24 it falls to 0.1–0.4 below 0.2 mag. Development objects unchanged: K0118 2.846 ± 0.005 h, U = 3 (margin 12.5σ; "P or P/2" Δχ² 621 against an inflated threshold of 35); K0161 and K0047 U = 1 |
| 2026-12-11 | R2: every wrong period is a shape that breaks the convention. 13% of the injected shapes have harmonic 1, 3 or 4 stronger than harmonic 2. All 22 wrong-period U ≥ 2 results on the fresh set are among them. With convention-respecting shapes only, the error rate is 0/96 at U = 3 and 0/99 at U = 2 (68% upper bounds 1.9% and 1.8%), and slow rotators labelled fast are 0/186. The quoted error and leak rates therefore measure the share of non-double-peaked bodies assumed by the shape prior (σ of a1, a3 and a4), not the pipeline. **Commitment:** §7 reports f_fast both without and with a correction for leaks, and every error rate both over all injections and over convention-respecting ones only | Advisor review: the rates read out the prior |
| 2026-12-11 | R2: the fast-rotator flag on each result applies the §7 amplitude cut (fitted peak-to-peak amplitude ≥ 0.1 mag) | Missing from the code. 3 of the 4 leaks pass it |
| 2026-12-11 | R2 checks (no rule change): (a) variable injections go through the same centroiding and track refit as the real objects; at AB 25–26 the refit fails 15% of the time and the track-precision rule removes 42% of epochs, so these losses are in ε. (b) The single-segment path still runs: K0161 restricted to segment 12:1 gives a single-peaked 3.05 h light curve, U = 1, and all 30 nulls are flat | (a) Raised as a possible gap and checked against the injection tables. (b) 29 objects are single-segment |
| 2026-12-11 | Open caveat, carried into §10: the parabolic trail weighting (6s(1 − s)) was fitted on bright trails only (development objects AB 19.1–19.7). Faint objects use it untested, but a wrong weighting there changes flux by a constant factor per epoch geometry, which the segment offsets absorb | R1 note |
| 2026-12-11 | §9: the R3 row now says how a crash after the freeze is handled. The small difference-image cutouts are kept (≈ 27 GB in all) so that R5 runs without a second download | Two crashes in the injection path today (a missing covariance, a NaN flag), both before any freeze |
| 2026-12-11 | **R3: code frozen at bbe60d4** (no code change since that commit). R3 runs `rot_cutouts.py` on the 187 objects of §2 listed explicitly: `rot_epochs_geometry.csv.gz` also holds K0182, the track the live entry rejected as a static feature, and it is left out. Preflight (S3 listing only, no pixels): all 2,160 `_cal` and 2,160 L4 catalogue keys of the 54 (detector, block) groups exist, 463 GB. A network failure that stops the run is a restart from the per-group `.done` markers, with the temporary folder emptied first, and is logged here; it is not a code change. Cutout compression, if wanted to save disk, waits until after R5 | User's go-ahead for R3, 2026-12-11 |
| 2026-12-11 | **R3 crash after the freeze, fixed (crash policy of §9).** The first group (WFI01, block 0) stopped in `build_psf`: no PSF stamp was accepted, so the median of an empty stack failed. **Cause:** the frozen rule rejected any 31 × 31 px star stamp with one flagged pixel. 0.5–4% of pixels are flagged, scattered across each detector (WFI01: 1.2%), so almost no stamp is clean (0.988⁹⁶¹ ≈ 10⁻⁵). On one block-0 frame per detector the frozen rule kept 0–30 stamps (0 on WFI01, 07 and 10). The R1 PSFs (WFI04, 08, 12, 15) rested on 28–169 stamps over six frames. **Fix** in `tools/rot_cutouts.py` `build_psf`: a stamp is accepted if no flagged pixel lies within r = 4 px and at most 3% of r ≤ 13 px is flagged. Flagged pixels are filled with 0 for the sub-pixel shift, then masked (dilated by 2 px) and skipped in a per-pixel nanmedian. The normalisation uses the filled stamp. Fewer than 20 stamps is now an explicit error. Stamps without flagged pixels are processed exactly as before. **Check on stars only** (no asteroid flux read): 58–139 stamps per frame on all 18 detectors; EE(2 px) 0.728–0.760, against 0.730–0.760 from the frozen rule where it had ≥ 5 stamps. The clean-stamp subset reproduces the frozen PSF to 1e-12. The new PSF differs from the frozen one by 1.8% of the peak where the frozen rule had 30 stamps (WFI04), and by 4–8% where it had 5–11 (noise in the frozen PSF). For the "both methods" reporting, every group also saves the frozen-rule PSF (`psffrozenrule_*.npy`, clean stamps only; not read by pass B) and logs its stamp count. On groups where it has too few stamps the frozen method cannot run, so the comparison is limited to groups where it can. No group had finished when the crash happened, so R3 is rerun from the start: development groups first, as a regression test against R1, then all groups | Post-freeze crash; the user approved the crash policy on 2026-12-11 |
| 2026-12-11 | **Regression of the PSF fix on the development set** (R3 pass A on the 7 development groups, all objects; pass B for K0118, K0047 and K0161 only, into a scratch folder, compared with R1). The frozen-rule stamp counts reproduce R1 exactly (169, 40, 49, 40, 28, 61; 37 for WFI12 block 1), against 651–1,116 with the fix. Usable epochs are unchanged (84/99, 71/90, 95/96), and so are centroids, refit status and the 30 nulls kept per object. Segment flux levels change by 0.997–1.005 (absorbed by the per-segment offsets), and relative per-epoch fluxes by ≤ 0.05% rms, against the 0.89% floor. The R1/R2 development results therefore stand. The remaining 47 groups are then run | Regression check required before running the other groups |
| 2026-12-11 | R3 pass A complete: all 54 groups, all 498 segments of the 187 objects, 18,168 of 18,197 geometric epochs (the other 29 fail the reference rule or the box edge), 20.4 GB of cutouts. PSF stamps per group 366–1,116; the frozen rule alone has ≥ 20 stamps in 43 groups. **New tool `tools/rot_select.py`** implements the §2 selection rule, which had no code until now. Committed before it was run and before any R3 light curve or periodogram existed. Per-epoch S/N = F2 / e2, the r = 2 px flux over its photometric error (empty-sky capsules plus Poisson), before the null-based scale and without the floor. It uses object rows only and no variability. **R4 runs `rot_period.py` on the selected objects only**, so the FAP pool is the selected objects' nulls ("~2,400", §5.1) | The selection rule was pre-registered in words only; the order (select, then analyse) follows §2 |
| 2026-12-11 | **Second R3 crash after the freeze, fixed (crash policy of §9).** Pass B (8 parallel workers) completed 162 of 187 objects. Two workers stopped in the track refit of a null trail (K0157 and K0023), and the 25 objects left in their lists did not run. **Cause:** a singular trailed-PSF fit gave a negative variance, so the centroid had NaN position errors. Its S/N was either NaN or finite. Either way it passed the `S/N < 5` test (a NaN compares false), and `fit_track` failed on the NaN weights. **Fix** in `tools/rot_phot.py` `centroid`: a centroid with a non-finite S/N or position error is rejected. Any such centroid that passed the S/N test always crashed, so the fix changes no object that completed, and the 162 stand. The 25 are rerun with the fixed code. Note on reproducibility: the injection noise of the null trails comes from one random generator per process, so it depends on the order in which a worker processes its objects. The worker lists are in the run logs. Reproducing the K0157 run in isolation drew different noise and did not crash | Post-freeze crash |
| 2026-12-11 | **R4 as run (method as frozen, FAP threshold 1e-3)**, kept untouched as the frozen-method result. §2 selection: 105 of 187 objects. Pooled nulls: 2,923, κ = 1.82. **The §5.1 empirical check fails:** 50 nulls have FAP ≤ 1e-3, against 2.9 expected. The remedy as worded ("raise the threshold until it passes") has no solution if the expectation scales with the threshold: one null has FAP 7e-39, and 5 are still below 1e-6. Null-only diagnostics: the fraction of null FAP ≤ q is 17× expected at q = 1e-3, 5.7× at 1e-2, 2.3× at 0.1 and 1.25× at 0.5. So the max-of-K χ²₄ model is miscalibrated in the bulk, not only in a single-epoch tail. It is worst for the brightest hosts (median S/N > 200: 8% of nulls at ≤ 1e-3). Of the 50 nulls, 43 fail the r = 4 veto and 30 fail the worst-epoch veto; 5 pass all vetoes. End to end, 5 of 2,923 nulls get a period label (4 U = 2, 1 U = 1) and 3 get a lower limit. **Disclosure:** before the check was evaluated, the object label counts (36 flat, 32 U = 1, 17 lower limit, 17 U = 2, 3 U = 3) and the full rows of K0003, K0005 and K0006 (all U ≤ 1 or lower limit) had been printed. No object period was used in what follows. The choice of remedy is put to the user. Pending: a check that the centroid fix (previous row) leaves the 162 objects unchanged, by rerunning the original worker order | §5.1 |
| 2026-12-11 | **Remedy chosen by the user: (B) empirical recalibration of every FAP.** `rot_period.py --empirical-fap`: each parametric FAP p (global, per-segment, r = 4 px, after pixel-phase, after jitter and sky, after dropping the worst epoch) is replaced by (1 + #{pooled null maxima with parametric FAP ≤ p}) / (N + 1), with N = 2,923. Every cut (1e-3, 1e-2) then holds its nominal rate on the nulls; the resolution is 1/2,924 ≈ 3.4e-4. Nulls are scored against the same pool, including themselves (slightly conservative). The empirical CDF is held fixed as it stands: no null is trimmed, κ is not refitted, no veto is changed. **Assumption:** local and segment FAPs, computed with smaller K, follow the same miscalibration as a function of p as the global maxima. **Reported alongside:** (i) the as-frozen run (10⁻³ parametric); (ii) remedy A, the registered literal reading (global cut tightened until ≤ 5 nulls pass: t = 7.9e-7, applied to the as-run rows; the 10⁻² cuts unchanged). R5 uses the same pool. Fixed before the recalibrated run | The user's decision, 2026-12-11 |
| 2026-12-11 | Check of the centroid fix (row above): pass B was rerun with 5548cee in the original 8-worker order (same per-process random draws). The 162 objects of the first run are bit-identical in every numeric column, so they stand as claimed | Closes the pending check |
| 2026-12-11 | **R4 result under remedy B (headline)**, run at baae3e8 with no code change (`r3/period_emp`). **Null check passes:** null FAP ≤ 10⁻³: 1 of 2,923 (2.9 expected); ≤ 10⁻²: 28 (29.2); ≤ 0.1: 291 (292.3); ≤ 0.5: 1,461 (1,461.5). End to end, no null gets a period label and 4 get a lower limit. **Objects (105):** 3 U = 3, 15 U = 2, 25 U = 1 (43 periods), 21 lower limit, 41 flat. Against the as-frozen run (52 periods), 9 lose their period and none gains one. K0003, K0037, K0041, K0173 and K0179 become flat (recalibrated global FAP 1.7e-3 to 1.5e-2). K0042, K0077 and K0120 fail the recalibrated r = 4 veto (local FAP 0.014 to 0.043) and K0162 the global cut (1.4e-3); these four become lower limits (P_rot > T_max in all four). The U = 3 objects are unchanged (K0073, K0118, K0123). **Resolution caveat:** every object that keeps a period has an empirical FAP of 3.4e-4 or 6.8e-4. That is, at most one null beats it, so its significance is bounded by the 2,923-trail pool and not measured beyond it. **Remedy A** (post hoc on the as-frozen rows, global cut 7.9e-7): 48 periods (3 U = 3, 16 U = 2, 29 U = 1), 1 null detection. Its demotions are K0003, K0037, K0041 and K0173; it keeps K0042, K0077, K0120, K0162 and K0179. B is stricter than A because it also recalibrates the 10⁻² veto cuts | R4 complete |
| 2026-12-11 | **Corrections to the previous row.** (1) "Null check passes" overstates it. Each null is ranked against the pool that contains it, so the pooled counts (1, 28, 291, 1,461) hold by construction and test nothing. The informative numbers are end to end: 0 period labels and 4 lower limits on 2,923 nulls. (2) Not-circular check, with each host's nulls scored against the pool without that host. Overall the counts are nominal (29 at ≤ 10⁻² against 29.2), but they depend on host S/N. By tercile of median S/N, ≤ 10⁻² gives 3 against 9.6 expected (S/N 10–19), 2 against 9.9 (20–59) and **24 against 9.7 (67–765)**, and ≤ 0.1 gives 87, 81 and 124 against about 97 each. So B is conservative for faint hosts and about 2.5× anti-conservative for the bright third. 4 hosts carry 13 of the 29 (K0097, K0047, K0068, K0118; S/N 250–765). Read the bright-object U labels and R5's ε with that in mind. The method is not changed. (3) "Stricter because of the veto cuts" is incomplete. B's 10⁻³ global cut allows only one null below an object, and A allows five. So B's effective raw global threshold is set by the two most extreme nulls (7e-39 and 8e-8), and it drops K0162 (2.0e-7) and K0179 (6.7e-7) on the global cut alone. Only K0042, K0077 and K0120 are veto-driven, and they rest on the stated assumption about local FAPs. (4) Under A, the one null detection is checked: K0075 trail 24, U = 2, raw FAP 4.2e-7. The comparison scripts are `r3/cmp_r4.py` and `r3/loho.py` | Corrections to the R4 result row |
| 2026-12-11 | **R5 plan, fixed before it runs (the user's go-ahead, including a bright/faint split).** **Injections:** `rot_inject_params.py` with its defaults (AB 19–26, P log-uniform 0.4–10 h, amplitude 0.05–1.0 mag, four-harmonic shapes), 10 per selected host = 1,050, seed 5031 (not used before), ids 0–1049. This departs from "≈ 6 per object", which counted all 187: `rot_period.py` scores injections only on hosts in its run, and ε applies to the 105 selected objects. **Photometry:** `rot_phot.py --inject-var` in `r3/r5`, which holds copies of the 105 hosts' `phot_*` and `track_*` files (`r3/phot` is untouched). 8 workers split by host, with the lists logged, because the noise generator runs per process. **Scoring:** `rot_period.py` on `r3/r5` with the 105 objects, `--floor 0.0089 --params`, run twice: with `--empirical-fap` (B, into `r5/period_emp`) and without (as frozen, into `r5/period_frozen`). Both must give 2,923 nulls and κ = 1.8233. Their object and null labels are compared with R4; if they differ, R4 stands as logged, only the injection rows are taken from R5, and the difference is reported. **Tabulation:** new `tools/rot_eps.py`, committed with this row before any R5 output exists, and tested on the R2 fresh-set tables, whose numbers it reproduces. It reports ε for schemes B, as frozen, and A (as-frozen rows with U ≥ 1 kept only at global FAP ≤ 7.9e-7). It splits overall and by injection S/N (section 2's quantity, edges at the terciles of the selected objects' S/N: 19.7 and 62.0, plus a "fails §2" bin), host S/N tercile, AB, P and amplitude. It also gives wrong-period and slow-labelled-fast rates over all shapes and over convention-respecting ones, per S/N bin. Every injection counts; one with no photometry is a failure. **ε_i for §7** comes from cell (S/N tercile, P bin [0.4, 1, 2.2, 4.4, 10 h], amplitude bin [0.05, 0.1, 0.2, 0.5, 1.0]) over injections that pass §2. If n < 15 there, amplitudes ≥ 0.1 mag are pooled, then P bins on the same side of 2.2 h; terciles are never pooled. Note that ε measures recovery, not the false-positive excess of bright hosts found with each host left out | R5 |
| 2026-12-12 | **R5 result** (run at 8034617 with no code change; `r3/r5`, logs `r5_*.log`, tables in `r5/eps`). **Photometry:** all 8 workers exited with code 0; 1,021 of 1,050 injections have photometry. The 29 without, plus 31 with < 20 usable epochs, are the 60 "too few epochs" failures. **Consistency:** both scoring runs reproduce R4 exactly (κ = 1.8233315, 2,923 nulls; every object and null row identical to `r3/period` and `r3/period_emp`). **ε (B, headline; frozen; A):** overall 0.387, 0.422, 0.408. By injection S/N bin (B): bright (> 62) 0.554, mid (19.7–62) 0.433, faint (10–19.7) 0.236, fails §2 0.068. As frozen the faint bin is 0.327, so B's cost falls mostly on faint objects. By host tercile, ε is flat (0.37–0.40). By AB (B): 0.55 at 19–21, 0.50–0.51 at 21–23, 0.32 at 23–24, 0.23 at 24–25, 0.05 at 25–26. By P (B): 0.54 (0.4–1 h), 0.59 (1–2.2 h), 0.41 (2.2–4.4 h), 0 of 268 at 4.4–10 h (U ≥ 2 needs P_rot ≤ T_max). **Error rates (B):** wrong period at U = 3: 11/261 (4%) over all shapes, 0/249 for convention-respecting ones. At U = 2: 41/197 (21%) over all shapes, 8/162 (5%) for convention-respecting ones. All 8 of the latter carry the ambiguity flag (peak margin < 3σ), which R2 allows at U = 2. In R2 the convention-respecting U = 2 rate was 0/99. Slow rotators labelled fast: 2/482 over all shapes (1 mid, 1 bright), 0/424 convention-respecting. These rates are the same under all three schemes. **ε_i lookup:** every cell has n ≥ 15. Faint-tercile cells are pooled over amplitudes ≥ 0.1 mag, with the ε as in `eps_cells_B.csv` (P < 1 h 0.54, 1–2.2 h 0.39) | R5 complete |
| 2026-12-12 | **Correction to the R4 result rows.** "43 periods" (B), "52 periods" (as frozen) and "48 periods" (A) counted U = 1. Under §6 only U ≥ 2 counts as a period: **18 under B** (3 U = 3, 15 U = 2), 20 as frozen (3 + 17) and 19 under A (3 + 16). The U = 1 objects (25 / 32 / 29) are reported as U = 1, not as periods | Counting error in the summary |
| 2026-12-12 | **R3 cutouts deleted** (`r3/boxes`, 19 GB) at the user's request, after R5 and before R6, which reads no pixels. The folder also held the per-group PSFs and the frozen-rule PSFs (`psffrozenrule_*.npy`). The "both methods" PSF comparison therefore rests on the development-set regression (§11, the PSF fix) and on the stamp counts in the pass A logs. Any further photometry or injection needs the 463 GB of `_cal` files streamed again | Disk space |
| 2026-12-12 | **R6 plan, fixed before `tools/rot_results.py` is run** (the tool is committed with this row). **Disclosure:** these rules are not blind. The R4 rows were printed for the comparisons above, and K0087, K0123 and K0181 are known to have U ≥ 2 and P_rot < 2.2 h. **Magnitudes:** per filter, the median of F2 × conv (nJy) over the object's usable epochs, all detectors together. This agrees with the published catalogue to a median 0.01 mag per filter (16–84% about ±0.05 to ±0.10). V is the mean over the filters of AB + (0.15, 0.27, 0.12) for (F146, F106, F158). H uses H–G with G = 0.15. r, Δ and phase come from Horizons from Roman (`tools/rot_horizons.py`, mid-stare) for the 54 known objects, and from the Phase B rate relation otherwise. The size scale is checked against SBDB H and the three NEOWISE diameters. **Colours** (U ≥ 2): per-segment levels F_s c_s of the model at P_best, n-weighted per filter. **Fast:** `fast_claim`. A super-fast-rotator candidate (§7.3) is fast, passes all six vetoes and has D_p25 ≥ 0.3 km; it is "single-segment" unless n_seg_sig ≥ 2. **f_fast:** the §7.4 formula per size bin (D_p25 < 0.3 km, ≥ 0.3 km, and all sizes). The development set is excluded, and every number is given with and without the six disclosed objects, for schemes B (headline), as frozen and A, each with its own ε table. ε_i comes from the R5 lookup. A sensitivity version multiplies ε_i per tercile by (fast claim at the exact period) / recovered from the R5 fast injections, because ambiguous recoveries count in ε but not in the numerator. Intervals: Clopper–Pearson on the unweighted count, and a bootstrap over objects for the weighted f. With 0 fast objects, the upper limit is CP95 / ε̄, the mean pooled fast-cell ε of the bin's objects. **Leak correction** (the R2 commitment): f − r_leak (N_sel − n_fast) w̄ / N_sel, where r_leak is R5's slow-labelled-fast rate over injections that pass §2 (all shapes). **Literature comparison (§7.4, verified references only; quotes checked in the papers):** no reference states a P < 2.2 h fraction with an amplitude cut. Chang et al. 2019 (ApJS 241, 6; PS1) give 7 of 876 periods below 2 h (about 1%; their §4.3 says eight), and 1 of 237 (inner belt) and 6 of 193 (mid belt) at 0.3 < D < 2 km. Lo et al. 2020 (AJ 159, 25) give 13 confirmed super-fast rotators among 122 reliable periods (about 11%), and 22 of 122 below 2 h. Neither is debiased or cuts on amplitude. Pravec et al. 2008 (Icarus 197, 497) states no fraction. So f_fast is also computed under the literature definition (P < 2 h, any amplitude; B only) as a secondary result, and the comparison is labelled as differing in definition and in debiasing | R6 |
| 2026-12-12 | **R6 result** in `docs/05_results_rotation.md`, with tables in `outputs/rotation_results/`. One fix was made during the run and committed in 10e93bc: the all-sizes bin had dropped K0157 and K0175, which have no size because they fall outside the rate relation. The rerun used the fix before its commit, which had failed on quoting; the committed code is the code that ran. **Headline (B):** 18 U ≥ 2 periods. One super-fast-rotator candidate: K0123 = 805180, P_rot = 1.813 h, 0.26 mag, U = 3, D_p25 = 0.81 km, peak-count margin 3.5σ. K0181 (0.595 h, U = 2, one segment) has D_p25 = 0.28 km, below the cut. f_fast is 0.030 over all sizes (N = 102), 0.015 at D_p25 ≥ 0.3 km and 0.09 below; each bin rests on one object. The size checks are H − H_SBDB median +0.03 mag, and NEOWISE sizes 14–22% larger than ours | R6 complete |
| 2026-12-12 | **Corrections and additions to the R6 note** (no label or fraction changes). (1) The previous row's NEOWISE wording is reversed: ours are 14–22% smaller, so NEOWISE's are 16–28% larger. The NEOWISE-albedo sizes and the rate-relation scatter (size factor 16–84% 0.82–1.14 against Horizons for 45 known objects) are now printed by `rot_results.py`; rerun, result tables unchanged. (2) K0123: double-peaked is confirmed (A2 0.073 > A1 0.063), and the alternative reading is 3.63 h. The leak context is added: all R2 leaks were U = 3 with 3.0–7.2σ margins, and about 0.4 leaks are expected in its bin (all shapes; 0 for double-peaked ones). Its null figures are added (3 of 30 at raw FAP ≤ 1e-2; 1 at its frequency). (3) K0181 is borderline, not excluded: D_p25 0.23–0.32 km. 4 of its 20 nulls peak at its frequency, one short of the veto. (4) The earlier summary's "5 nulls given a period (as frozen)" counted U = 1: at U ≥ 2 it is 4 | Advisor review |
| 2026-12-12 | **Cross-match plan, fixed before any HF light curve of our objects is looked at** (the user's go-ahead). **Sources:** the Hugging Face release rpinho1/roman-1083-ecl-moving-objects (revision 07a344509baf, CC-BY-4.0: 176 movers with per-exposure Gaia-registered positions and L4-catalogue PSF/Kron photometry), and the skydex entries on Program 1083 as of origin/main 2026-12-12. Those are @Paulhb7 (`roman-1083-tnos-mpc-2026-12-10`), @Alhwyn (`roman-1083-12-unlisted-movers`, `roman-1083-deep-stack-tno-candidates`), Belzedar94 (`roman-1083-13-ultrafaint-tnos`), Varun (`roman-1083-22-faint-kbo-candidates-pixel-stack`) and @hparadiz (`roman-1083-orion-capricornus-tracklets`, Capricornus part). **Position match** (`tools/rot_crossmatch.py`): our track is linear between its published end points; an HF track matches if ≥ 5 of its detections fall in our time span with median separation ≤ 1.0″. The skydex entries are matched by their listed positions and rates; most are TNO candidates (< 1″/h) outside our 1–60″/h sample, which is expected. **Light-curve check of the 18 U ≥ 2 objects on HF photometry.** This is the same exposures with an independent extraction, so it tests our photometry and not the sky. Flux follows HF's rule: PSF below 6″/h, Kron above. Rows with d_stat < 1″ are dropped, each (filter, detector) segment is normalised to its median, segments with < 6 rows are dropped, and errors are rescaled so that the null has χ²_ν = 1. T1: F-test of two harmonics at our P_best. T2: the best period on our grid, compared with P_best, 2 P_best and P_best/2 (tolerance max(3σ, 5%)). **T3, a four-peak test for every fast object (K0123, K0181):** harmonics 1–4 at 1/(2 P_rot) against harmonics 2 and 4 only, with an F-test of the odd harmonics, on our photometry and on HF's. p < 0.01 favours rotation at 2 P_rot, which for K0123 is 3.63 h, not fast. That would be reported as evidence against the candidate; the registered label stays as computed. Nothing is changed in R3–R6 | Cross-match |
| 2026-12-12 | **Cross-match result** (`rot_crossmatch.py` run at 1d3f581; `outputs/rotation_results/crossmatch_*`, `hf_lightcurve_check.csv`). 141 of 187 tracks match HF objects. HF splits or duplicates K0053 (-076/-095) and K0116 (-071/-094), found after the run by checking HF's unmatched objects against all our tracks. **T1:** p < 0.01 for 4 of 17 U ≥ 2 objects, p < 0.05 for 9. **T2:** same period for 5. **K0123:** T1 p = 0.19, not confirmed. **T3 four-peak:** K0123 p = 0.35 (ours) and 0.37 (HF); K0181 0.60 (ours; not in HF). **Post hoc, descriptive** (`r3/hf_noise.py`): HF per-epoch scatter is about 3× ours, so the HF check has little power. The skydex entries of others do not overlap the 187 tracks. Credit is in `docs/01_relation_to_prior_work.md` | Cross-match done |
| 2026-12-12 | **After the cross-match (the user's go-ahead for all four follow-ups).**<br>(1) **HF "duplicates" are splits.** Neither pair shares an exposure, and each pair fits one straight track: -076 + -095 (0.34″ median), -094 + -071 (0.16″ once -071's stray F146 point, 6.8″ off the track, is dropped).<br>(2) **Pixel check of HF -097/-098** (`tools/hf_fast_pixcheck.py`, rule committed in c6499aa before running; log `outputs/rotation_results/hf_fast_pixcheck.log`): -097 real (S/N 7.6 in the 65 exposures HF does not use; controls ≤ 2.3). -098 not shown (6.1 not used, 2.6 in HF's 15; one control 12.1). The 16 GB of `_cal` downloads were deleted.<br>(3) **Count corrected:** 15 of the 18 periods are known objects (not 13).<br>(4) **Published:** `roman-ecliptic-stare-rotation`, macrogrants/skydex#704, merged 08:36 UTC. Its known check: SBDB (no period for the 15), ALCDEF (none for 805180; control Icarus 52 blocks), arXiv (0). The live entry was updated in #705, merged 08:46 UTC: rpinho1's earlier release is acknowledged, and -097/-098 are credited to rpinho1. The branch was pushed to the fork.<br>(5) ALCDEF and MPB drafts are prepared (contact fields and the ALCDEF band left for the submitter). The MPC takes no rotation periods | Follow-ups done |
| 2026-12-14 | **Post-publication correction: one bad epoch removed for three objects** (`tools/rot_badepoch.py`, `outputs/rotation_results/bad_epochs.csv`). An audit found that at detector 10, exposure index 50, the forced position of K0014, K0074 and K0086 is 37.2, 37.9 and 36.6 px off the object's own track, so the R3 photometry there measured empty sky but was kept as usable. A sweep of all 10,575 object epochs (quadratic fit of position per detector and block, residual > 3 px; fluxes not used) finds these three and no other. **Change:** `usable` set to False at that epoch for the three objects and their null trails; R3 selection rerun (same 105 objects, same tercile edges 19.66 and 61.98; only K0014's median S/N moves, 10.83 to 11.0); `rot_period.py` rerun on all 105 at 3f6e27c with no code change, as frozen and under remedy B. **Result (the same under both):** K0074 3.470 ± 0.247 h becomes 3.478 ± 0.010 h (amplitude 0.154 to 0.134 mag, peak margin 2.3σ to 5.2σ; loses "peaks ambiguous" and "P or P/2"); K0086 3.767 ± 0.346 h becomes 3.750 ± 0.023 h (0.187 to 0.100 mag, 1.5σ to 8.2σ; loses "peaks ambiguous"); both stay U = 2. K0014 stays flat. **Other 102 objects:** period, amplitude, label and U identical in both reruns. Their bootstrap errors and empirical FAPs differ in the reruns because `rot_period.py` draws every object's bootstrap from one random stream (seed 7) and κ depends on all objects (as frozen 1.8233 to 1.8249); one veto flag of K0106 (flat either way) flips at its threshold. **What is published:** the three objects' rows from the reruns, every other row and all run-level numbers as first published (`rot_badepoch.py splice`). `rot_results.py` on that gives the same fast-rotator fractions and results text; only the three rows of `rotation_objects.csv` change. **Not blind:** the bad epoch was found from the published light curves, and the old values are kept here | Photometry error found after publication; accuracy of the record |
