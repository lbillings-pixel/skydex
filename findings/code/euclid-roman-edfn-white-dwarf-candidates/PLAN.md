# Euclid -> Roman proper motions: pilot plan (written 2026-12-10, BEFORE any candidate was looked at)

Goal: faint proper-motion objects (ultracool dwarfs incl. Euclid-VIS dropouts, halo stars, white dwarfs) below Gaia's
limit, using Euclid DR1 (2023-09 .. 2025-05, several separate visit-group stacks) as early epochs and Roman commissioning
imaging (2026-10 .. 2026-12) as the late epoch. Literature check 2026-12-10: no Euclid+Roman proper-motion work found;
Euclid DR1 UCD census (arXiv:2611.35138) is spectroscopic (bright), found no new Y dwarfs; Q1 photometric UCD list
(Zerjal+, A&A 711, A37) requires VIS detection; Q1 EDF-N UCD proper motions (arXiv:2503.22559) use AllWISE as 1st epoch.

## Pilot field
Roman program 1042 (CAR-192), the single WFI pointing at RA ~268.15, Dec ~+64.64 (Euclid Deep Field North):
120 x 66 s exposures, F062/F146/F184, 10 nights 2026-10-24 .. 12-06. Program 1096 (259 x 60 s F184, same pointing,
taken during an MPA cooldown) is held back; if used, it is calibrated and checked separately.
Expansion (EDF-S program 1062, wide fields 1089/1009/1060/1061/1023) only if the pilot's error floor supports it.

## Data
- Roman: L4 per-exposure catalogues, column subset only (HTTP range reads), PSF-fit pixel positions x_psf, y_psf.
- Euclid: DR1 MER FINAL-CAT per-stack catalogues from s3://nasa-irsa-euclid-dr1 for the tiles under the pointing;
  each stack's epoch window from its product XML (ObservationIdList, First/Last/Reference MJD).
  Downloaded FITS are reduced to the needed columns and deleted.

## Astrometry
1. Reference frame: compact galaxies (Euclid point_like_prob < 0.1, not spurious, det_quality_flag == 0, S/N > 20),
   so proper motions are relative to an extragalactic frame. Stars are excluded from every frame fit.
2. Each Roman exposure x detector: cubic polynomial (x_psf, y_psf) -> tangent plane fitted to the reference galaxies,
   iterative 3-sigma clipping. Same for each Euclid stack against the Euclid deep stack (re-anchoring the epochs).
3. Positions per object per epoch; proper motion = weighted linear fit over all epochs; also a Euclid-only fit.
4. Error model: empirical, from galaxies (true PM = 0) in magnitude bins; reported errors are inflated to match.

## Known-object test and error floor
Gaia DR3 stars in the field with Gaia proper motions, in the magnitude window unsaturated in both Roman and Euclid
(check saturation flags first). Report the scatter of (ours - Gaia). Separately measure precision for Euclid sources
not detected in VIS (NIR-detected positions), which is where T/Y dwarfs sit.

## Candidate rule (fixed now)
- Point-like (Euclid point_like_prob > 0.5 OR VIS-undetected and compact in Roman), not spurious, clean flags.
- |PM| / sigma >= 5 using the empirical errors, and |PM| >= 3 x the galaxy-based floor at that magnitude.
- Detected on >= 2 separate Roman nights (rules out Roman transients/artefacts).
- If the Euclid-only PM has significance >= 3, its direction must agree with the full fit within 3 sigma;
  candidates without an independent Euclid-only motion stay "weak".
- High-motion branch (no Euclid counterpart within 0.3"): pair with unmatched Euclid point sources within
  2"/yr x baseline, requiring Roman F146/F184 vs Euclid J/H flux agreement within 1 mag and Euclid-internal motion
  consistent with the pair. Chance-pair control: rerun with Roman positions shifted by 30" (several directions).
- Exclusions: Roman single-night sources, deblending differences (nn_distance < 1" in either catalogue), solar-system
  objects (the field is at ecliptic latitude ~+87 deg; checked with SkyBoT anyway for any survivor).

## Classes reported
Ultracool dwarf candidates (red VIS-Y/J, F062-F146), VIS-dropout movers (T/Y candidates), high reduced-PM halo stars,
blue high-PM white dwarf candidates. Each with PM, Euclid-only PM, photometry, and a known-object check:
SIMBAD, Gaia DR3, CatWISE2020, Zerjal+ Q1 table, Mohandasan+ table, DR1 UCD census tables if public, UltracoolSheet.

## Recall
Catalogue-level injections: shift the Roman positions of random real point sources/galaxies by a known motion
(PM 20-1000 mas/yr, random direction) across magnitudes; rerun selection; report recall vs PM and magnitude.
A null result is publishable with this recall.

## Amendment 1 (2026-12-10, after the chance-alignment CONTROL, before inspecting any real candidate)
The shifted-Roman controls (30" E and 30" N) produced ~2,500 chance tracks with >= 6 Euclid stacks at v >= 0.5"/yr:
Euclid's 26 stacks fall in clumps of 4-6 within ~1 week, so one stationary background object satisfies every stack of a
clump with nearly the same implied velocity. Counting stacks is therefore not counting independent epochs.
New high-motion criteria (replacing "n stacks"):
- inlier Euclid detections fall in >= 4 distinct 30-day windows and span >= 1.0 yr;
- the Euclid-only velocity (inliers alone, no Roman) agrees with the track velocity within 0.1"/yr per axis,
  and the Euclid-only displacement over the inlier span is >= 0.3" (motion seen inside Euclid itself);
- thresholds are fixed by requiring ZERO survivors in the shifted controls (four shift directions).
Results so far (pilot, before candidates): calibration rms 11-12 mas (Euclid stacks vs reference, galaxies), 11-17 mas
per Roman frame; Gaia DR3 test, 477 stars G 17-21: scatter 1.7-3.4 mas/yr, offset -1 to -3.7 mas/yr (magnitude dependent),
our formal errors low by ~1.5x -> empirical error = sqrt((1.5 sigma_formal)^2 + 3^2) mas/yr.

## Amendment 2 (2026-12-10, thresholds fixed on the four shifted controls only; real tracks not yet inspected)
Final high-motion rule (all required): >= 5 distinct 30-day Euclid windows; inlier span >= 1.0 yr; Euclid-only velocity
within 0.1"/yr of the track per axis; Euclid-only displacement >= 0.3"; point-like (Euclid median point_like_prob > 0.5,
OR VIS-detected in < 20% of inlier epochs, i.e. a VIS dropout); flux agreement |F146 - J_E| < 1 mag (or |F184 - H_E| < 1
when F146 is missing); Roman >= 5 detections on >= 2 nights. Survivors in controls (30" E, N, W, S): 0, 0, 0, 0.
With >= 4 windows instead of 5, one control survivor remained (point-like, n_win 4), so 5 is the threshold.

## Amendment 3 (2026-12-10): VIS-dropout route has no discriminating power in the pilot
Measured on all VIS-undetected objects (visfrac < 0.2, J 23-26.5): PM scatter 14-19 mas/yr per axis vs formal 4-6.
Roman-EXTENDED VIS-dropouts (galaxies, cannot move) show fast "movers" at the same or higher rate than Roman-compact ones
(PM > 80 mas/yr with agreeing >= 3 sigma Euclid-only motion: 1.17% of 2,216 extended vs 0.48% of 842 compact).
So no VIS-dropout candidate is credible in this pilot; the standard-branch candidate list is restricted to VIS-detected
point sources (Euclid median point_like_prob > 0.5, VIS-detected in >= 80% of epochs). Reported as a limitation.

## Amendment 4 (2026-12-10) - POST-INSPECTION. Everything below was decided after candidate tables had been printed.
Labelled so a reader can discount it. Amendment 3 retires the VIS-dropout clause of Amendment 2 ("OR VIS-detected in < 20%").
Checks done after inspection (advisor review):
- Euclid stacks are independent: the 10 deep and 16 single stacks share no observation IDs (eu/ecat obs column).
- Five-parameter fit (position, PM, parallax; tools/eu_plx.py). Field is ~2 deg from the ecliptic pole -> parallax circle.
  Gaia stars G 17-21: PM offset vs Gaia persists (-0.5 to -2.1 mas/yr) and is also present in the Euclid-only fit -> Euclid-side.
  17 WISE-colour AGN (true PM 0) show the same offset (-1.4 to -2.0 mas/yr) -> a point-source vs galaxy systematic, not Gaia.
  Parallax: point sources' empirical scatter ~2.7 mas (formal 1.0-1.5); Gaia z-scatter 1.1-2.1.
- rchi from the linear fit would reject nearby stars (parallax circle not modelled). Any fit-quality cut uses rchi5 (5-param).
- Zero-motion control for faint point sources (tools/eu_agn.py): only 17 AGN (W2 < 17) match point-like objects; 0 pass the
  rule. Too few to give a rate. Galaxy control (+rchi<3) passes 0.9-3.9%, similar to or above the point-like pass rate at
  VIS >= 23 -> no VIS >= 23 standard-branch selection is a candidate on current evidence.
- The flux-agreement cut is a morphology filter for galaxies, NOT a false-positive control; not used as one.
- High-motion recall (tools/eu_inject.py + eu_recall.py, 1500 injections 0.05-2"/yr): 0 below 0.15"/yr (by design,
  dispE >= 0.3"), 12% at 0.15-0.2, ~47-50% at >= 0.2"/yr overall; losses are coverage (Euclid span < 1 yr at that position:
  188 of 570 correct tracks) and Roman detection counts; where coverage qualifies, ~99% (377/382 at >= 0.3"/yr).
  Effective high-motion area 0.141 deg2; standard area 0.208 deg2 (tools/eu_area.py).
- Note: a printed "VIS-J > 2.5 ... 85" line in the session was a coding slip (counted every row); no such number is used.

## Amendment 5 (2026-12-10) - FROZEN before any processing of tile 102158273 (blind confirmation).
Tile 102158272's lists are post-inspection; tile 102158273 (centre 269.163, +64.612) is the blind test. No rule below may be
changed after tile 273's targets are printed. Same code (tools/run_pilot.sh with the tile's dirs/centre, eu_std2.py,
eu_wd.py, eu_select.py); k, galaxy floor and parallax zero-point/inflation re-derived per tile by the same procedure.
Roman quality: drop DO_NOT_USE only. Euclid in eu_hpm: det_quality_flag == 0 (unchanged from 272).
Standard branch: targets = Euclid point-like (plp > 0.5), VIS-detected >= 80% of epochs, Roman rext < 0.5, Roman rnn >= 1";
rule = |PM5|/sigma_eff >= 5 (sigma_eff = sqrt((k sigma)^2 + 3^2)); |PM5| >= 3 x galaxy floor; Roman >= 2 nights;
Euclid-only PM >= 3 sigma_eff and within 3 sigma per axis; rchi5 < 3.
High-motion branch: eu_select.py unchanged (incl. the VIS-dropout clause), zero-survivor controls at 30" E/N/W/S.
White-dwarf tiers (blue = VIS - J_E < 0.5): "strict" = selected and M_min > 10 (eu_wd.py bound test, 600 km/s, 3-sigma PM
lower limit); "probable" = 8 < M_min <= 10. Parallax test: stacked parallax of selected blue movers minus stacked parallax
of non-selected blue targets (VIS 21-25.5) must be > 0.
Dedupe: tile-273 objects within 2" of any tile-272 paired object are dropped from the confirmation counts.
PREDICTIONS from tile 272 (standard area 0.215 deg2): selected 96 -> ~450 per deg2; no-Gaia-PM 56 -> ~260 per deg2;
blue selected 10 -> ~47 per deg2; strict WD tier 2 -> ~9 per deg2; blue parallax excess +2.0 +- 0.7 mas;
high-motion survivors 0 (control false-alarm rate 1/4 per search). Consistency = counts within Poisson 2 sigma of
prediction x tile-273 area; blue parallax excess > 0.

## Result of the blind test on tile 102158273 (frozen Amendment 5; run 2026-12-10)
Roman covers 102 frames -> standard area 0.093 deg2, high-motion area 0.082 deg2. No objects shared with tile 272.
- High-motion: 0 survivors in data; controls 0/4. (Tile 272 on the final pipeline: 0 in data; controls 1/4, a VIS dropout.)
- Standard: selected 67 vs predicted ~42 -> OUTSIDE 2 sigma. Cause (diagnostic only, rule not changed): galaxy floor at
  VIS < 21 is set by < 30 bright galaxies per tile (273: 5.8, 272: 8.8 mas/yr); with 272's floor, 273 would select 48.
  33 of the 67 have Gaia PMs and all agree (max |diff| 8.7 mas/yr) -> the excess is real movers, not false positives.
  No-Gaia-PM 34 vs predicted ~24 (2.0 sigma). Blue movers 5 (3 without Gaia PM) vs ~4.4. Strict WD tier 0 vs ~0.8.
  Blue parallax excess +2.5 +- 1.35 mas (> 0, as required).
- Positive control: Gaia WD (G 18.18, plx 8.06) recovered: our PM 36.7 vs Gaia 40.3 mas/yr, parallax 9.3 +- 2.6 vs 8.06.
  [SUPERSEDED 2026-12-10: this star has BP-RP 3.36 - an M dwarf with a saturated NISP J, not a white dwarf. It remains a
  valid known-mover recovery, but there is no white-dwarf positive control; see "Checks added while drafting".]
- Combined blue parallax excess (272 + 273): +2.1 +- 0.65 mas (inverse-variance of +2.04 +- 0.74 and +2.49 +- 1.35).
Lesson for later tiles: set the galaxy floor at VIS < 21 from pooled tiles (or a fixed minimum) - a new amendment, before use.

## Checks after the blind test (2026-12-10, advisor review; tools/eu_checks.py, eu_recall.py, eu_inject.py dropout pool)
- Parallax zero-point depends on colour (Gaia stars G 19-21, both tiles): ours - Gaia = -1.39 (VIS-J < 0.5), -0.94 (0.5-0.8),
  +0.03 (0.8-1.0), +1.47 (1.0-1.5), +3.06 (1.5-2.0) mas. Linear fit over -1 < VIS-J < 1.2: -2.04 + 2.28 (VIS-J) mas.
  Applied per object, it brings the non-selected blue targets (VIS 21-25.5, n 447; mostly QSOs/compact galaxies, true
  parallax ~0) to -0.03 +- 0.12 mas -> correction validated at faint magnitudes, independently of the movers.
  The 12 blue movers (VIS 21.6-25.0, none with Gaia PM): +2.63 +- 0.64 mas (inverse-variance, empirical errors).
  This supersedes the "+2.1 +- 0.65 excess vs blue control" (that assumed the QSO-dominated control's offset).
- H_VIS envelope of non-degenerate Gaia stars (parallax/error > 5, M_G < 10) in our photometry: max 15.1 (VIS-J < 0),
  14.5 (0-0.5). Blue movers: H_VIS 15.6-21.0 and 14.0-22.0 (the 14.0 one has a Gaia PM).
- Euclid-only >= 5 sigma: 67/96 (272), 47/67 (273); all pass 3 sigma by rule -> mostly a Euclid multi-epoch measurement,
  Roman adding the last epoch (needed for ~30% of the selections at 5 sigma).
- High-motion recall inside the effective area, |v| >= 0.3"/yr: tile 272 62-69% (VIS 23-26: 82-94%; 17-21: 39%);
  tile 273 36-42% (Roman median 5 detections per object vs 7). VIS dropouts (tile 272, pool 587): 63-66%.
- NED (IPAC): no object within 3" of any of the 12 blue movers. CDS (SIMBAD, VizieR) unreachable all evening.
- Program 1096 (259+137 F184 exposures, 2026-11-28/29) also covers tiles 272/584 -> optional extension (one more night,
  more area on 584). EDF-S (1062) tiles span only 0.5 yr in DR1 -> would need a different, Roman-led rule.

## Parallax robustness (tools/eu_plxtests.py; both tiles; supersedes the +2.63 figure)
- Linear zero-point over-corrects the bluest control (VIS-J < 0: +0.94 +- 0.28) -> not used. Flat blue end (median of
  Gaia stars VIS-J < 0.5) and piecewise (through Gaia bin medians): control slices -0.10 to -0.47; movers +1.88 +- 0.64
  (flat) / +1.84 +- 0.64 (piecewise) mas, n 12.
- 20000 VIS-matched 12-object control subsets: mean -0.21 / -0.31, sd 0.40; none reaches the movers' value.
- Per tile (flat): 272 +1.84 +- 0.73 (post-inspection), 273 +2.02 +- 1.33 (blind). Euclid-only parallax (no Roman):
  movers +1.92 +- 0.63 vs control -0.26 +- 0.12.
- Injections at 20-30 mas/yr: selected +0.59 +- 0.17 vs non-selected +0.82 +- 0.22 -> selection does not raise parallax.
- Photometry: at 1.9 mas the movers have M_VIS ~14 (13-16 over their magnitudes): cool-WD territory, 7+ mag fainter than
  subdwarfs of that colour. [Corrected the same day: the "2 true Gaia WDs" were one white dwarf (G 17.34, saturated in VIS) and one
  M dwarf with a saturated NISP J; there is no white-dwarf anchor in our photometry. Section 5 of eu_plxtests.py now cuts BP-RP < 1.0.]
- Individual parallaxes are NOT usable (colour term ~4.5 mas from blue to red; std_char.csv plx_c uses a global zero-point).

## Checks added while drafting the entry (2026-12-10; all after both tiles were analysed; none changed the rule)
- White-dwarf positive control (eu_wdctl.py): the only Gaia white dwarf in the area (DR3 1440758225532172032, G 17.34) is
  saturated in VIS; reduced chi2 53, PM 14.1 vs Gaia 10.1 mas/yr; the rule rejects it. The object quoted earlier as a
  "Gaia white dwarf" control (G 18.17, plx 8.06) has BP-RP 3.36: an M dwarf whose NISP J is saturated (spurious VIS-J < 0).
  So there is NO white-dwarf positive control.
- Stellar false positives (eu_gaianull.py): Gaia PM subtracted from ours -> 1607 stationary-equivalent point sources;
  25 exceed 5 sigma_eff raw, 0 pass the full rule (95% UL 0.19%).
- Parallax scale (eu_plxscale.py): 54 unsaturated Gaia stars at 1-6 mas, ours (piecewise colour zero-point) =
  1.15 +- 0.20 x Gaia - 0.50 +- 0.49. All red (VIS-J 0.8-2.2): blue-star scale untested.
- Gaia DR4 (eu_gaia4.py): none of the 12 within 1"; 78/79 movers with DR4 PM agree (the exception's DR4 match is a G 19.5
  neighbour 0.92" away); 5 movers without DR3 PM have DR4 PMs that agree (DR4 flags them unreliable_astrometry).
- Close neighbours (eu_nbr.py; brighter Roman object 0.8-2"): faint targets with one at 1.0-1.5" selected 2/38 vs 76/4349
  without; flagged, not removed. One is candidate 12 (VIS 24.97, strict tier; neighbour 0.9 mag brighter at 1.14").
- RPM envelope (eu_envelope.py): 262 of the 263 Gaia reference stars with VIS-J < 0.5 are brighter than VIS 18.5
  (saturated); with VIS-J required to match BP-RP, none is left at VIS-J < 0 and 1 at 0-0.5. The envelope argument is
  dropped; the bound test carries it. VIS-J 0.5 ~ BP-RP 1.1 for unsaturated stars.
- Candidate 7's 0.37" Roman "neighbour" (eu_split.py): 57 detections in 57 exposures, never both clusters in one exposure,
  same magnitude -> a split cluster of the target; the 52-detection cluster fed the fit.
- Independent earlier epoch (eu_ls.py, Legacy Surveys DR9 north tractor, ~2015-2019, non-Gaia-fixed compact sources):
  red movers without Gaia 62/69 displaced along -PM at > 3 sigma (median implied dt 6.8 yr, no perpendicular > 3 sigma);
  blue candidates: 8 at > 3 sigma, #8 at 2.9; #6 blended in LS (EXP source 0.64"), #11 not detected, #12's LS match
  is its brighter neighbour. Added after the rule; no tuned parameters.
- SIMBAD/VizieR: CDS 404, CfA SIMBAD 504, VizieR mirrors (CfA, IUCAA, NAOJ, China-VO, INASAN, IDIA) no answer.
