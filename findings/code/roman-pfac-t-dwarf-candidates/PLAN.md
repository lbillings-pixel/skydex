# PFAC deep field (Roman program 1084): distant T dwarfs by colour -- pre-registered plan

Written 2026-12-10 BEFORE any candidate (or the T-box region of any colour plot) was looked at. Everything below that
is marked FROZEN is applied unchanged; any later change is logged as an amendment with its date and reason, and labelled
post-inspection if made after candidates were seen.

## Goal and why here
Find T dwarfs (and especially T4-T9, methane dwarfs) at ~0.3-1.5 kpc in the deepest public Roman field, the PFAC deep field
(program 1084, RA 264.4, Dec +73.1, l = 104.1, b = +31.2). At these distances many would belong to the thick disk. Distant T
dwarfs so far come from HST/WFC3 parallels (Aganze et al. 2022: T dwarfs to ~400-800 pc) and JWST deep fields; nobody has
searched Roman data for them (Skydex: PFAC entries are transients only; scope-ml works the time-series fields).

## Data
- 1084 per-visit skycell catalogues (L4 `r01084_p_v<visit>_<skycell>_<filter>_cat.parquet`), 74 visits, Oct 1 - Dec 7.
  Footer table: `pf/footers.csv` (`tools/pf_footers.py`). F087 has ONE visit (Oct 14; the Dec 6 F087 visit has no
  catalogues), F106 two dates, F129 four, F158 nine, F184 eight. No F062/F146/F213.
- Sample area: the 191 skycells with catalogues in all five bands (`pf/cells5.txt`), restricted further to 15" sky squares
  holding detections in every band ("five-band area", `pf_calib.py`). F087 is required because a very red F087 - F129 is
  what separates T dwarfs from extreme emission-line galaxies at z ~ 1-2.
- Columns fetched by range reads (`tools/pf_fetch.py` -> `pf/cat/`), merged per skycell (`tools/pf_merge.py`):
  friends-of-friends 0.10", per-visit zero-point ties per filter (median offset of bright compact unflagged sources; test
  cell: offsets within +-0.03 mag), inverse-variance mean PSF flux per band, chi2 of the visits, F158 shape medians.
- Error model (`tools/pf_calib.py`, from repeat visits, leave-one-out residuals): sigma^2 = (k e)^2 + (floor f)^2 per
  band; test (25 cells): k = 1.06-1.09, floor 1.7-3.1%. F087 has one visit and borrows F106's k and floor (stated).
- Photometry: AB = 31.4 - 2.5 log10(f / nJy).

## Templates (FROZEN inputs)
- Roman filter curves and SpeX prism spectra: SPLAT (github.com/aburgasser/splat) resources. Standards M0-T9
  (`tools/pf_templates.py` -> `pf/templates.csv`) and 363 library spectra M7-T9 (`tools/pf_library.py` ->
  `pf/library_colours.csv`; 224 field, 79 young, 55 binary, 5 subdwarf).
- Cross-check: our F106-F129 and F129-F158 agree with the independent field polynomials of arXiv 2612.08216 (Table 7) to
  ~0.1 mag at every subtype; their subdwarf polynomials give F106 - F129 = 0.29-0.40 for sdT0-sdT9 (hence the 0.25 cut).
- Field T4-T9 library (5-95%): F087-F106 1.91-2.50, F106-F129 0.46-0.64, F129-F158 -0.51 to -0.03, F158-F184 -0.93 to -0.36.
- Absolute magnitude: Dupuy & Liu 2012 MKO J(SpT) (SPLAT coefficients, rms 0.39 mag) + synthetic F129 - MKO J.

## Stage 1 rule (catalogue level) -- FROZEN (`pf/rule.json`)
A deduplicated source in the five-band area passes if ALL hold:
- Q1 no warning flag in any detection; psf_flags == 0 (max over visits) in F129, F158, F184.
- Q2 detected in F158 in >= 2 visits on >= 2 dates; detected in F129 and F184 (>= 1 visit each).
- Q3 S/N (with the error model) >= 10 in F129, F158 and F184.
- Q4 0.08" <= median F158 fluxfrac_radius_50 <= 0.17" (excludes sub-PSF artefacts, r50 0.04-0.06" clump seen in the
  test cell, and clearly extended sources; point-source locus is 0.12-0.14" at F158 < 24).
- Q5 constancy: chi2 of the visits about the mean, with the error model, has p >= 0.001 in each of F129, F158, F184 that has
  >= 2 visits (the colours are not simultaneous, so variables and transients are removed, not classified).
- C1 F129 - F158 <= 0.00
- C2 F158 - F184 <= -0.30
- C3 if detected in F106 (catalogue, S/N >= 5): F106 - F129 >= 0.25
- C4 if detected in F087 (catalogue, S/N >= 5): F087 - F129 >= 2.00
A missing F087/F106 row is NO information (not a limit); those are settled in stage 2.

## Stage 2 (stage-1 passes only) -- FROZEN
1. Forced photometry in F087 and F106 (and F129/F158/F184 as a check against the catalogue) on stamps range-cut from the
   L3 coadds (as `tools/o3_rcut.py`), PSF-weighted at the catalogue position, background from an annulus, errors from the
   ERR array scaled by the error model's k, verified on nearby catalogue stars in the same stamp.
2. Final colour rule: F087 - F129 >= 2.00, using the measured F087 if S/N >= 3, otherwise the 2-sigma upper limit on the
   F087 flux (the lower limit on F087 - F129 must be >= 2.00); F106 - F129 >= 0.25 (measured, S/N >= 3) or the 2-sigma
   limit consistent with >= 0.25.
3. Pre-listed vetoes on stamps (each named in the output): (a) on a diffraction spike or within 3" of a star with
   F158 < 18; (b) within 0.5" of another source of comparable flux (blend); (c) on a visible galaxy's disk or within its
   segment (a compact knot of a galaxy); (d) at a stamp edge or masked region; (e) within 1" of a published PFAC transient
   (Skydex roman-pfac-sn-r1, roman-pfac-sn149014, roman-1084-at2026amwd).
4. Per-visit check: the F158 and F184 fluxes of each visit are shown; no single visit may carry the detection.
5. Known-object checks (coordinates only): SIMBAD and VizieR (CfA mirrors if CDS is down), Gaia DR3, CatWISE2020/unWISE
   and Legacy Surveys DR10 for the brightest; any match is reported.

## Classification and distances
Photometric subtype: the library spectrum (field + subdwarf) with the lowest chi2 over the four colours, uncertainty from
the spread of library spectra within delta chi2 < 2.3; distance from M_F129(subtype) with 0.39 mag rms (Dupuy & Liu) added
in quadrature; Z = d sin b + 27 pc. Thin vs thick disk is NOT claimed from position alone.

## Controls and gates -- FROZEN
- Recall: `tools/pf_recall.py` (library T dwarfs at F129 22-28, errors drawn from real sources at the same magnitude).
  Not simulated: Q1, Q4, Q5 and stage-2 vetoes; their pass rate on bright point sources (Gaia stars and F158 < 23 sources
  on the point-source locus) is quoted.
- Expected count: Kirkpatrick et al. 2021 Table 15 densities x Aganze et al. 2022 disk model (T-dwarf H = 175 +149/-56 pc,
  thick disk 12% / 5%, H_thick 900 pc; halo omitted) x recall. Test-run (25 cells, 0.30 deg2 assumed): 32 T4-T9 passing
  stage 1 (range 15-60).
- Contamination by noise: degrade bright compact sources (S/N >= 50 in all five bands; their measured colours taken as
  true) to the stage-1 magnitude distribution, add noise from the error model, count how many land in the box, scale to
  the number of stage-1-quality sources; and the same with galaxies (r50 > 0.17") to show the box's leakage.
- Gate: if the stage-2 yield exceeds 3x the upper end of the expected range, the sample is called contaminated and no
  per-object claim is made without further evidence; if it is far below the lower end, recall or the model is questioned.
  Either outcome is reported.

## Amendments (all 2026-12-10, PRE-INSPECTION: no candidate or T-box region seen; from the advisor's review of the frozen plan)
- A1 Flagged detections (psf_flags != 0 or warning_flags != 0; bit meanings are not documented in the catalogue
  metadata) are DROPPED BEFORE AVERAGING in `pf_merge.py` instead of vetoing the source (a max over ~20 F158 visits at
  3.7% flagged per detection would veto about half of all sources). Q1 is thereby replaced.
- A2 Q5 uses chi2 recomputed from the detections with the error model (not the raw-error chi2 stored by the merge). Its
  pass rate on all Q2+Q3 sources (no colour cut), by F158 magnitude and number of F158 visits, is measured and folded into
  the expected count, because k comes from a MAD and says nothing about the tails.
- A3 Q4: the upper bound r50 <= 0.17" applies only at F158 < 24 (the point-source locus is distinct only to ~24); the
  lower bound 0.08" applies at all magnitudes (test: the sub-PSF clump is 8.0% of all sources, 1.6% after Q2, 0.36% after
  Q2+Q3, so it is almost entirely single-visit junk; the bound removes the rest at negligible cost).
- A4 Box zero-points vs data (`tools/pf_locus.py`; pre-declared: an offset > 0.03 mag is applied). Test cells (1,138
  bright point sources with F087-F106 in the M1-M8 template range): F129-F158 +0.002, F158-F184 +0.021 (both < 0.03: no
  change), F106-F129 at fixed F087-F106 -0.10 (data bluer; metallicity accounts for <= 0.04 per the arXiv 2612.08216
  subdwarf polynomials; ice loss in the blue filters is a plausible cause; which of F087/F106/F129 carries it cannot be
  told from M dwarfs). Applied so as not to lose recall: C3 F106-F129 >= 0.15 (was 0.25) and C4 / stage-2 F087-F129 >= 1.90
  (was 2.00). To be re-measured on the full 191 cells before the run; the final values are recorded here.
- A5 Stage 2 re-evaluates C1 and C2 on forced photometry from every covering visit (all F129, F184 visits, and the deepest
  F158 visits), and requires the F129 visits to agree (chi2 p >= 0.001), because the catalogue mean uses only the visits that
  detected the source and a single high F129 visit is exactly what enters C1.
- A6 Expected-count bracket widened: thick-disk fraction 0, 5 and 12% (thick disk alone was about half the T5 count at
  H = 175 pc), H = 119/175/324 pc.
- A7 The gate compares the STAGE-1 count with the stage-1 expectation. Stage-2 losses from F087 depth (single visit,
  874-3081 s per cell) are reported separately, not gated.
- A8 Contamination control uses bright sources with S/N >= 50 (raw catalogue errors) in F129, F158 and F184 only, so that
  sources weak in F087 (late M, L, red compact galaxies) are included.

## Amendment A9 (2026-12-10 local / 2026-12-11 UTC, PRE-INSPECTION: pf_select has not been run on any data)
Found after the full download: the five-band cells are single-version by romancal release. 111 cells come from
romancal 1.2.0 and 80 from 1.0.2/1.0.3 (1.0.x catalogues lack det_significance, which is why they first failed to
download). The same compact sources measured in overlapping cells (`tools/pf_vercross.py` -> `pf/vercross.txt`,
`tools/pf_vercross2.py` -> `pf/vercross2.txt`; S/N > 30, r50 < 0.15", within 0.1"):

| band | m(1.0.x) - m(1.2.0) | spread over cell pairs (MAD) | same-version cell pairs (MAD) |
|---|---|---|---|
| F087 | -0.153 | 0.052 | 0.003-0.005 |
| F106 | -0.115 | 0.051 | 0.004-0.005 |
| F129 | -0.243 | 0.033 | 0.004-0.006 |
| F158 | -0.216 | 0.037 | 0.013-0.021 |
| F184 | -0.201 | 0.047 | 0.005-0.012 |

So F106-F129 differs by +0.13 between versions, and the version offset varies by 0.03-0.05 per band from place to
place, which is as large as the box margins. Decisions, made on pipeline metadata only, before any selection:
- Primary sample = romancal 1.2.0 catalogues only (`pf_merge.py` with PF_VERSION=1.2, per skycell/visit/filter ->
  `pf/merged12`): 111 cells, no 1.2.0 cell had another-version catalogue to drop. All earlier checks (error model,
  depths, A4 test, recall trial, control star) were made on 1.2.0 cells.
- The 80 romancal-1.0.x cells are LEFT OUT of this search (listed under "left out"). They are not revisited after the
  primary yield is seen; a later run on them would need its own calibration, locus offsets, expected count and gate,
  and is not part of this plan.
- A4 is finalised on the primary cells; `pf_locus.py` is also run once on the 1.0.x cells as a diagnostic only. The
  cause of the A4 F106-F129 offset is not attributed (the earlier "ice loss" remark is withdrawn): the box is tied to
  the data it is applied to.
- The absolute flux scale is uncertain at the level of the version difference (up to 0.25 mag in F129/F158).
  Selection is on colours and is unaffected. The expected count is bracketed by shifting M_F129 by +-0.25 mag in
  addition to A6, and no distance is quoted without this uncertainty.
- Gate and area: the stage-1 expectation uses the five-band area of the 111 primary cells (0.4034 deg2, pf/calib.json).
- A4 FINAL (111 primary cells, 4,152 point sources with F087-F106 in the M1-M8 range; `pf/locus_primary.txt`; data -
  template, bootstrap s.e. ~0.001): F106-F129 -0.0844, F129-F158 -0.0132 (not applied, < 0.03), F158-F184 +0.0305
  (applied, > 0.03 as pre-declared). Cuts: C3 F106-F129 >= 0.1656, C4 F087-F129 >= 1.9156 (F087-F106 offset 0 by
  construction of the anchor), C2 F158-F184 <= -0.2695. The recall simulation, typing and review sheets add the same
  offsets to the template colours (`rule.json` a4_offsets), so the shifted box does not inflate recall.
- Diagnostic only, romancal-1.0.x cells (`pf/locus_v10_diagnostic.txt`, 1,977 M dwarfs; F106 is single-visit there,
  so its error model is borrowed from F129): F106-F129 +0.068, F129-F158 -0.062, F158-F184 +0.022, with a wider
  scatter (MAD 0.099 vs 0.061 in F106-F129). Neither version sits on the SpeX templates in every colour, so neither is
  called correct; the box is tied to the 1.2.0 data it is applied to.

## Stage-1 result and gate (2026-12-11 UTC; recorded before any stage-1 source was looked at)
- Cut flow (`pf/select.txt`): 1,605,560 five-band sources -> Q2 318,615 -> Q3 240,239 -> Q4 222,335 -> Q5 196,103 ->
  C1 21,025 -> C2 572 -> C3 287 -> C4 43. Stage 1 = 43 (`pf/stage1.csv`); F087 detected in 17, F106 in 39.
- Expected (`pf/recall_folded.txt`, A2 fold of Q4 x Q5 by F158, point-source Q5 0.408 at F158 < 24; 0.4034 deg2):
  T4-T9 34.7 (H 119-324 pc and thick 0-12%: 8.0-67.3; with the +-0.25 mag flux scale of A9: 7.5-81.8); T0-T3 1.1
  (0.1-2.5). Noise leakage (`pf/contam.txt`): ~0.8 compact + ~1.0 extended.
- Operational (stage 2, no effect on selection): a stage-1 source within 50 px of its skycell edge has no full stamp;
  it is cut from the overlapping cell where it is interior (one case: 261p72x36y67 sid 2612 = 261p72x37y67 sid 2686,
  `pf/stage1_edgefix.csv`), and that cell's zero-point ties are used.
- Operational fix (2026-12-11, found when 12 of 43 sources got no forced F129/F158/F184; no candidate viewed): the
  stamp tool chose visits per CELL (F158: the cell's 6 deepest), but a per-visit skycell coadd covers only part of the
  cell. Visits are now chosen per SOURCE by coverage: a visit covers it if that visit's own catalogue has >= 3
  detections of any source within 150 px (independent of whether the candidate itself was detected); F158 = the 6
  deepest covering visits. Stamps re-cut into `pf/stamps2`.
- Second operational fix (same day, same symptom persisted for 11 sources): the stamp reader looked for the ASDF data
  block only in the first 600 kB; coadds of visits 02-10 have longer ASDF trees and were silently skipped (only visit-13
  coadds were cut). Fixed to read further; all stamps re-cut into `pf/stamps3` (used from here on).
- Definitions fixed before any stage-2 result or stamp was viewed (`tools/pf_stage2.py`): item 4 "no single visit
  carries the detection" = in F158 and F184 the inverse-variance mean without the highest-S/N visit keeps S/N >= 5;
  veto (b) "comparable flux" = another source within 0.5" with >= 0.5x the candidate's F158 flux; veto (a) catalogue
  part = any source with F158 < 18 within 3" (spikes beyond that judged on the sheets). Stage-2 forced photometry is
  0.2" aperture photometry with per-visit psf/aper02 aperture corrections and random-aperture noise (`pf_forced.py`,
  checked on a control star to <= 0.02 mag), not the PSF-weighted ERR-array version item 1 first described.
- Gate (A7): 43 is inside the expected range; not above 3x the upper end (245), not below the lower end. Passed. This
  says the count is plausible, not that the 43 are T dwarfs.

## Stage-2 result (2026-12-11 UTC) and post-review checks
- Automatic stage 2 (`pf_stage2.py` on `pf/forced4`): 28 of 43 pass. `pf_forced.py` change (2026-12-11, after the first
  stage-2 pass): a visit counts as covering the source when the pixels inside the 0.2" aperture (+1 px) are finite; it
  was the full 13x13 core, which rejected 261p72x44y68_1184's only F087 visit for 51 masked pixels at 6-9 px from the
  centre. With F087 measured that source fails the final F087 rule (1.69 < 1.92). No other stage-2 outcome changed;
  survivor magnitudes moved by at most 0.032 mag (`pf/forced3_bands.csv` vs `pf/forced4_bands.csv`).
- Visual / any-band vetoes (`pf/stage2_visual.csv`): 261p72x37y68_1154 veto (c), on the stamps alone (diffuse emission
  under the source in F106/F129). 261p72x42y63_5271 veto (b): the review found that veto (b) as coded compared F158
  only, so a neighbour without F158 never triggered; redone in every band (`tools/pf_nbr_any.py`, `pf/nbr_any.txt`),
  which catches a neighbour at 0.27" with 1.13x its F087 flux. Final: 26 candidates (`pf/candidates_final.csv`).
- Size, post-selection characterisation (not a cut; `tools/pf_size.py`, `pf/size.txt`): the median F158 r50 of
  multi-visit sources has a stellar ridge at r50 ~0.12" that is clear to F158 ~25 and lost in the galaxy distribution
  fainter. 21 of the 26 have r50 in 0.115-0.135"; drawn like all sources at their magnitudes, 0.9 would. All 7 stage-1
  sources with r50 > 0.17" failed stage 2 (36 compact -> 28 pass). Before Q4's upper bound, the box at F158 < 24 holds
  3 compact + 1 extended source (`pf/select_noQ4up.txt`).
- Tiers (`tools/pf_final.py`, revised after the second review): A (9) F158 < 25, where the stellar r50 ridge is
  distinct from galaxies; all 9 sit inside it (P(point | r50, m) 0.44-0.95). B (15) F158 >= 25 with F087 data: colours
  pass in all five bands, but size cannot separate stars from compact galaxies there, so no per-object P(point) is
  quoted. C (2) no F087 pixels at all (outside the single F087 visit), four-band candidates; among four-band passes with
  F087 data the F087 rule removed 5 of 31 (16%). The F158 = 25 boundary, the 0.115-0.135" window and the P(point)
  model were all chosen AFTER the size histograms and the candidates' values had been seen. Per-object size that needs
  no population model (`tools/pf_r50.py`, `pf/r50_cand.csv`): each candidate's F158 r50 from its 12-44 per-visit values,
  0.104-0.156" with s.e. 0.001-0.008"; 25 of 26 have r50 + 2 s.e. < 0.17" (the exception: 32y68_2136, tier C, 0.156).
  Size null with the right comparison sample (`tools/pf_size_null.py`, `pf/size_null.txt`): of sources passing the
  quality cuts Q2-Q5 (any colour) in the same 0.5-mag F158 bins, 2.4-85% fall in the window (2.4-3.5% at F158 >= 24);
  21 of the 26 candidates do, against 3.0 expected (Poisson P = 1.6e-11); at F158 >= 25, 12 of 17 against 0.5. The
  earlier '0.9 expected' compared with ALL sources and is withdrawn.
- Count trail: the frozen procedure as first coded gave 29 automatic passes; minus the 1154 visual veto = 28. Two
  post-review changes remove 1184 (fails the F087 rule once its F087 pixels are used) and 5271 (veto b in any band;
  its neighbour is F087-only, which would make it bluer, so a conservative removal) -> 26. Full left-out list with
  reasons: `pf/candidates_final_leftout.csv` (incl. 2 F087-only failures that are non-constraining 2-sigma limits).
- Left out (`tools/pf_leftout.py`, `pf/leftout_q5.txt`): 14 sources pass every stage-1 condition except Q5 constancy;
  13 are extended (r50 0.18-0.86"), 1 is compact and bright: 261p72x40y64 sid 229 (F158 23.84, r50 0.128", 37 F158
  visits). Not added to the frozen sample; reported as left out.
  The 11 compact in-box sources with catalogue S/N >= 50 in F129, F158 and F184 (`pf/contam.txt`) are all accounted
  for: 10 entered stage 1 and 1 (sid 229 above) failed only Q5. With the calibrated errors, 6 compact stage-1 sources
  have S/N >= 50 in all three bands, and all 6 are in the final 26.
- Proper motions, exploratory (`tools/pf_pm.py` -> `pf/pm.csv`, `pf/pm_all.csv`; `tools/pf_pm_parallax.py` ->
  `pf/pm_parallax.txt`): per-visit positions tied to a frame of resolved galaxies (affine per visit and band), common
  motion fitted over the 61-day baseline. The frame has systematics larger than the signal: galaxies, which cannot
  move, show a median drift in grid y of +20 to +75 mas/yr depending on S/N: an unresolved residual in this frame
  solution (a frame fitted to galaxies should null them). The candidates drift coherently
  (median (x, y) = (-28 +- 6, +13 +- 1) mas/yr; x = west, y = north), different from S/N-matched compact sources
  (-10, +16) and galaxies (-1, +33). Parallax over these epochs predicts (-4.6, -3.9) mas/yr per mas of parallax: the x
  excess over compact sources would need ~4 mas, the y part does not match. Not interpretable; not used for any claim.
- Distances carry the A9 +-0.25 mag flux-scale term in quadrature with the 0.39 mag M_J scatter and the photometric
  error, and the range is the envelope over every subtype inside the fitted type range (a 0.003 mag change had moved
  40y69_845 from T7 at 311 pc to T6 at 427 pc) (`pf_type.py` -> `pf/type5_all.csv`; sheets `pf/sheets5`, montages
  `pf/montage5_{1,2,3}.png`). Where the type range rests on <= 3 library spectra (9 candidates, incl. the three
  T8s), the range shown is widened by +-1 subtype (`tools/pf_dwide.py`, d_lo_wide/d_hi_wide in the final table; the
  sheets and montages show these): e.g. the T8s 135-671 pc, not 259-419.
- Known objects (`tools/pf_known.py`): SIMBAD (3"), Gaia DR3 (2") and CatWISE2020 (3"): none at any of the 26
  (`pf/known_fast.txt`). Legacy Surveys DR9 covers the field (g, r, z cutout has data everywhere, `pf/ls_probe/`), but
  the candidates are far below its depth, so a non-detection says nothing; the Data Lab catalogue service was failing
  (pool timeouts). VizieR all-catalogue (2"), 11 of 26 complete when reported: only VI/42 (a constellation look-up table that matches every
  position). No catalogue reaches this depth: 'no known object' is expected, not evidence of novelty.

## Claim discipline
"Candidate" throughout; no spectra exist (program 1088 dithered grism at the same pointing: check whether L2 dispersed
images are public and usable, but do not design around it). One script per quoted number. State what was left out:
F213-free colours, single F087 visit, no proper motions (67-day baseline), no spectra.

## Notes added while drafting the Skydex entry (2026-12-11 UTC; post-inspection, no change to the candidate list)
- Baseline. The 74 visits' catalogues (`pf/footers.csv`) have mean times from 2026-10-01 to 2026-12-01, so the data
  used span 61 days. "Oct 1 - Dec 7" (Data) and "67-day" (Claim discipline) counted exposures without catalogues: per
  `inv/exposures.tsv`, program 1084 also took 8 F087 exposures (2026-12-06), 16 prism exposures of 699 s (2026-12-06)
  and 16 F158 exposures (2026-12-07). When the data were listed they had L2 images and (F087, F158) per-exposure
  catalogues, but no skycell catalogues or coadds, so "no catalogues" above means no skycell catalogues.
- Proper motions. The "+20 to +75 mas/yr depending on S/N" galaxy drift quoted above has no saved output behind it. The
  saved values are +42.0 +- 0.2 mas/yr in grid y for all galaxies (`pf/pm.txt`) and +32.8 for galaxies matched in S/N
  to the candidates (`pf/pm_parallax.txt`).
- Size null. `pf_size_null.py` now also gives a null with the comparison sources restricted to r50 <= 0.17", because
  stage 2 left only compact sources, and exact (Poisson-binomial) tails: 21 of 26 in the window against 7.6 expected
  (exact P 2.0e-9); tier A 9 of 9 against 5.0 (exact P 3.5e-3; the Poisson tail, 0.07, is too conservative for a
  bounded count); F158 >= 25, 12 of 17 against 2.6 (exact P 3.4e-7).
- Known objects. VizieR all-catalogue cones were answered for 19 of the 26 in the first run, and for the other 7 in a
  fourth pass at 03:50 UTC (`pf/known4.txt`; all 26 answered, none cut off: `pf/known_complete.txt`). For those 7, the
  earlier replies were outage messages
  ("database not currently reachable"), which the first `pf_known.py` logged as "none"; it now detects them, and
  `pf/known_hits.txt` re-derives the status from the raw replies. The targeted ultracool-dwarf catalogue check
  (`tools/pf_ucd.py`, 5 catalogues, a positive control per object table) is complete: no row within 5" of any of the
  26 (`pf/ucd.txt`; replies from 03:07-03:44 UTC on 2026-12-11). During the outage the mirror also sent empty replies to queries it never
  ran (no echo of the query position); these are now treated as failures by `pf_ucd.py`, `pf_known.py` and
  `pf_known_hits.py`. None of the 19 answered all-catalogue replies was of that kind.
