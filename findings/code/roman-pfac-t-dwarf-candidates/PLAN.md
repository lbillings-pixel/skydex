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

## SPECTRA (2026-12-11 UTC; user: "let's extract the spectra!") -- written BEFORE any spectral pixel was read
The entry is published (#273). Any spectral result that changes it needs a NEW go-ahead from the user.

Data (inv/exposures.tsv): program 1088 grism, 45 x 190 s (SP_190_12, 2026-10-17, PA_V3 235.7-236.1, one exposure
engineering_quality SUSPECT); program 1088 prism, 12 x 190 s (same roll, one SUSPECT); program 1084 prism, 16 x 699 s
(SP_700_16, 2026-12-06, PA_V3 178.9-180.5: a different roll, so different contaminants). None defocused. L2 `_cal.asdf`
(214 MB, lz4 blocks): only the data, dq and err blocks are fetched (by the block index), one detector-exposure at a time,
and only trace cutouts are kept. The `_wcs` gwcs is the imaging transform (no dispersion model): the trace offset,
direction and length are measured on stars, not assumed. Reference tables (pf/rti/, RomanSpaceTelescope/roman-technical-
information): dispersion at the field centre (grism ~1.08 nm/px; prism 2.2-11 nm/px, "not fully calibrated > 1600 nm"),
band edges per detector (prism blue edge = primary anchor), pre-launch effective areas per detector (Prism,
Grism_1stOrder, Grism_0thOrder columns), sensitivities (5 sigma, 1 h, per 2-px resolution element: grism point source
AB 20.4-21.6, prism AB 22.6-23.4).

PILOT (go/no-go) on detector-exposures that host 311 (F129 22.04) near the detector centre: one 1088 grism, one 1088
prism (and one 1084 prism). The candidates' own traces are NOT extracted or displayed in the pilot.
1. Geometry from >= 10 bright isolated stars (positions from the 1084 catalogue, projected with the exposure's gwcs):
   trace offset from the gwcs position, direction and length. GO if a single offset + direction predicts the trace
   centre to <= 1 px across the dispersion for those stars (per detector; field dependence noted).
2. Wavelength scale: band edges (grism blue and red; prism blue) against the per-detector table, plus one independent
   feature (an M dwarf's 1.4 um water band or a hydrogen line in an A/F star). GO if edges agree to <= 5 nm (grism) or
   <= 10 nm (prism blue).
3. Noise: measured per bin (grism 50 nm; prism 2 resolution elements) from blank-sky extractions next to field stars,
   checked against stars near F129 22 and 24; scaled by sqrt(N exposures) to each candidate. GO for a candidate only if
   the predicted S/N >= 5 in the 1.2-1.3 um bin. If 311 itself fails, stop and report.

FULL EXTRACTION (settings to be frozen here after the pilot, before any candidate spectrum is viewed): per-detector
geometry; response from the effective-area columns, checked against smooth-SED field stars on the same detectors;
contamination model from the deep 1084 catalogue (neighbours, other orders), features required in each roll group;
controls: synthetic F106/F129/F158 photometry of extracted stars vs the catalogue, recovery of an injected T template at
candidate brightness, blank-sky extractions offset from each candidate (noise floor). Decision rule to be written here
before unblinding (templates: SpeX T0-T8 and M/L standards; alternatives: the emission-line galaxy models of
pf/contam_lines.txt and z ~ 7 quasars).

### SPECTRA PILOT RESULTS (2026-12-11 UTC; no candidate trace was extracted or displayed)
Tools: pf_l2_blocks, pf_spec_geom, pf_spec_wave, pf_spec_edges, pf_spec_mdwarf, pf_spec_noise, pf_spec_snr, pf_spec_predict,
pf_qso (tools/); outputs pf/spec_pilot/. Exposures: 1088 grism 0039, 0041-0045 wfi14; 1088 prism 0002, 0010-0012 wfi17;
1084 prism visit 003 exposures 0001-0002 wfi14. The 1088 dithers come in groups (grism 9 x 5, prism 4 x 3) at identical
pointings; the 1084 prism in pairs.
1. GEOMETRY -- FAILS AS WRITTEN. Dispersion along +y (grism) and -y (prism); 50%-edge trace lengths 867 px (grism) and
   ~190 px (prism). A single offset per detector-exposure misses star trace centres by MAD 4.2 (grism), 4.0 (1088 prism),
   2.0 (1084 prism) px; a linear field model leaves rms 1.6-2.7 px; too few clean stars per exposure for more. Registering
   the dispersed image of a dithered exposure on the reference (tile cross-correlation, peak r 0.5-0.85) puts it
   (+19.9, -39.5) px (grism) and (+10.4, +9.7) px (prism) from the imaging-WCS prediction: the trace offset varies by tens
   of px over the field, along and across the dispersion. Remedy: local registration on a forward model (FULL EXTRACTION 2).
2. WAVELENGTH -- the scale must be set per position. Model-free 50% edges give k = 0.972 +- 0.009 (grism SCA14), 0.973
   +- 0.015 (prism SCA17), 0.970 +- 0.025 (prism SCA14) times the field-centre dispersion table, 0.95-1.00 star to star.
   With the table scale (k = 1) the red edge is off by +26 nm (grism) and +55-62 nm (prism): fails as written. Effective-area
   50% edges vs the band-edge table: grism +2.6 / -5.2 nm, prism +1.7 / -1.9 (SCA17) and +1.8 / +0.4 (SCA14) nm.
   Independent feature: prism, water bands of red field stars vs the SpeX M standards (1000-1600 nm, each star on its own
   two-edge solution, quadratic throughput term, free shift): median shift +1.0 nm (SCA17, 4 stars) and +2.0 nm (SCA14, 5
   stars) at 1400 nm, MAD 6 and 3 nm; 2 of 9 stars off by -28 and -44 nm. PASSES (<= 10 nm) on two-edge solutions. Grism
   Paschen beta/gamma in a 9-star stack: inconclusive (dips 1.6%, 2.7% vs scatter 1.4%). Known quasars with redshifts for an
   emission-line check: none inside the field (VII/294 cone; control 3C 273 returned).
3. NOISE -- the sqrt(N) scaling is wrong: the excess over the pipeline errors is sky-fixed (other sources' dispersed light).
   Blank apertures (candidates' traces excluded), pre-registered bins (grism 50 nm = 47 rows; prism 2 resolution elements =
   4 rows), per exposure, core (MAD) / winsorized-Pearson: grism total 3.66 / 6.82 DN/s, random 1.06 / 0.95, same-pointing
   pair r 0.91-0.98, dithered exposure vs the same sky r 0.89 (sky-fixed 83% of the coherent variance); 1088 prism total
   0.565 / 0.919, random 0.40 / 0.38, sky-fixed 97% (null -0.004 +- 0.011); 1084 prism total 0.306 / 0.546, random 0.16 /
   0.17, pair r 0.90. Predicted S/N in the 1.2-1.3 um bin with contamination NOT modelled (pf/spec_pilot/predict_snr.txt,
   core; prism = both rolls in quadrature): prism 311 17.6, 515 6.7, 764 6.7, 845 4.3, the five at F129 24.3-24.7 1.5-2.2;
   grism 311 1.6, others <= 0.6. The check against field stars near F129 22 and 24 needs the local geometry: moved to the
   full-extraction controls.
VERDICT: 311 passes in the prism. GO: prism extraction of 311, 515, 764. Grism: NO-GO (contamination-limited). 845 and the
five faint ones: NO-GO unless the contamination model lowers the measured blank-aperture noise until the same rule
(predicted S/N >= 5) passes.

### SPECTRA FULL EXTRACTION -- FROZEN 2026-12-11 UTC, before any candidate spectrum is extracted or viewed
Scope: prism only (1088 and 1084), engineering_quality OK; candidates 311, 515, 764; 845, 1298, 5994, 1274, 1495, 1238 only
after step 3 says GO.
1. Data: per detector-exposure hosting a candidate, the data/dq/err blocks; keep the candidate tile (+-300 px across,
   +-350 px along the dispersion around the predicted undispersed position) and per-tile products; delete the frame.
2. Local forward model per tile: every pf/sources.parquet source with F129 <= 26.5 whose trace can reach the tile; SED by
   log-log interpolation of f_nu through F087-F184 (flat f_nu outside); response Aeff(Prism, SCA) x dlam/dt; wavelength from
   the table's dispersion shape x k, anchored at the Aeff blue 50% edge; cross-dispersion profile Gaussian with
   sigma^2 = sigma_PSF^2 + (r50_158 / 1.18)^2 (sigma_PSF fitted on the tile's stars). Fitted per tile: offsets dx, dt,
   scale k, flux scale; the candidate's own trace (+-10 px across) masked. Then the fluxes of contaminants with F129 <= 24
   are refitted individually (joint linear least squares on their unmasked pixels).
   TILE PASS (else the candidate-exposure is dropped): on the tile's stars F129 <= 20, data centroid vs model trace centre
   median |dx| <= 1 px; data blue 50% edge vs model median |dt| <= 1.5 px.
3. Contamination and S/N: subtract the model of every source except the candidate. Blank apertures +-(12-60) px from the
   candidate's trace in the subtracted cutouts give random and sky-fixed residual noise per roll (as pf_spec_noise.py);
   predicted S/N in the 1.2-1.3 um 2-res-el bin, both rolls in quadrature; extract only if >= 5.
4. Extraction: profile-weighted (Gaussian from step 2) per row and exposure; rows where the subtracted model exceeded 3x
   the candidate's predicted signal are masked; lambda per row from the tile solution; per roll, exposures combined on the
   roll's 2-px grid with inverse-variance weights and 3-sigma clipping across exposures; flux scale from step 2.
5. Controls, all before unblinding: (i) field stars F129 18-23 in the same tiles extracted the same way: synthetic
   F106/F129/F158 photometry vs the catalogue, median ratio within 10%; (ii) the SpeX T5 standard injected at each
   candidate's F129 at 3 blank positions in its own tiles (forward-model rendering, same exposures): classified T, type
   within +-2 subtypes, in >= 2 of 3; (iii) blank extractions: chi^2 of zero flux consistent with the measured noise.
6. DECISION RULE (before unblinding). Templates: SpeX standards M0-T9 (pf/spex; SPLAT list), convolved to the local prism
   resolution (Gaussian sigma 1 px) and binned like the data; alternatives: the 1138 emission-line galaxy models passing
   C1-C4 (pf/contam_sed_grid.npz via pf_contam_sed.py, z 1.10-1.85) and a z 6.5-7.5 quasar (f_nu ~ lambda^0.5 continuum,
   zero flux below 1216 (1+z) A). Fit range 950-1750 nm (1600-1750 flagged as the less certain red end); free normalisation
   per roll. chi^2 rescaled by the best fit's reduced chi^2 when that exceeds 1.
   "Spectroscopic T dwarf" requires ALL of: the best fit over all templates is a T standard, in the rolls combined and in
   each roll whose own predicted S/N >= 5; best non-T alternative minus best T >= 25 in rescaled chi^2; spectral type =
   best T standard with the range where rescaled delta chi^2 <= 4. "Not a T dwarf": a non-T template fits better by >= 25.
   Anything else: "inconclusive". Burgasser (2006) H2O-J, CH4-J, H2O-H, CH4-H indices reported, not decisive.
   A spectral result that would change the published entry is reported to the user, who decides; nothing is published
   without a new go-ahead.

### SPECTRA PILOT ADDENDUM (2026-12-11 UTC, after an outside review; still no candidate trace extracted or displayed)
Corrections to the pilot results above:
- Registration: the grism (+19.9, -39.5) sat at the search-window limits. With +-80 x +-160 px it is dx +22.0 (MAD 1.8) px;
  along the dispersion the correlation is a flat ridge, i.e. no measurement. The prism dx +10.4 is confirmed by direct
  centroids of 7 bright stars in both frames (+9.2 to +11.4); the earlier 3-star match (-0.25) was a misidentified trace.
  Grism decomposition rerun with the wider window: dithered vs same-pointing r 0.92, sky-fixed 83% of the coherent
  variance; conclusions and predictions unchanged. The WCS round trips are exact (< 0.001 px).
- "0.95-1.00 star to star" (wavelength item) and "tens of px over the field" (geometry item) are a smooth field
  dependence plus a per-pointing offset, not scatter:
NEW per-detector field model (tools/pf_spec_field.py): isolated stars F129 <= 18.5 in every exposure of one detector;
a (cross-dispersion offset), b (tilt), t_blue (blue 50% edge row), k (scale) as polynomials in detector position shared
by the exposures, plus a free offset per exposure (the spectral gwcs is not aligned to the catalogue, so each pointing
carries its own offset). Leave-one-star-out (all exposures of the star left out, predicted with its exposure's offset):
  1088 prism SCA17 (exposures 0002, 0010-0012; 26 stars): a (deg 2) rms 0.10 px, 100% <= 1 px; t_blue (deg 2) rms 0.45 px,
  100% <= 1.5 px; k = 0.972 + 0.007 u + 0.017 v (u, v = (x0, y0) - 2044, / 2044), rms 0.001. Offsets: 0010-0012 agree to
  0.1 px; 0002 differs by +6.5 px across and +8.5 rows along the dispersion.
  1084 prism SCA14 (visit 003 exposures 0001-0002; 15 stars): a (deg 1) rms 0.15 px, 100% <= 1 px; t_blue (deg 1) rms
  0.66 px, 100% <= 1.5 px; k = 0.965 + 0.004 u + 0.019 v, rms < 0.001; the pair shares its offsets (0.04 px, 0.14 rows).
-> Geometry criterion 1 PASSES with this model (per detector: field dependence + per-exposure offset). The prism blue edge
stays the primary anchor: a candidate's lambda(t) = P^-1(P(lam50_blue) + k (t - t_blue)) with t_blue and k from the model
at its position and its exposure's fitted offset.
REVISIONS to the FULL EXTRACTION (before any candidate is extracted):
- Step 2: geometry and wavelength come from the per-detector field model with per-exposure offsets fitted on the stars of
  each exposure (>= 8 kept stars in that exposure, else the exposure is dropped). The forward model is rendered with this
  geometry; its tile fit (dx, dt, dk) is a check: |dx| <= 1 px, |dt| <= 1.5 px, |dk| <= 0.005, no value at a search
  boundary, else the candidate-exposure is dropped.
- Step 3: the GO decision for every candidate, 311, 515 and 764 included, is the local measurement in its own tiles after
  contamination subtraction. The blank-aperture median (background bias) is measured per tile and subtracted.
- Step 5, controls added: (iv) real-data false positives: extracted red stars and compact sources at F129 21-23 in the
  candidates' tiles go through the full classifier; the number called "T" is reported. (v) null injections: SpeX M5 and L5
  standards and a flat-f_nu source at each candidate's F129, 3 blank positions each, plus bare blank extractions; the rate
  of "T" outcomes is reported. The rule's delta chi^2 >= 25 stands only if no null case yields "T"; otherwise the threshold
  is raised above the largest null delta chi^2, before unblinding.
- Order: 311 alone first (its 1088 and 1084 prism exposures only), controls before unblinding 311; the others after that.

### SPECTRA AMENDMENT S1 (2026-12-11 ~06:00 UTC, PRE-UNBLINDING: no pixel of 311's trace has been extracted or displayed)
Written after a catalogue/WCS-only pre-flight (`tools/pf_spec_preflight.py` -> pf/spec311/preflight.txt,
`tools/pf_spec_strip.py` -> pf/spec311/strip.txt), before the forward model is coded. Fixes what the frozen text left open.
1. Exposure list for 311 (pf/spec_cov.csv, prism, eng_q OK): 17 detector-exposures in 7 pointings and 2 rolls.
   Roll 1088 (PA_V3 ~236): SCA17 0002-0003 (one pointing) and 0010-0012 (one); SCA13 0004-0006; SCA14 0007-0009.
   Roll 1084 (PA_V3 ~179): SCA11 visit 001 0001-0002; SCA14 visit 003 0001-0002; SCA15 visit 004 0001-0002.
   Excluded: 1088 0001 SCA17 (engineering_quality SUSPECT). An exposure or pointing leaves only by the rules below.
2. Field model per (program, detector) from the exposures hosting 311 (`pf_spec_field.py`). Exposures of one pointing
   (gwcs reference position within 0.1") share ONE offset (pilot: 0010-0012 agree to 0.1 px, the 1084 pair to 0.04 px).
   Each pointing group needs >= 8 kept stars for each of a, t_blue, k; if not, the other OK prism exposures of that
   detector in the same program are added to the fit (their own offsets; they constrain the field terms only); if the
   group still has < 8, that pointing is dropped. Degree per quantity: the lower leave-one-star-out rms of degree 1 and 2;
   degree 1 unless degree 2 is lower by >= 10%. Existing models (1088 SCA17, 1084 SCA14) are refitted under this rule.
3. Extrapolation: 311 must lie inside the convex hull of the kept stars of its detector's model (true for the two
   existing models). If it does not, the pointing is used only if its tile check (step 2 of the frozen design) passes on
   >= 3 stars; the tile check uses stars F129 <= 20 in the tile, widened to F129 <= 21 if fewer than 3; a tile with no
   such star relies on the field model alone and is used only if 311 is inside the hull.
4. Contaminant catalogue: pf/sources.parquet. Pre-flight: every contaminant footprint lies 100% inside its cells; bright
   end complete (raw per-visit detections F129 <= 24 not in it: 3-4 per footprint, all from the overlapping 1.0.2 cell
   261p72x66y59, within 0.6-1.3" of sources.parquet objects whose F129 is missing). Hence: a source enters the model if
   its F129 <= 26.5, or, when F129 is missing, its brightest measured band is <= 26.5; its SED interpolates the bands it
   has (flat f_nu beyond them). Raw detections absent from sources.parquet in 311's strips (pf/spec311/strip.txt) are
   single-visit F158 detections or fainter than 26.6, so none is added. Brightest neighbours on 311's trace: roll 1088
   F129 24.14 at dy -190 (trace end); roll 1084 F129 23.38 (dx +5, dy +179) and 24.11 (dx -6, dy +94).
5. Blinding mechanics: every step is coded with the target position as a parameter and debugged on pseudo-candidates
   (compact field stars F129 21-22.5 on the same detectors, none within 30 px of 311's trace); while building, 311's
   trace +-10 px is blanked in every image, residual and diagnostic. Controls (i)-(v) and any threshold change are
   written here, the code is snapshotted with sha256 hashes (pf/spec311/frozen_code/), then 311 is run once.
S1 field models DONE (2026-12-11 ~06:40 UTC; `pf/spec311/run_field.sh`, logs and JSON in pf/spec311/fm_p*): six (program,
detector) models with pointing-group offsets, all groups >= 11 distinct kept stars. Selected-degree LOO rms, across / along
(t_blue) / k: 1088 SCA17 0.13 / 0.40 / 0.001; SCA13 0.22 / 0.45 / 0.002; SCA14 (1088) see log / 0.59 / 0.001;
1084 SCA11 0.10 / 0.66 / 0.001; SCA14 0.06 / 0.44 / 0.000; SCA15 0.05 / 0.61 / 0.001. Starting values: a0 from
`tools/pf_spec_a0.py` (pf/spec311/a0.txt); t_blue0 = -96 except SCA13 (-130) and SCA15 (-55), read off bright-star
profiles (pf/spec311/diag_w13.png, diag_w15.png) after a first run kept 0 stars on SCA15 and gave a 6.7-row LOO on
SCA13 (the along-dispersion offset differs by detector, up to ~40 rows). Pre-flight with these models
(pf/spec311/preflight2.txt): 311 inside the star hull on SCA17, SCA11, SCA14 (1084), SCA15; OUTSIDE on 1088 SCA13 and
SCA14 (x0 ~ 330, nearest model star ~310 px) -> those two pointings need the S1 rule-3 tile check on >= 3 stars.

### SPECTRA AMENDMENT S2 (2026-12-11 ~07:40 UTC, PRE-UNBLINDING: 311's trace +-10 px is NaN-blinded at read time in every
tile, so no step below has used or shown it). Implementation of FULL EXTRACTION step 2 (`tools/pf_spec_fm.py`), with the
choices the frozen text left open, made while debugging on 311's own tiles (all fits mask the target trace anyway, so the
blinded fits are the final ones). Logs: pf/spec311/tiles.?.log; summary pf/spec311/tiles_summary.txt.
- Contaminant catalogue: pf/sources.parquet holds many per-visit artefacts (near 311, 5,755 of 8,793 entries brighter
  than 25 have < 10 detections, mostly 1 detection in 1 band, r50 ~0.05", i.e. sub-PSF; they render traces that are not
  in the data, e.g. a cluster of 25 such entries on 1084 SCA14). Rule: an entry is a contaminant if F129 (or its
  brightest band) <= 26.5 AND (ndet >= 10 when brighter than 25, else ndet >= 3 in >= 2 bands). Bright raw per-visit
  detections absent from sources.parquet were overlaid on the residual (`tools/pf_spec_rawoverlay.py`): none matches a
  data trace (they are artefacts too).
- Source size: sigma_src = sqrt(max(r50_158^2 - 0.12"^2, 0)) / 1.18 / 0.11" (the frozen formula added the full r50,
  which already contains the PSF; the stellar-ridge r50 0.12" is removed in quadrature).
- Geometry fit pixels: within 6 px of the traces of compact (r50 <= 0.2") sources with 19 < F129 <= 23; pixels near
  traces of extended sources or of sources brighter than 19 (halo +-40 px) are excluded, but those sources stay in the
  rendered model. Two passes of coordinate descent with Huber-like weights (pixels beyond 3 sigma count as 3 sigma).
  Grids: sigma_PSF 0.4-1.6 px, dx +-2 px, dt +-3 rows, dk +-0.010. (Before the halo exclusion, saturated stars' wings
  drove sigma_PSF to the grid edge in 3 tiles.)
- Contaminant refit: sources F129 <= 24 whose trace has model S/N >= 10 on usable pixels are refitted, non-negative
  (bounded least squares); fainter ones stay at s x catalogue SED.
- Check stars (tile check): compact (r50 <= 0.17"), unsaturated (16 <= F129 <= 20, widened to 21), all five bands, ndet
  >= 40; blue end and 80 rows redward inside the tile, 45 px from its sides; data edge searched within +-15 rows of the
  model edge. Reason: the only F129 <= 21 star on 1084 SCA15 is saturated (F129 13.97 with F087 16.68, 23 of 60
  detections, no F106): its catalogue SED is corrupt, so its model blue edge was off by 2.4-3.2 rows while its
  cross-dispersion centre agreed to 0.08 px.
RESULT (pf/spec311/tiles_summary.txt): 16 of 17 tiles pass (|dx| <= 0.38 px, |dt| <= 1.09 rows, |dk| <= 0.0016,
reduced chi^2 on fit pixels 1.6-6.6). 0004 (SCA13) FAILS: sigma_PSF at the grid edge; its star traces are visibly
doubled (image motion in the first exposure of the dither group; 0005/0006 are clean). S1 rule 3: 311 lies outside the
star hull on 1088 SCA13 and SCA14 and their tiles have 1 and 0 check stars (< 3) -> BOTH POINTINGS DROPPED.
USED FOR 311: roll 1088 = SCA17 0002, 0003, 0010, 0011, 0012 (5 x 190 s); roll 1084 = SCA11 v001 0001-0002, SCA14 v003
0001-0002, SCA15 v004 0001-0002 (6 x 699 s). Global count-rate scale s (DN per catalogue-predicted photon): 1084 tiles
0.59-0.63; 1088 SCA17 0.57-0.78; cross-dispersion sigma_PSF 0.51-0.62 px (1084) vs 1.0-1.5 px (1088).
S2 addendum (2026-12-11 ~08:00 UTC, still blind): two code fixes from an outside review, then all field models and tiles
re-run (old outputs in pf/spec311/fm_v1, pf/spec311/tiles_v1). (1) Row registration: both pf_spec_field.py and
pf_spec_fm.py labelled each integer row with an integer t, i.e. off by the fractional part of y0 (up to 0.5 row); now
t = -(y - y0) exactly. The t_blue LOO rms fell from 0.40-0.66 to 0.12-0.23 rows on every detector used (SCA13 0.44).
(2) A contaminant F129 <= 24 whose trace is mostly under the target mask was dropped from the model instead of kept
at s x SED; fixed (it never triggered in these tiles). All 26 candidates are now blinded in every tile (--blind=ALL).
Tile results unchanged in substance (pf/spec311/tiles_summary.txt): same 16 PASS / 0004 FAIL; |dt| now <= 0.42 rows on
the tiles used.
EXPOSURE-QUALITY RULE (written before measuring; motivated by 0004 and by 0010's sigma_PSF 1.51 vs 1.01-1.10 and s 0.57
vs 0.77-0.78 for 0011/0012, all first-of-group): per exposure, the cross-dispersion width of isolated field-model stars
(F129 16-18.5) is measured directly (Gaussian sigma of the background-subtracted 15-px profile, median over the rows
between the 50% edges; `tools/pf_spec_width.py`). An exposure is DROPPED if its median star sigma exceeds the median of
the other exposures of its pointing group by > 20%, or if >= 30% of its stars show a secondary peak >= 25% of the main
one 2-5 px away (doubled image). Groups of 2 (1084 pairs, 1088 0002/0003): an exposure is dropped only on the doubling
test, or if its sigma exceeds its partner's by > 20% AND the partner agrees within 20% with the other pointing of its
roll and detector. The same measurements validate the tiles' fitted sigma_PSF (reported, not a cut).
EXPOSURE-QUALITY RESULT (`tools/pf_spec_width.py` -> pf/spec311/width_*.txt, fm_p*_widths.csv; 26-36 stars each):
median star sigma (px) / fraction doubled: 1088 SCA17 0002 0.865/0.03, 0003 1.094/0.03, 0010 0.562/0, 0011 1.056/0,
0012 0.886/0; SCA13 0004 1.547/0.79 (doubled), 0005 1.023, 0006 1.176; SCA14 0007 0.755/0.18, 0008 0.708, 0009 0.886;
1084 pairs 0.627/0.632 (SCA11), 0.658/0.659 (SCA14), 0.688/0.679 (SCA15), none doubled.
Applying the rule as written: 0011 DROPPED (1.056 vs median 0.724 of 0010/0012, +46%); 0003 DROPPED (+26% over its
partner 0002, which agrees with the 0010-0012 median 0.886 within 20%); 0004 doubled (already dropped). 0010 KEPT: its
stars are the narrowest, so its first-of-group signature in the tile fit (sigma_PSF 1.51, s 0.57) was a fitting
failure, not a bad exposure. The 1088 exposures differ in jitter (0.56-1.09 px) rather than being degraded; the rule
was stricter than its motivation, but it was written before the measurement and is kept.
FINAL EXPOSURE LIST FOR 311: roll 1088 = SCA17 0002, 0010, 0012 (3 x 190 s); roll 1084 = SCA11 v001 0001-0002, SCA14 v003
0001-0002, SCA15 v004 0001-0002 (6 x 699 s).
AMENDMENT S3 (same time, still blind): sigma_PSF is NOT fitted in the tile; it is fixed per exposure to the median star
sigma above (the tile fit gave 0.51-0.62 vs 0.63-0.69 on 1084 but 1.51 vs 0.56 on 0010). The tile fit keeps dx, dt, dk
(+ linear s and background plane); the frozen sigma-edge criterion then no longer applies.
AMENDMENT S4 (2026-12-11 ~08:30 UTC, still blind): FLUX-CONSISTENCY RULE. With sigma_PSF fixed (S3), tile 0010 needed a
count-rate scale s = 0.37 against 0.69-0.77 for the other SCA17 tiles. The sky background is the same in all five
(tile median 0.855-0.859 DN/s), but the 7-px trace flux of the same field-model stars is lower: per pointing group,
median ratio to the other exposures of the group (pf_spec_field.py plateau_red, F129 >= 16, 31-37 stars):
1088 SCA13 0004 0.44, 0005 1.42, 0006 1.36; SCA14 0007 0.72, 0008 1.16, 0009 1.12; SCA17 0010 0.52, 0011 1.31, 0012
1.31; 0002 0.96, 0003 1.04; 1084 pairs 0.996-1.004. The first exposure of each three-exposure dither group lost
28-56% of its source light from the trace (bright cores show NaN holes from jump flags; 0004 is visibly doubled):
image motion during the exposure, e.g. settling after the dither move. Rule: an exposure is DROPPED if its stars'
median trace flux, relative to the median of the other exposures of its pointing group, is outside 0.85-1.15 (in a
3-group, recomputed among the remaining two after a drop: 0011/0012 then agree to < 1%).
-> 0010 DROPPED. FINAL EXPOSURE LIST FOR 311 (supersedes the one above): roll 1088 = SCA17 0002, 0012 (2 x 190 s; 0003
and 0011 left out by the width rule, 0010 by this rule); roll 1084 = SCA11, SCA14, SCA15 pairs (6 x 699 s).
SINGLE-ROLL REPORTING (written now, before any noise measurement): the decision rule already requires the T best fit
only in rolls whose own predicted S/N >= 5. If only the 1084 roll reaches S/N 5, any classification is reported as
resting on one roll (one set of contaminants), and the 1088 roll's fit is shown as a consistency check only.

### SPECTRA AMENDMENT S5 (2026-12-11 ~09:00 UTC, PRE-UNBLINDING) -- step 3 result for 311, and the controls, fixed before any is run
STEP 3 (local GO decision; `tools/pf_spec_extract.py` on the 8 final tiles, 311 blinded, so only its blank apertures and
its catalogue-predicted signal are used; pf/spec311/snr311.txt): 1250-nm 2-res-el bin, predicted 5143-5211 nJy; blank
noise after contamination subtraction 390 nJy (roll 1084, 6 exposures) and 749 nJy (roll 1088, 2 exposures) -> S/N 13.2
and 7.0, both rolls >= 5 -> GO for 311, and the T call needs both rolls. (Before subtraction: 361 and 709 nJy; the model
subtraction does not lower the blank noise, i.e. the noise is not dominated by catalogued neighbours.) The per-row
background bias (median of the blank apertures) is 1300-4300 nJy, i.e. comparable to 311's flux, and is subtracted.
Classifier: `tools/pf_spec_classify.py` (frozen rule as written above; templates on the data's 2-row bins).
CONTROLS (all on the 8 final detector-exposures; nothing below uses a candidate's pixels):
- Pseudo-targets (`tools/pf_spec_pseudo.py` -> pf/spec311/pseudo.csv): 51 real compact sources (r50 <= 0.17", five bands,
  ndet >= 40, F129 18.29-22.96, within 150" of 311, both rolls, inside the star hulls, >= 30 px from every candidate's
  trace), each tiled and extracted exactly like 311 (target = itself, all candidates blinded).
  (i) Flux scale: synthetic F106/F129/F158 (photon-weighted, from each roll's combined spectrum, bands fully inside
      750-1850 nm) vs catalogue, per roll and band: PASS if the median ratio is within 0.90-1.10 with >= 10 objects.
  (iv) Real-data false positives: the classifier on every pseudo-target with F129 21-23 (26 objects). The number called
      "T" is reported; a pseudo-target called "T" counts as a null case for the threshold rule of (v).
  Ripple: box (7-px) vs profile-weighted row fluxes for pseudo-targets F129 <= 20: rms of the ratio after removing a
      50-row running median is reported (pixel-phase ripple check; not a cut).
- Injections INTO the tile data before the fit, at 3 sky positions 4-10" from 311 chosen (catalogue/WCS/model only) so that
  in all 8 exposures the injected trace is >= 25 px across from every candidate's trace and on the array, minimising the
  subtracted model under the aperture. Rendered with the forward model of the tile (its fitted dx, dt, dk, sigma, s), the
  template scaled to 311's F129 (22.04); the injected position is the masked target and gets a catalogue-like entry
  (synthetic five-band photometry of the template), so the refit/background step sees it like a real target.
  (ii) SpeX T5 at the 3 positions: PASS if classified "T" with type within T3-T7 at >= 2 of 3.
  (v) Nulls: SpeX M5, L5 and a flat-f_nu source at the 3 positions, plus bare blank extractions at the same 3 positions:
      the number of "T" outcomes is reported; if any null (or any pseudo-target in iv) yields "T", the threshold 25 is
      raised above the largest delta chi^2 (best non-T minus best T) among those cases, before unblinding.
  (iii) Blank extractions: chi^2 of zero flux over 950-1750 nm vs the number of bins, per roll (consistency of the noise).
If (i) or (ii) fails, 311 is NOT unblinded; the failure is reported and the method is revisited first.

### SPECTRA AMENDMENT S6 (2026-12-11 ~10:30 UTC, PRE-UNBLINDING; written after the first pseudo-target tile pass/fail tallies, BEFORE any pseudo-target spectrum was extracted or classified)
CORRECTION to S5: contamination subtraction does not lower the blank noise; it RAISES it by ~7% (361 -> 390 nJy, 709 -> 749 nJy).
STAR-CHECK BUG (found on the pseudo-target tiles, pf/spec311/pseudo_v1): 107 of 213 tiles failed, 97 of them on star_dt
(median |data - model blue edge| of the check stars > 1.5 rows), while the tile dt was ~-0.1 to -0.5. Of 98 check-star/
exposure cases, 43 are also field-model stars: their field-model edge residual is < 0.3 rows in all 43, but the star check
gave > 1.5 rows in 24 of them. Mechanism (tools/pf_spec_stardiag.py, pf/spec311/stardiag_101_w11.png): without a start
row, edge50 takes the first row above 30% of the profile's 95th percentile; for spectra that keep rising redward that row
is ~40 rows redward of the edge, so tb_m and tb_d were both measured on the rising continuum, not at the edge. The step in
the data sits on field model + tile dt (to < 1 row by eye) for all four stars examined. FIX: both edges are searched near
the tile solution's edge (field model t_blue + dt). Rule unchanged otherwise. 311 is unaffected: all 8 of its final tiles
had 0 check stars (the star check never gated 311; its tile pass rests on the fit flags dx, dt, dk, grid edge).
Also: a singular normal matrix in the geometry fit (no fit pixels left) now falls back to least squares instead of
crashing (2 pseudo-targets crashed: 261p72x42y66_24, _47); such tiles then fail on their fit flags.
FLUX-SHAPE NOTE (pseudo_v1 tiles, F129 <= 20, 68 exposure-spectra; pf/spec311/dev/blue_ratio_v1.csv): extracted f_nu /
catalogue-SED prediction, median per bin: 0.85 at 750-800 nm, 1.02-1.20 from 825 to 1700 nm, 0.96 at 1700-1850; the
same on all four SCAs. The classifier range 950-1750 nm is inside the flat part; control (i) tests the level.
NEW GATING CONTROL (vi), tile solution self-check, because nothing independent validated 311's tile dx/dt: every
pseudo-target's own trace (it is masked from the fit, not blinded) is measured like a check star (blue edge near the
tile solution, data - model; median centroid offset over rows above 30% of the peak), per passing tile.
PASS if, over the pseudo-targets with F129 <= 21 and per roll, median |dt_edge| <= 0.75 row, median |dx| <= 0.5 px, and
<= 20% of tiles have |dt_edge| > 1.5 rows. If (vi) fails, 311 is not unblinded (as for i and ii).
Pass flags in pf_spec_controls.py are recomputed from the stored par/star_check with tile_pass (not read from the json).

### SPECTRA AMENDMENT S7 (2026-12-11 ~11:00 UTC, PRE-UNBLINDING, before any injection was run)
311's own contamination score along its trace (the select metric of tools/pf_spec_inject.py: sum over the 8 exposures of
|profile-sum of the subtracted model of other sources| along the trace rows; model only, no 311 pixels) is 23.4, about
the 75th percentile of the 1185 admissible injection positions (median 9.3); the 3 "minimum-contamination" positions of S5
score ~0, so S5's (ii) alone would test a much cleaner case than 311. Added: 3 positions with scores matched to 311's
(23.3-23.4; pf/spec311/inject/positions.csv k = 3-5). All injections (T5, M5, L5, flat, blank) run at all 6 positions.
(ii) now PASSES only if T5 is classified "T" within T3-T7 at >= 2 of the 3 clean AND >= 2 of the 3 matched positions.
(v) counts nulls over all 6 positions. Classifier self-test on noiseless/noisy templates at 311's per-bin noise (code test
only): T2/T5/T8 recovered as T with the right type, delta chi^2 +230 to +1800; M5/M9/L5/L8 "not T" within 1 subtype.

### SPECTRA CONTROL RESULTS, part 1: pseudo-targets (2026-12-11 ~11:45 UTC; 311 still blind)
Tiles rerun with the S6 fix (pf/spec311/pseudo; pseudo_v1 = before): 218 tiles, 196 pass (fail reasons: dk 18, edge:dk 9,
dt 6, star_dt 6, edge:dt,dk 2); 261p72x42y66_47 crashed again on an empty refit log line (guarded; rerun; its two 1088 tiles
have no fit sources and fail on dx/dt/dk). 4 of the 222 planned tiles are missing (target trace off a tile row range).
`tools/pf_spec_controls.py pf/spec311/pseudo.csv pf/spec311/pseudo pf/spec311/ctrl` -> pf/spec311/ctrl.txt, ctrl_*.csv:
(i) synthetic/catalogue flux, median (16-84%): roll 1084 F106 1.055 (0.97-1.15, n 43), F129 1.050 (0.97-1.14, n 43),
    F158 0.952 (0.88-1.05, n 44); roll 1088 F106 1.000 (0.88-1.09, n 44), F129 1.054 (0.96-1.20, n 43), F158 0.976
    (0.88-1.10, n 43). PASS (all six within 0.90-1.10, n >= 10).
(iv) 26 pseudo-targets F129 21-23: 26 "not T", 0 "T", 0 inconclusive. Largest delta chi^2 (non-T minus T) -61
    (261p72x42y66_298, F129 22.80, best M3, red chi^2 63.9). Several pseudo-targets have only one roll (other roll's
    tiles failed): the per-roll requirement used their available roll.
(vi) self-check, F129 <= 21 on passing tiles: roll 1084 65 tiles, median |dt_edge| 0.43 row, median |dx| 0.04 px, 5% with
    |dt| > 1.5; roll 1088 29 tiles, 0.29 row, 0.08 px, 17%. PASS (roll 1088 near the 20% limit).
Ripple (box/profile, high-passed, F129 <= 20): median rms 0.022 over 64 exposure-spectra, 90th percentile 0.043.

### SPECTRA CONTROL RESULTS, part 2: injections (2026-12-11 ~12:15 UTC; 311 still blind)
240 injection tiles (5 kinds x 6 positions x 8 exposures), all pass the tile check. `tools/pf_spec_inject.py analyse`
-> pf/spec311/inject/summary.csv / summary.txt.
(ii) SpeX T5 at 311's F129: "T" with best type T5.0 (range T5-T5) at 6/6 positions (clean 0-2 and matched 3-5), both
     rolls' own best = T5.0 everywhere; delta chi^2 (best non-T minus T) +3678 to +40567; red chi^2 0.99-10.4. PASS.
(v) Nulls, 24 cases: M5 6/6 "not T" (best M5.0), L5 6/6 "not T" (best L5.0), flat f_nu 6/6 "not T" (best qso z6.50),
     blank 5 "inconclusive" + 1 "not T"; 0 "T". Largest delta chi^2 among the nulls -2.8 (blank p2); among pseudo-
     targets (iv) -61. The threshold stays at 25.
(iii) Blank extractions, chi^2 of zero flux over 950-1750 nm / number of bins: roll 1084 49/58, 59/58, 33/58, 90/58,
     24/58, 40/58 (consistent); roll 1088 13/57, 193/58, 133/57, 86/58, 163/57, 105/58 (up to 3.3x: the per-bin noise
     from the 32 blank apertures UNDERESTIMATES the 1088 noise at some positions; the classifier's rescaling by reduced
     chi^2 > 1 partly absorbs this).
CAVEAT: the injected predicted S/N (1084 / 1088) is 20.6-61.7 / 5.6-25.1, above 311's 13.2 / 7.0 at all positions in roll
1084 (position 4, matched, is closest: 20.6 / 8.5); i.e. 311's surroundings are noisier than any injection position.

### SPECTRA AMENDMENT S8 (2026-12-11 ~12:40 UTC, PRE-UNBLINDING; after the advisor review of the control results)
WHY 311 LOOKS NOISIER: the blank apertures (b0..b31 of pf/spec311/snr311_roll*.csv) follow a smooth monotonic ramp
across the dispersion direction, for 311 and for the blank positions alike (311 roll 1084: -505 nJy at -57 px to +427
at +57 px; roll 1088: +1091 to -397; blank_p0 1088 +1195 to -1112). Column profiles of data - model across 311's strip
(rows 950-1750 nm, blinded pixels excluded, all 8 exposures): linear slope +0.28-0.32e-3 counts/s/px in all six 1084
exposures (three SCAs: sky-fixed), -0.59/-0.61e-3 in both 1088 exposures; residual about the line 3.9-5.5e-3 (1084) and
~10e-3 (1088) rms, with one repeatable step near -40 px in 1084; no localized bump at the positions of the catalogued-
but-cut cluster seen in pf/spec311/overlay_0012.png (verdict: that cluster does not visibly contaminate the strip).
Consequence: the median pedestal is unbiased at the centre for a symmetric linear ramp (kept unchanged); the MAD noise of
the blank apertures is dominated by the ramp, i.e. 311's noise (384 / 798 nJy per bin) is OVERSTATED (conservative), and
the 311 > injection noise difference is a steeper ramp at 311. Method unchanged.
NEW POSITIVE CONTROL (ii-b), at 311's measured S/N: T5 and L5 re-injected at the matched positions 3-5, scaled by
min(13.2 / S/N_1084, 7.0 / S/N_1088) of the full-brightness injection at that position (p3 0.288, p4 0.641, p5 0.379);
classified with the full template set AND with the injected standard removed (T5.0 resp. L5.0 excluded).
PASS (gating, with i, ii, vi): T5-dimmed is "T" at >= 2 of 3 with the full set (type T3-T7) AND "T" at >= 2 of 3 with T5.0
excluded (type T4 or T6); L5-dimmed is "T" at 0 of 3 in both cases. The delta chi^2 values are reported as the scale a
real T dwarf at 311's S/N produces.
DETECTION CONDITION: if 311's zero-flux chi^2 (950-1750 nm) lies within the range of the 6 blank extractions in BOTH
rolls (1084 24-90 / 58 bins, 1088 13-193 / 57-58), the result is "not detected" (not "not T").
ROLL 1088: its per-bin noise is underestimated by up to 3.3x in chi^2 at some blank positions (iii); the both-rolls rule
stays (conservative); the report says so.
311 self-check at unblinding: blue-edge offset reported only (meaningless for a T dwarf's spectrum); centroid offset and
box/profile ratio reported as cross-checks, not gating.
AT UNBLINDING: freeze code (sha256) -> rerun 311's 8 tiles with only 311 unblinded (--blind = the other 25); the fitted
par must equal the blinded tiles' (the target strip is masked from the fit; any difference = bug, stop); classify with
the pre-registered S/N (1084 13.2, 1088 7.0) and threshold 25, not recomputed.
PSEUDO-TARGET _298 (advisor item; pf/spec311/dev/pseudo_298.png, pseudo_298_resid.png): its roll-1084 spectrum is ~3.5x the
catalogue SED below 1200 nm and falls to it by ~1350 nm; roll 1088 matches the catalogue. Cause: catalogued star
261p72x42y66_23 (F129 18.32, compact) has its trace 8 px across from _298's over rows 2507-2698 (SCA11; also SCA15); the
model's Gaussian core (sigma 0.63 px) has no PSF wings, so ~1% wing light of a 63x brighter star lands in _298's aperture.
The both-rolls rule caught it ("not T"). LIMITATION: unmodelled PSF wings of bright neighbours within ~10-20 px across.
For 311: no neighbour within +-12 px across is brighter than 311 (F129 23.38 and 24.11, roll 1084; 24.14, roll 1088),
and the +-60 px column profiles across its strip (above) show only the smooth ramp, no wing-shaped bump.

### SPECTRA CONTROL RESULTS, part 3: (ii-b) at 311's S/N (2026-12-11 ~13:20 UTC; 311 still blind)
pf/spec311/inject/summary_dim.csv/.txt. Scale factors (S8 rule, from each kind's own full-brightness S/N): T5 p3 0.288,
p4 0.641, p5 0.379; L5 p3 0.292, p4 0.653, p5 0.385. Resulting predicted S/N (1084 / 1088): 8.9-13.2 / 3.5-7.0.
T5-dimmed: "T", best T5.0, at 3/3 (full set; delta chi^2 +1053, +2252, +2611); with T5.0 excluded "T", best T6.0, at 3/3
(+734, +1698, +2239). L5-dimmed: "not T" at 3/3 in both cases (best L3/L4/L5 resp. L3/L4/L6; delta chi^2 -75, -186,
-188 / -75, -186, -171; one single-roll best of T0.0 in roll 1088 at S/N 3.6, p5). PASS.
SUMMARY OF GATES: (i) PASS, (ii) PASS 6/6, (ii-b) PASS, (vi) PASS; (iv) 0/26 "T", (v) 0/24 "T" -> threshold stays 25.

### SPECTRA AMENDMENT S9 (2026-12-11 ~13:40 UTC, PRE-UNBLINDING; advisor's final pre-unblinding review)
CORRECTION to S8's noise wording: the ramp inflates the blank-aperture MAD, but the direct test (iii) says the per-bin noise
is about right in roll 1084 (zero-flux chi^2/N 0.4-1.6 at the blank positions) and UNDERSTATED in roll 1088 (up to 3.3);
"overstated / conservative" is withdrawn. The classifier's rescaling by the best fit's reduced chi^2 (> 1) partly absorbs it.
CONTAMINATION TEST for a "T" call (the per-roll free normalisation hides a level change such as _298's): a "T" becomes
"inconclusive (contaminated)" if (a) in either roll the synthetic F129 or F158 / catalogue flux is outside 0.75-1.40
(limits from pf/spec311/ctrl_synth.csv, pseudo-targets F129 21-23: they pass 23/26; flagged _298, _263, _321), or (b) the
best fit's reduced chi^2 (both rolls) exceeds 4.0 (dimmed T5 injections 1.21-1.89; full-brightness 0.99-10.4 at S/N
20-60). Also reported, not gating: F106 ratios, Burgasser indices (H2O-J, CH4-J, H2O-H, CH4-H) of the combined spectrum.
UNBLINDING PROCEDURE (one script, tools/pf_spec_unblind.py, hashed with the inputs): (1) rerun 311's 8 tiles with
--blind=ALL on the frozen code -> pf/spec311/tiles_frozen; par must match pf/spec311/tiles (pre-S6 code) and the step-3
S/N must reproduce 13.2 / 7.0 (to 0.1); (2) rerun with --blind = the other 25 candidates (asserted: 25 names, 311 absent)
-> pf/spec311/unblind; par must equal (1) exactly; (3) extract, classify with S/N 13.2 / 7.0 and threshold 25 hard-coded,
apply the detection condition, the both-rolls rule, and the contamination test. The +-12 px blank apertures see 311's
own PSF for the first time (expected; no rule).
DRY RUN of tools/pf_spec_unblind.py steps (3) on pf/spec311/inject/T5d_p4 (UNBLIND_DRYRUN; no 311 pixel read;
pf/spec311/unblind_dryrun_log.txt): classifier "T" (T5.0, +2252); the dry run compares with 311's catalogue fluxes, so its
flux test read 0.638 = the dimming factor 0.641 and failed; against the injected template's own bands the ratios are
1084 F106/F129/F158 0.94/0.995/0.963, 1088 1.54/1.27/1.02 and red chi^2 1.89 -> the S9 contamination test PASSES a real T5
at 311's S/N (1088 F129 1.27 is the closest to a limit). Extraction vs injected spectrum, all kinds at p0/p3/p4, per band
(1000-1100, 1150-1350, 1450-1700 nm): 0.94-1.05 in roll 1084 at full brightness, 0.78-1.34 in roll 1088 (noise).
pf_spec_unblind.py added to frozen_code/SHA256SUMS.

### SPECTRA RESULT: 261p72x41y66_311 UNBLINDED (2026-12-11 ~14:10 UTC; one run of tools/pf_spec_unblind.py, frozen code)
Log pf/spec311/unblind_log.txt (code + input sha256 inside); outputs pf/spec311/unblind/ (spec311.png, spec311_roll*.csv,
result.json). Blind list 25 (311 absent); 0 blinded px in 311's tiles; par of all 8 tiles identical to the blinded run;
all pass.
DECISION (frozen rule): "T". Best template T6.0 in both rolls combined AND in each roll alone; type range (delta chi^2
<= 4) T6.0-T6.0; best non-T M7.0; delta chi^2 (non-T minus T) +3832.5 (both rolls, 115 bins), +1959.3 (1084, 58 bins),
+1191.8 (1088, 57 bins); reduced chi^2 of the best fit 1.50 (1084 alone 2.33, 1088 alone 0.66).
Detection: zero-flux chi^2 16490 / 58 (1084) and 3609 / 57 (1088), far outside the blank ranges.
Contamination test (S9): synthetic / catalogue F129 1.002 (1084), 0.992 (1088); F158 0.973, 0.994; red chi^2 1.50 -> pass.
Reported only: F106 ratio 1.049 (1084), 0.844 (1088); measured S/N at 1250 nm with 311 unblinded 13.2 (1084), 8.6 (1088)
(the pre-registered 13.2 / 7.0 were used); box/profile flux ratio 1.118 / 1.122; self-check centroid offsets -0.10 to
+0.02 px (edge offsets -14 to +6.5 rows, not meaningful for a T dwarf's spectrum, as pre-registered); Burgasser indices
mostly undefined at the 2-row binning (H2O-J 0.174 in 1084; H2O-H 0.365 / 0.371; CH4-H 0.333 / 0.373; CH4-J undefined).
Masked rows (subtracted model > 3x predicted, testable only once unblinded): 82 rows in roll 1084, all at 751-784 nm
except one at 1846 nm, i.e. outside the 950-1750 nm fit range; 0 in roll 1088.
CAVEATS for the report: roll 1088 per-bin noise understated by up to 3.3x in chi^2 at blank positions (iii); PSF wings of
bright neighbours are not modelled (no brighter neighbour within +-12 px of 311); the classification is against SpeX
dwarf standards at prism resolution (no gravity/metallicity analysis); 311 remains a CANDIDATE until a spectrum with
independent data (or proper motion) confirms it. Any change to the published entry (#273) needs a NEW go-ahead.
POST-UNBLINDING NOTES (not gating; advisor's final review):
- Type precision: T6 +- 1 subtype (control ii-b returned T6 for a T5 with T5.0 removed: the standards grid alone gives +-1).
  Chi^2 of each standard relative to T6, rescaled by T6's reduced chi^2 1.50: T5 +20.1, T7 +206, T4 +1051, T8 +739,
  T3 +1650, M7 +3833, L5 +5073, L9 +4873. With T6.0 excluded the rule still returns "T" (best T5.0, delta +3238).
  Report as "T6 (T5-T6 most likely; T7 disfavoured)".
- Roll 1088 blank noise fell from 749 to 606 nJy once the +-12 px apertures became live (the S/N at 1250 nm went 7.0 ->
  8.6); unexplained and immaterial: roll 1088's own delta chi^2 +1192 divided by the 3.3 understatement of (iii) is ~360.
- Box/profile flux ratio: 311 1.118 / 1.122 vs bright pseudo-targets 1.083 (16-84% 1.065-1.108, 75 exposure-spectra):
  mostly the generic unmodelled PSF wing, at most a small excess.
- WORDING CORRECTION to the CAVEATS above: "remains a CANDIDATE until a spectrum ... confirms it" is withdrawn (this IS a
  spectrum). What is missing: an independent reduction / instrument (this is one pipeline on one dataset, two rolls), and a
  distance or proper motion. Whether the entry drops "candidate" is the user's decision.

### SPECTRA AMENDMENT S10 (2026-12-11 ~07:55 UTC, PRE-UNBLINDING for 515 and 764: no pixel within +-10 px of any candidate's trace has been used or shown; every tile fit runs with --blind=ALL)
Scope: 261p72x39y69_515 and 261p72x42y67_764 (tier A, F129 23.08 / 23.09), prism, rules S1-S9 unchanged except as written here.
Both candidates' controls are completed and the code frozen (sha256, pf/spec2/frozen_code/) before EITHER is unblinded; each is
then unblinded once (tools/pf_spec_unblind2.py, separate logs). Work folder pf/spec2/. Frames: 29 OK prism detector-exposures
(pf/spec2/keys.txt, pf/spec_l2; delete when done).
CODE (defaults keep 311's behaviour; regression pf/spec2/regression.txt: 311's unblinded tiles re-extract to "T", T6.0, +3832.5,
and 3 of 311's tiles refitted on re-fetched frames give par identical to tiles_frozen): pf_spec_fm star_sigma reads PF_WIDTHS and
raises if an exposure has no width (sigma is never fitted); PF_REFIT158=1 also refits contaminants with F158 <= 24 (below);
pf_spec_inject TARGET/TILEDIR/OUT/dimming S/N from env; pf_spec_controls any SCA, (iv) range 21..PF_IV_MAX; pf_spec_pseudo
F129 limit PF_PSEUDO_MAX; pf_spec_field --tbv (blue-edge start drifting with v); new pf_spec_tb0 (start row from stacked star
profiles; the 50%-of-peak crossing is biased on the prism's slowly rising blue end, the 10% onset + 2 rows is used), pf_spec_hull.
PRE-FLIGHT (pf/spec2/preflight_*.txt, strip_*.txt): 515 on 1084 SCA02 v003 and 764 on 1084 SCA11 v001 run off the array -> out.
FIELD MODELS (pf/spec2/fm_p*, run_field*.sh; logs): joint per-detector fits put a second pointing group outside the search
window on 1088 SCA12/17/18, so those groups are fitted separately (deviation from S1 rule 2: same code and rules, one model per
pointing group). GEOMETRY RULE (written now, before any tile): a model is usable if its selected LOO rms is <= 0.5 px (a) and
<= 0.75 row (t_blue) with >= 8 distinct kept stars per group. Selected-degree LOO a / t_blue (px / rows):
  515: 1088 SCA12 g07x (0008-0009; 0007 left out: with it t_blue LOO 1.35-2.4, the first-of-group smear seen for 311) 0.10/0.22;
       1088 SCA12 g10 0.11/0.22; 1084 SCA04 0.04/0.07; 1084 SCA02 0.03/0.11.
  764: 1088 SCA17 g02 0.17/0.15; g04 0.43/0.55; 1088 SCA18 g10 0.28/0.37; 1084 SCA12 (both pairs, --tbv=-28) 0.08/0.11.
  DROPPED by the geometry rule: 1088 SCA18 g07 (0007-0009; a LOO 1.67, 1.53 without 0007; 7-8 stars).
HULL (pf/spec2/hull_*.txt): 515 inside in all; 764 OUTSIDE on 1088 SCA17 (both pointings, ~300 rows from the array edge,
nearest model star 645 px) -> S1 rule 3: those tiles count only if their tile check passes on >= 3 stars.
EXPOSURE QUALITY (S2 width rule, S4 flux rule exactly as applied to 311: width/doubling independent; flux over the whole group,
outlier dropped, remaining pair recomputed; pf/spec2/width_*.txt, fluxrule.txt): DROPPED 1088 SCA12 0011 (width +55%), 0010
(flux 0.44); SCA17 0004 (doubled 0.80, flux 0.43); SCA18 0011 (width +53%), 0010 (flux 0.54). SCA17 0003 KEPT (+27% over 0002,
but 0002 does not agree within 20% with the other pointing's median 1.26, so the pair rule does not drop it). 1084 pairs clean.
FINAL EXPOSURE LISTS (pf/spec2/specs_515.txt, specs_764.txt):
  515: roll 1088 = SCA12 0008, 0009, 0012 (3 x 190 s); roll 1084 = SCA04 v001 0001-0002, SCA02 v004 0001-0002 (4 x 699 s).
  764: roll 1088 = SCA17 0002, 0003, 0005, 0006 (hull rule 3), SCA18 0012 (5 x 190 s); roll 1084 = SCA12 v002 and v003 pairs (4 x 699 s).
NEIGHBOURS (catalogue only):
- 764, unmerged raw source 1.4" away (262.926675 +73.162600; F158 ~23, sub-PSF; on 764's trace, 13 rows along): detected in 5
  visits on 2026-10-10 only; none of the 37 later visit-filter detections of 764 (Oct 14, 29, Nov 6, Dec 1) shows it
  (pf/spec2/art764.txt). A transient gone >= 3 days before roll 1088 (Oct 17): NOT modelled. Reported as a caveat.
- 764, sid 400 (F129 25.13, F158 23.86, r50 0.20; 3 px across, 126 rows along in roll 1088, overlapping ~1/3 of the trace): the
  refit cut F129 <= 24 would leave it at catalogue x s. RULE: for 515 and 764 (and their controls) contaminants are refitted if
  F129 <= 24 OR F158 <= 24 (PF_REFIT158=1).
- 515, sid 51 (F129 21.66, extended r50 0.41", 4 px across, 174 rows along in roll 1088, both pointings): its trace overlaps only
  515's blue end (t ~ -30 .. -4, ~760-830 nm, outside the 950-1750 nm fit range) by catalogue geometry. ROLL COVERAGE RULE (all
  candidates from now on): a roll counts (its own S/N, the per-roll T requirement) only if >= 75% of its 950-1750 nm bins are
  finite after masking; otherwise it is reported and the decision uses the other roll alone (single-roll reporting, S4).
GO AND DECISION ADDITIONS (advisor): step 3 as before (blank apertures after subtraction); extract only if the rolls combined
reach S/N >= 5 at 1250 nm, else the candidate is NOT unblinded ("not extracted: S/N"). A "T" call further needs >= 1 roll with
its own S/N >= 5 (if none, "inconclusive (no roll at S/N 5)"); the classifier's per-roll requirement applies to every roll >= 5.
CONTROLS, per candidate, all gating as for 311 unless stated: pseudo-targets within 150" on the candidate's final exposures,
F129 18-24 (PF_PSEUDO_MAX=24): (i) flux 0.90-1.10 per roll and band with n >= 10 (if a roll/band has n < 10, RMAX is widened
to 250" once); (vi) self-check as S6; (iv) F129 21-24, reported, a "T" counts as a null. Injections at the candidate's F129: 3
clean + 3 positions with the candidate's own contamination score (S7); T5, M5, L5, flat, blank; (ii) as S7; (v) as S5 (threshold
raised above the largest null delta chi^2 if any null is "T"); (iii) blank chi^2 ranges -> the detection condition; (ii-b) T5
and L5 dimmed to the candidate's step-3 per-roll S/N at the 3 matched positions, as S8. S9 contamination test unchanged (F129,
F158 ratios 0.75-1.40, red chi^2 <= 4.0), but if the dimmed T5 fails it at >= 2 of 3 positions, the flux limits become the
5-95% range of that candidate's (iv) pseudo-targets, before unblinding.
INDEPENDENCE: each candidate stands on its own controls; no stacking of candidates (a stack would be a new analysis with its own rule).
S10 TILES AND STEP 3 (2026-12-11, still blind; pf/spec2/t515/tiles, t764/tiles, logs there): 515: 7/7 tiles PASS (check stars
1-2 per tile; |dt| <= 1.0 row); reduced chi^2 on fit pixels 7.6-9.0 (1084) and 2.5-2.6 (1088). 764: 1084 SCA12 4/4 PASS, SCA18 0012
PASS; SCA17 0002 and 0006 FAIL (star_dt), and all four SCA17 tiles have 1 check star (< 3) while 764 lies outside the SCA17 star
hull -> S1 rule 3 drops the four SCA17 exposures. FINAL: 515 = 3 (1088) + 4 (1084) exposures; 764 = 1 (1088, SCA18 0012) + 4 (1084).
STEP 3 (pf/spec2/t*/snr*.txt; blank apertures after contamination subtraction, target blinded): 515 predicted 1988 nJy, noise
163 (1084) / 232 (1088) nJy -> S/N 12.2 / 8.6 (combined 14.9); 764 predicted 1998 / 1972 nJy, noise 124 / 353 nJy -> S/N 16.1 / 5.6
(combined 17.0). GO for both; both rolls >= 5 in both, so a "T" call needs the T best fit in each roll. 764's roll 1088 is ONE
exposure (no cross-exposure clipping): reported as such. These S/N values are the pre-registered ones for the decision.
S10 CONTROL RESULTS (2026-12-11 ~08:50 UTC; 515 and 764 still blind; pf/spec2/t*/ctrl.txt, inject/summary*.txt, s9check.txt):
(i) synthetic / catalogue flux, median per roll and band: 515 (n 76-80) 1084 F106 1.043, F129 1.051, F158 0.964; 1088 0.991,
    1.051, 0.965. 764 (n 14-24) 1084 1.009, 1.010, 0.925; 1088 0.958, 1.055, 0.948. PASS (all within 0.90-1.10, n >= 10).
(vi) self-check F129 <= 21: 515 roll 1084 67 tiles |dt| 0.45, |dx| 0.03, 7% > 1.5; roll 1088 69 tiles 0.51, 0.04, 14%. 764 roll
    1084 30 tiles 0.30, 0.03, 0%; roll 1088 7 tiles 0.36, 0.02, 0%. PASS.
(iv) pseudo-targets F129 21-24: 515 52 -> 51 "not T", 1 inconclusive (_109, L9, -2.8), 0 "T"; 764 15 -> 14 "not T", 1 inconclusive
    (_431, -23.4), 0 "T". Ripple median rms 0.025 / 0.016.
(ii) T5 at the candidate's F129, 3 clean + 3 matched positions: "T", best T5.0, 6/6 for both (delta chi^2 515 +348..+2470,
    764 +2290..+4791). PASS. (515 positions 0, 2, 5 lost 1084 tiles to the tile check -> single-roll fits, still T5.)
(v) nulls (M5, L5, flat, blank; 24 each): 0 "T" for both; largest null delta chi^2 515 +0.5 (blank p3), 764 +0.3 (blank p3).
    Threshold stays 25.
(iii) blank zero-flux chi^2 / bins: 515 roll 1084 44-179 / 57-58 (4 positions), roll 1088 60-128 / 60-62; 764 roll 1084 67-108 /
    61, roll 1088 37-118 / 53-59. These are the detection-condition ranges. (515 1084 up to 3.1x: noise understated at p3.)
    NOTE: in roll 1088 the injection positions of 764 reach S/N 3.0-4.9 vs 764's own 5.6 (their surroundings are noisier).
(ii-b) dimmed to step-3 S/N (515 1084 12.2 / 1088 8.6; 764 16.1 / 5.6). AMENDMENT: factor capped at 1 (never brightened; 311's
    factors were all < 1, so 311 is unaffected); applied factors 515 p3 0.72, p4 0.72-0.85, p5 0.92-1.00; 764 p3 1.00, p4 0.86-1.00,
    p5 0.93-1.00 (per exposure as logged). T5d: "T" at 3/3 for both, full set (best T5.0; 515 +348..+1315, 764 +1668..+3154) and
    with T5.0 excluded (best T6.0). L5d: 0/3 "T" in both cases (515 one inconclusive, -4.3). PASS.
S9 on T5d (synthetic / injected): 515 F129 0.82-1.15, F158 0.78-1.04, red chi^2 1.22-1.73; 764 F129 0.85-1.04, F158 0.92-1.16,
    1.12-1.64 -> a real T5 at the candidates' S/N passes; S9 limits unchanged (0.75-1.40, red chi^2 <= 4.0).
GATES: (i), (ii), (ii-b), (vi) PASS for both; (iv) 0 and (v) 0 "T". Next: re-run regression, freeze code, blinded tiles with the
frozen code -> t*/tiles_frozen (par must equal t*/tiles), configs, then unblind each once.
S10 PRE-UNBLINDING NOTES (2026-12-11 ~09:10 UTC; advisor review of the control results):
- 515 SCA12 0007-0009 as a THREE-exposure group (S2/S4 as written; 0007 measured from the first-pass star table, copied to
  pf/spec2_aux/ so it cannot feed PF_WIDTHS): widths 0007 0.721, 0008 0.757, 0009 0.861 (0009 +16.5% over the others' median:
  kept); flux 0007 0.63 -> DROPPED (it also has no usable geometry); 0008/0009 kept. Final list unchanged.
- Injection tiles failing the tile check (515): positions 0, 2, 5 lost 1084 tiles (dk / dt at the grid edge, star_dt) and some
  1088 0012 tiles (star_dt); only positions 1, 3, 4 tested both rolls at full brightness. 764: all injection tiles pass.
- 764 roll 1088 (SCA18 0012, one exposure): sid 400 is selected by the F158 refit rule but its trace is mostly inside the target
  mask (trace S/N < 10 on usable pixels), so it is held at s x catalogue SED (not refitted). Caveat for the 1088 roll's red end.
- Code frozen: pf/spec2/frozen_code/SHA256SUMS (11 tools incl. pf_spec_unblind2.py b3f9249f...); 311 regression rerun after the
  last edit (pf/spec2/regression2.txt: T, T6.0, +3832.5; refitted tiles identical). Freeze runs through the unblinding script
  (all 26 blinded): par identical to t*/tiles, step-3 S/N reproduced (515 12.20 / 8.57; 764 16.10 / 5.59).
- Configs (hashed at unblinding): 515 S/N 12.2 / 8.6, blank 1084 44-179, 1088 60-128; 764 S/N 16.1 / 5.6, blank 1084 67-108,
  1088 37-118; both threshold 25, flux 0.75-1.40, red chi^2 <= 4.0.
- Dry runs on T5d_p4 (no candidate pixel): 515 "T" T5.0 +1315.2 (S9 flux test vs 515's catalogue reads low by the dimming /
  template-shape mismatch -> "inconclusive (contaminated)", as in 311's dry run; against the injected bands it passes, s9check);
  764 "T" T5.0 +1668.4, S9 pass. Next: unblind 515 once, then 764 once.

### SPECTRA RESULT (S10): 515 and 764 UNBLINDED (2026-12-11 ~09:00 UTC; one run each of tools/pf_spec_unblind2.py, frozen code)
Logs pf/spec2/t515/unblind515_log.txt, pf/spec2/t764/unblind764_log.txt (code, config and input sha256 inside); outputs
pf/spec2/t*/unblind/ (spec*.png, spec*_roll*.csv, result.json). Blind list 25 each; par of all tiles identical to the frozen
blinded run; all tiles pass; both rolls counted (bins finite 1.00 / 1.00 for 515, 1.00 / 0.95 for 764).
261p72x39y69_515: DECISION "T". Best T5.0 in the rolls combined (range T5.0-T5.0) and in roll 1084; roll 1088 best T6.0 (range
  T5-T6); best non-T M7.0; delta chi^2 +1330.2 (both, 119 bins), +714.3 (1084), +460.0 (1088); reduced chi^2 3.58 (1084 alone
  5.52, 1088 1.80). Zero-flux chi^2 14448 / 57 and 2987 / 62 (blank ranges 44-179, 60-128). S9: synthetic / catalogue F129 1.096 /
  1.098, F158 1.053 / 1.034 (1084 / 1088), red chi^2 3.58 <= 4.0 -> pass. Reported: F106 1.026 / 1.043; S/N at 1250 measured
  unblinded 12.3 / 7.8; masked rows 96 in roll 1088 (subtracted model > 3x predicted); box/profile 1.116 / 1.219; centroid
  self-check -0.17..+0.10 px; Burgasser H2O-J 0.153 / 0.157, H2O-H 0.447 / 0.588, CH4-H 0.526 / 0.964.
261p72x42y67_764: DECISION "T". Best T7.0 combined (range T7.0-T7.0) and in roll 1084; roll 1088 best T6.0; best non-T M7.0 (1088:
  L4.0); delta chi^2 +3667.9 (both), +3148.1 (1084), +303.4 (1088, one exposure); reduced chi^2 1.76 (1.93 / 1.30). Zero-flux
  chi^2 14985 / 61 and 1149 / 58. S9: F129 0.972 / 1.152, F158 0.862 / 1.212, red chi^2 1.76 -> pass. Reported: F106 0.928 / 0.78;
  S/N measured unblinded 16.9 / 4.8 (pre-registered 16.1 / 5.6 used); masked rows 9 (1084); box/profile 1.014 / 1.086; Burgasser
  H2O-J 0.080 / 0.093, CH4-J 0.328 / 0.419, H2O-H 0.606 / 0.121, CH4-H 0.402 / 0.170.
POST-UNBLINDING NOTES (not gating; pf/spec2/post/types*.txt, copy of pf_spec_types.py): rescaled chi^2 relative to the best:
  515: T6 +7.1, T7 +65.6, T4 +333, T8 +305, M9 +1522, L9 +1500 -> "T5 (T5-T6 most likely; T4 and T7 disfavoured)"; with T5.0
  removed the rule still returns "T" (best T6.0, +1247.7). The 1084 roll's reduced chi^2 5.5 comes from the J peak (1.27 um)
  standing above T5 and T6 (visible in spec515.png); not investigated further (post-unblinding).
  764: T6 +53.5, T8 +216, T5 +223, M9 +4038 -> "T7 (T6-T7; T5 and T8 disfavoured)"; with T7.0 removed "T" (best T6.0, +2480.4).
  Precision of the standards grid +-1 subtype (S8 control (ii-b) returned T6 for a T5 with T5 removed).
CAVEATS: one pipeline on one dataset per candidate (two rolls each); 764's roll 1088 is ONE 190-s exposure (S/N 4.8 measured,
  below 5 once unblinded; the pre-registered 5.6 was used, as for 311) with sid 400 held at catalogue x s; 764's Oct-10
  transient neighbour not modelled (gone by Oct 14); 515's roll 1088 has sid 51's trace on its blue end (96 rows masked, all at
  750-821 nm, outside the fit range: pf/spec2/post/masked515.txt); PSF wings unmodelled; SpeX dwarf standards only (no gravity/metallicity); no distance or PM.
  Do NOT rerun pf_spec_unblind2.py on either config (it overwrites the hashed logs). Any change to the Skydex entry needs a NEW
  go-ahead from the user.

CORRECTIONS TO THE S10 NOTES (2026-12-11 ~09:40 UTC, after both unblindings; the record above is left as written):
- Time stamp: "S10 PRE-UNBLINDING NOTES" says ~09:10 UTC; it was written just before the 515 run, which started 08:57:38 UTC
  (date -u). Both unblinding logs hash PLAN.md as 4a1ae33ba7ebab4f... = the bytes before "\n### SPECTRA RESULT (S10)", i.e.
  those notes are inside the hashed plan. The 311 cut (first 68,036 bytes) still reproduces 311's logged hash.
- 515 injections: from t515/inject/summary.csv, positions 0, 1, 3, 4 have both rolls (position 0 lost 3 of its 7 tiles but kept
  both rolls); positions 2 and 5 lost every 1084 tile and tested roll 1088 only. So "only positions 1, 3, 4" above is wrong: 4 of
  6 positions tested both rolls; T5 was called "T" at 6/6 (2 of them on roll 1088 alone).
- 764 sid 400: the refit log says "0 sources F<=24 mostly masked", so the stated reason ("mostly inside the target mask") is
  not supported. sid 400 was selected by the F158 rule but not refitted: either its trace does not reach the tile or its trace
  S/N on usable pixels is < 10 (pf_spec_fm.refit_contaminants); not resolved further. It is held at s x catalogue SED.
- 764 injections, roll 1088 alone: injected T5 at the pre-registered S/N gave per-roll S/N 3.0-4.9 and best T5/T6/T7.
- Unblinding logs sha256: unblind515_log.txt 5f48171d2bf3cd60..., unblind764_log.txt fac0ca54c083a4f5...; copies of the logs
  and result.json in pf/spec2/backup/.

### SPECTRA AMENDMENT S11 (2026-12-11 ~15:40 UTC, PRE-UNBLINDING for the six remaining tier-A candidates: no spectral pixel of any exposure hosting them has been read; only 845's catalogue pre-flight and strip listing have run)
User (2026-12-11 ~15:35 UTC): "let's finish extracting and analyzing the spectra for the remaining Tier A T-dwarf candidates".
Scope: 261p72x40y69_845 (F129 23.54), 261p72x38y67_1298 (24.28), 261p72x42y64_5994 (24.48), 261p72x35y66_1274 (24.49),
261p72x32y66_1495 (24.52), 261p72x35y66_1238 (24.70); prism; rules S1-S10 unchanged except as written here. Work folder
pf/spec3/ (one subfolder t<sid>/ per candidate; pf/spec2 and pf/spec311 are not written to). Code: the 11 tools frozen in
pf/spec2/frozen_code/SHA256SUMS are unchanged (checked 15:25 UTC); if any tool is edited, the 311 regression (as
pf/spec2/regression2.txt) is rerun and the code re-frozen to pf/spec3/frozen_code before any control of these six is run.
ORDER: for every candidate the pre-flight, field models, exposure-quality rules, blinded tiles and the FINAL exposure list
come first; then step 3 for each. Controls are run only for candidates that pass step 3. Each candidate that passes is
unblinded once (pf_spec_unblind2.py with its own config in pf/spec3/t<sid>/), after its own controls pass and an advisor review.
PILOT: all six were NO-GO in the pilot (predicted S/N with contamination NOT modelled: 845 4.3; the five at F129 24.3-24.7
1.5-2.2). Step 3 (blank apertures after contamination subtraction, target blinded) decides, with the S10 rules verbatim:
extract only if the rolls combined reach S/N >= 5 at 1250 nm, else "not extracted: S/N" (the candidate is NOT unblinded);
a "T" call needs >= 1 roll with its own S/N >= 5 (else "inconclusive (no roll at S/N 5)"); the per-roll T requirement applies
to every roll >= 5; roll coverage rule (>= 75% of 950-1750 nm bins finite) as S10. Expectation stated now: from 515's measured
step-3 S/N (14.9 combined at F129 23.08), flux scaling alone gives ~9.6 for 845 and ~4-5 for the F129 24.3-24.7 five, so
several of the faint five are expected to stop at step 3.
FIELD MODELS (declared before any frame is fetched; S1 rules, S10 geometry rule: selected LOO rms <= 0.5 px in a and
  <= 0.75 row in t_blue with >= 8 distinct kept stars per group; one model per pointing group; existing pf/spec2 models are
  reused only for the same pointing group, else refitted in pf/spec3): exposures with eng_q SUSPECT are out (as 311's
  0001). First-of-group rule: if a group's first exposure pushes t_blue LOO above 0.75 row, refit without it and that
  exposure is dropped (no usable geometry), as 515's 0007. A 1084 pair with < 8 distinct kept stars is fitted jointly with the
  same detector's adjacent visit pair (per-exposure offsets). Starting values from pf_spec_a0.py on new detectors; blue-edge
  start from pf_spec_tb0.py, as S10.
EXPOSURE QUALITY: S2 width rule and S4 flux rule exactly as S10 (per pointing group); hull rule (S1 rule 3) and tile check as
  S10. The FINAL exposure list of each candidate is written to pf/spec3/t<sid>/specs_final.txt and into this PLAN BEFORE its
  step-3 S/N is computed, and is not revisited after step 3 whatever the S/N.
CONTROLS (candidates passing step 3): as S10 (pseudo-targets PF_PSEUDO_MAX=24, (i) n >= 10 per roll and band with one
  widening to 250"; (iv) F129 21-24, PF_IV_MAX=24; (vi); injections at the candidate's F129, 3 clean + 3 at its own
  contamination score; T5, M5, L5, flat, blank; (ii), (v), (iii), (ii-b) dimmed to the candidate's step-3 per-roll S/N with
  the factor capped at 1; S9 test with S10's fallback). ADDITION: if fewer than 15 (iv) pseudo-targets survive the cuts at
  150", (iv) is widened to 250" once; (iv) results are also reported separately for F129 >= 23 (near 845, the catalogue count
  within 150" before the on-array/hull cuts is 27 at F129 21-24 but 8 at 23-24).
WORDING OF OUTCOMES (fixed now; every outcome is reported in the PLAN and to the user, including no-go):
  - step 3 < 5: "not extracted: the prism S/N after contamination subtraction is X (< 5)"; stays a photometric candidate.
  - "T": "passes the same test as 515 and 764" (no "confirmed" wording without the user's choice).
  - "not T": "the prism does not support a T type"; quoted with (ii-b)'s recovery of a dimmed T5 at the candidate's S/N (k/3);
    never called a rejection unless (ii-b) recovered 3/3 and the best non-T beats every T by >= 25 in chi^2 in each counted roll.
  - "inconclusive" (any of the existing kinds): reported as such, with the reason.
  Any change to the Skydex entry needs a NEW go-ahead from the user for that PR.
INDEPENDENCE: each candidate stands on its own controls; no stacking of candidates.
845 PRE-FLIGHT (pf/spec3/preflight_845.txt, strip_845.txt; catalogue + WCS only): roll 1088: SCA15 0001 (SUSPECT -> out),
  0002, 0003 (x0 1958, y0 1375); SCA15 0004-0006 (x0 3855, y0 1388; trace + blank columns end at 3875, on the array).
  roll 1084: SCA05 v001 pair (x0 537, y0 1322); SCA03 v004 pair (x0 2945, y0 3123). Footprints 100% in 1.2.0 cells; no raw
  F129 <= 24 detection without a sources.parquet match. NEIGHBOURS: roll 1088: sid 237 (F129 24.25, F158 23.61, F184 23.17,
  r50 0.42", red extended) 1.4 px across, 43 rows along, on 845's trace in both pointings; refitted under PF_REFIT158. Also
  sid 340 (F158 24.34; 8 px, 27 rows), sid 464 (F129 24.71; 6 px, 78 rows). Roll 1084: only sid 1031 (F129 25.63; 2.4 px,
  67 rows). Expectation: roll 1088 contamination-limited; roll 1084 may carry the decision alone (single-roll reporting, S4).
S11 FIELD MODELS AND EXPOSURE QUALITY (2026-12-11 ~15:52 UTC; all six still blind; written before any tile result). 72 OK prism
frames fetched (pf/spec3/keys.txt; pf/spec_l2; delete when done). 31 pointing groups (pf/spec3/groups.txt), driver
pf/spec3/bin/group.sh (pf_spec_a0 MAGLIM 19, smallest-rms plane -> pf_spec_tb0 -> pf_spec_field 18.5 -> pf_spec_width -> S4 flux
rule; the S4 rule was re-implemented in pf/spec3/bin/fluxrule.py and reproduces pf/spec2/fluxrule.txt exactly on four S10 groups);
rule table pf/spec3/bin/rules.py -> pf/spec3/rules_pass1.txt; retries pf/spec3/fm/retry.txt.
- Geometry rule PASS on 26 groups as first fitted. Starting-value retries (no pixel of any candidate used; stars only):
  1084 SCA03 v004 t_blue LOO 7.1 rows -> with --tbv=-28 (as S10's SCA12) 0.18 PASS; 1088 SCA07 g01 and SCA08 g10: 0 stars kept
  at every a0 start -120..+60 (step 20), frames normal (finite, background 0.69-0.76 DN/s) -> NO MODEL: those exposures are out
  (1495 loses roll 1088). First-of-group rule: 1088 SCA15 g04 (t_blue LOO 0.83 with 0004, 0.69 without) and SCA16 g07 (a/t_blue
  0.66/0.80 with 0007, 0.25/0.68 without) -> 0004 and 0007 dropped, models fitted without them.
- Exposure drops (pf/spec3/dropped.txt): width/doubling/flux as S10: 1088 SCA01 0010 (flux 0.48), 0011 (width +54%); SCA02 0007
  (flux 0.70); SCA04 0004 (doubled), 0007 (flux 0.73), 0008 (width +23%), 0009 (width +44%), 0010 (flux 0.48), 0011 (width +62%);
  SCA11 0010 (flux 0.42), 0011 (width +49%); SCA15 0004 (doubled); SCA16 0004 (doubled). Pair rule (S2, groups 0002/0003):
  SCA01 0003 +25% over 0002, 0002 within 8% of the other pointing (median 0.687) -> 0003 DROPPED; SCA04 0003 +27%, 0002 within 9%
  of the other pointings pooled (0.840; reading for a detector with three other pointings) -> DROPPED; SCA15 0003 +32%, but
  0002 is 34% below the other pointing (1.116) -> KEPT (as S10's SCA17 0003). All 1084 pairs clean (flux 0.996-1.004).
- Model per group: pf/spec3/models.txt; widths used by the tiles: pf/spec3/widths/ (copies of the used models' widths only).
- Candidate lists before the tile check (pf/spec3/t*/specs_all.txt): 845 = 1088 SCA15 0002, 0003, 0005, 0006 + 1084 SCA05 v001,
  SCA03 v004 pairs (8); 1298 = 1088 SCA02 0008, 0009, SCA11 0012 + 1084 SCA01 v003, v004, SCA03 v005 pairs (9); 5994 = 1088 SCA16
  0005, 0006, 0008, 0009 + 1084 SCA18 v002-v004, SCA05 v007, SCA10 v008 pairs (14); 1274 = 1088 SCA04 0002, 0005, 0006, 0012 +
  1084 SCA02 v006, v007 pairs (8); 1495 = 1084 SCA04 v005, SCA01 v007, v008 pairs (6; roll 1088 none); 1238 = 1088 SCA01 0002,
  0012, SCA04 0005, 0006 + 1084 SCA02 v005, SCA11 v007 pairs (8).
- HULL (pf/spec3/t*/hull.txt): outside the model's star hull (S1 rule 3: tile counts only with >= 3 check stars): 845 1088
  SCA15 0005/0006 and 1084 SCA03 v004; 1298 1084 SCA01 v004; 1274 1088 SCA04 0012; 1495 1084 SCA04 v005 and SCA01 v007; 1238
  1088 SCA01 0002 and 0012, 1084 SCA11 v007. All traces on the array.
- Tiles: pf/spec3/bin/run_tiles.sh (= S10's with PF_WIDTHS=pf/spec3/widths/*, PF_REFIT158=1, --blind=ALL) -> pf/spec3/t*/tiles.
S11 TILES AND FINAL EXPOSURE LISTS (2026-12-11 ~15:55 UTC; all six still blind; written BEFORE any step-3 S/N is computed; not revisited
after step 3). Tile summaries pf/spec3/t*/tiles_summary.txt (pf/spec3/bin/tilesum.py: tile_pass AND (inside hull OR >= 3 check stars)).
  845: 4 of 8 tiles used; roll 1088 2, roll 1084 2; list pf/spec3/t845/specs_final.txt:
     801:001_0002_w15 801:001_0003_w15 414:001_0001_w05 414:001_0002_w05 
  1298: 7 of 9 tiles used; roll 1088 3, roll 1084 4; list pf/spec3/t1298/specs_final.txt:
     801:001_0008_w02 801:001_0009_w02 801:001_0012_w11 414:004_0001_w01 414:004_0002_w01 414:005_0001_w03 414:005_0002_w03 
  5994: 0 of 14 tiles used; roll 1088 0, roll 1084 0; list pf/spec3/t5994/specs_final.txt:
      
  1274: 4 of 8 tiles used; roll 1088 0, roll 1084 4; list pf/spec3/t1274/specs_final.txt:
     414:006_0001_w02 414:006_0002_w02 414:007_0001_w02 414:007_0002_w02 
  1495: 2 of 6 tiles used; roll 1088 0, roll 1084 2; list pf/spec3/t1495/specs_final.txt:
     414:008_0001_w01 414:008_0002_w01 
  1238: 4 of 8 tiles used; roll 1088 2, roll 1084 2; list pf/spec3/t1238/specs_final.txt:
     801:001_0005_w04 801:001_0006_w04 414:005_0001_w02 414:005_0002_w02 
  Failures: 845 1088 SCA15 0005/0006 and 1084 SCA03 v004 pair pass the tile check but lie outside their model's star hull with
  0-1 check stars (S1 rule 3). 1298 1084 SCA01 v003 pair FAIL star_dt (4 check stars, |dt| 3.4-3.5 rows). 1274: all four 1088
  SCA04 tiles FAIL star_dt (1 check star each, |dt| 5-10 rows) -> roll 1088 none. 1495: SCA04 v005 and SCA01 v007 pairs outside
  the hull with 0 check stars -> roll 1084 = SCA01 v008 pair only (roll 1088 already none: no field model). 1238: 1088 SCA01
  0002 outside the hull (1 check star), 0012 FAIL (dx, dt); 1084 SCA11 v007 outside the hull (0 check stars).
  5994: ALL 14 tiles FAIL on dk (dispersion-scale offset at or beyond the +-0.010 grid edge in every tile of both rolls; the
  1084 SCA05 v007 and SCA10 v008 tiles also run dx/dt to the grid edge with s ~ 0). Its tiles hold ~400 sources (twice the
  others). Outcome fixed now: 5994 "not extracted: no exposure passes the tile check"; not investigated further (no rule change).
  Roll counting (S10 rule) applies at step 3; a roll with 0 exposures is absent.
S11 STEP 3 (2026-12-11 ~15:56 UTC; blank apertures after contamination subtraction on the blinded tiles, final lists only;
pf/spec3/t*/snr*.txt; tools/pf_spec_extract.py --use=<final list>). These S/N values are the pre-registered ones for the decision.
  845: roll 1084 predicted 1304 nJy, noise 190 -> S/N 6.9 (2 exp); roll 1088 1335 / 292 -> 4.6 (2 exp); combined 8.3 -> GO.
       Roll 1088 < 5, so a "T" call needs the T best fit in roll 1084 (single-roll reporting, S4); roll 1088 shown as a check.
  1298: 1084 663 / 181 -> 3.7 (4 exp); 1088 660 / 278 -> 2.4 (3 exp); combined 4.4 -> NOT EXTRACTED (S/N < 5).
  1274: 1084 541 / 153 -> 3.5 (4 exp); no roll 1088 -> NOT EXTRACTED (S/N 3.5).
  1495: 1084 549 / 214 -> 2.6 (2 exp); no roll 1088 -> NOT EXTRACTED (S/N 2.6).
  1238: 1084 450 / 124 -> 3.6 (2 exp); 1088 451 / 535 -> 0.8 (2 exp); combined 3.7 -> NOT EXTRACTED (S/N 3.7).
  5994: not extracted (no tile passes; above).
  The four NOT EXTRACTED candidates and 5994 are not unblinded; they stay photometric candidates. Only 845 goes on to its
  controls (S10 list with the S11 additions), then a frozen-code unblinding once.
S11 CONTROL RESULTS FOR 845 (2026-12-11 ~16:10 UTC; 845 still blind; pf/spec3/t845/ctrl*.txt, inject/summary*.csv, analyse*.txt,
s9check.txt). Target contamination score 15.99 (pf_spec_inject score); injection positions pf/spec3/t845/inject/positions.csv
(clean 0-2 score 0.43-0.66; matched 3-5 15.96-16.01). Pseudo-targets: 21 within 150" (14 at F129 21-24 < 15 -> (iv) widened to
250" once, as S11: 46 pseudo-targets, 28 at 21-24, 11 at >= 23); (i) evaluated on the 150" set.
(i) synthetic / catalogue, median per roll and band (150", n 16-20): 1084 F106 0.999, F129 1.039, F158 0.923; 1088 0.981, 1.076,
    0.945 -> PASS (all 0.90-1.10, n >= 10). (250" set, n 40-44: 1.029, 1.073, 0.932; 1.013, 1.079, 0.951.)
(vi) self-check F129 <= 21 (250" set): 1084 35 tiles |dt| 0.29, |dx| 0.03, 0% > 1.5; 1088 33 tiles 0.37, 0.08, 0% -> PASS.
(iv) F129 21-24 (250"): 28 -> 27 "not T", 1 inconclusive (_462, F129 23.90, best M7, delta chi^2 -19.3), 0 "T". F129 >= 23: 11,
    0 "T". Ripple median rms 0.023.
(ii) T5 at F129 23.54, 6 positions: "T" 6/6 (best T5.0 at 5, T6.0 at 1; delta chi^2 +172..+735). Positions 2 and 5 lost 1-2
    1088 tiles (position 5 tested roll 1084 alone). PASS.
(v) nulls M5, L5, flat, blank (24): 0 "T"; L5 inconclusive at 0, 3, 5 (largest delta chi^2 +8.6 at L5 p5), blanks all
    inconclusive. Threshold stays 25.
(iii) blank zero-flux chi^2 / bins: roll 1084 54-225 / 59-60; roll 1088 67-169 / 60-62 (detection-condition ranges).
    NOTE: the injection positions reach roll-1084 S/N 3.8-5.0 (845's own 6.9) and roll-1088 2.6-6.2 (845: 4.6).
(ii-b) dimmed to 845's step-3 S/N (1084 6.9, 1088 4.6): the capped factor is 1.000 at every exposure of positions 3-5 (their
    own S/N is already lower), so T5d = T5 and L5d = L5 there. T5d "T" 3/3 (best T5.0; with T5.0 excluded best T6.0, "T" 3/3);
    L5d 0/3 "T" (2 inconclusive, 1 "not T"). PASS.
S9 on T5d (synthetic / injected): p3 1084 F129 0.904 F158 0.828, 1088 1.239 / 0.924, red chi^2 1.98; p4 1084 1.250 / 1.492 (F158
    above 1.40), 1088 0.988 / 1.022, 1.72; p5 1084 0.934 / 0.813, 3.85. Fails at 1 of 3 (< 2) -> S9 limits unchanged (0.75-1.40,
    red chi^2 <= 4.0).
GATES: (i), (ii), (ii-b), (vi) PASS; (iv) 0 and (v) 0 "T". Code: tools unchanged (11/11 match pf/spec2/frozen_code; copied to
pf/spec3/frozen_code/SHA256SUMS), so no regression rerun is needed. DECISION RULE FOR 845 (from S10/S11): roll 1088 S/N 4.6 < 5,
so only roll 1084 must give the T best fit; roll 1088 is reported as a check. Next: blinded tiles with the frozen code
(tiles_frozen, par must equal tiles), dry run on T5d_p4, config pf/spec3/t845/unblind_config.json, advisor, unblind once.
S11 PRE-UNBLINDING NOTES FOR 845 (2026-12-11 ~16:14 UTC; advisor review of the control results; 845 still blind):
- Freeze run (UNBLIND_FREEZE, all 26 blinded, frozen code): par of all 4 tiles identical to pf/spec3/t845/tiles; step-3 S/N
  reproduced (6.87 / 4.57). Config pf/spec3/t845/unblind_config.json sha256 87df5cb3503acb7f...: snr 1084 6.9 / 1088 4.6, threshold
  25, blank 1084 54-225, 1088 67-169, flux 0.75-1.40, red chi^2 <= 4.0, frozen_code pf/spec3/frozen_code (= pf/spec2's hashes).
- Dry run on T5d_p4 (no candidate pixel): classifier "T" (T5.0, +444.3; roll 1084 alone +325.9), FINAL "inconclusive
  (contaminated)": synthetic / 845-catalogue 1084 F158 1.642 (F129 1.25, F106 1.45), box/profile 1.385; against the injected
  bands 1084 F158 1.49 (s9check). This is a live outcome for 845 and will be reported as is.
- Decision basis: the required roll 1084 is ONE detector and pointing (SCA05 v001, 2 x 699 s, no dither between them). Roll 1088
  (SCA15 0002/0003, inside the hull) has 0 check stars in both tiles; the nearest model stars are ~930 px away.
- Pair-rule dependency: 0003 was KEPT on SCA15 but DROPPED on SCA01 and SCA04; the outcome followed which other pointings had
  been fetched and how their widths compare. The list stays frozen; neither GO nor the required roll depends on it (roll 1084).
- sid 237 (F158 23.61, red extended, on 845's 1088 trace): NOT in the refit list of any 1088 tile (refit CSVs list 24-26 other
  sources; logs "0 sources F<=24 mostly masked"); it is held at s x catalogue SED. Reason not determined (not inferred).
- L5 nulls at roll-1084 S/N 3.7-4.5 gave best T0.0 (+1.2, p3) and T1.0 (+8.6, p5), below 845's 6.9. WORDING fixed now: a "T"
  whose type is T0-T2, or whose delta chi^2 is below 50, is reported with "late L not excluded".
- Scripts that set the lists (pf/spec3/bin, sha256 prefixes): *field1.sh e63b7d372bf36783; *fluxrule.py 1342eaa932c89887; *group.sh ae21eef23d1e604e; *rules.py a8e6e9877857cf9b; *run_all_groups.sh 6998163875a58f5c; *run_all_tiles.sh 14f80160fe14b83a; *run_inject.sh cdda62a6847b0348; *run_pseudo.sh c9bcd8bb89dbf6cc; *run_tiles.sh 06609b632525d66b; *tilesum.py 358cd03af837e8c9; (tilesum.py had a newline-only edit after use: its output
  files were converted CRLF -> LF; contents unchanged).
- If pf/spec3/t845/unblind845_log.txt exists, 845 is unblinded: NEVER rerun pf_spec_unblind2.py on this config.

### SPECTRA RESULT (S11): 845 UNBLINDED (2026-12-11 16:14:51 UTC; one run of tools/pf_spec_unblind2.py, frozen code)
Log pf/spec3/t845/unblind845_log.txt (sha256 8fcc2dacb931f4ba...; it hashes this PLAN as d0f0144a42b5c6db..., the bytes before
this heading); outputs pf/spec3/t845/unblind/ (spec845.png, spec845_roll*.csv, result.json); copies in pf/spec3/backup/.
Blind list 25; par of all 4 tiles identical to the frozen blinded run; all tiles pass; both rolls counted (0.98 / 0.98 finite).
261p72x40y69_845: FINAL DECISION "inconclusive (contaminated)".
  Classifier (threshold 25, rolls required ['1084']): "T". Both rolls: best T7.0 (range T7.0-T7.0), best non-T L9.0, delta chi^2
  +463.0 (118 bins), reduced chi^2 3.30. Roll 1084 (required): best T8.0, best non-T gal783:z1.55 (best M/L L9.0), +526.8 (58 bins),
  red chi^2 2.11. Roll 1088 (check, S/N < 5): best T4.0, best non-T L9.0, +143.5, red chi^2 1.63.
  Zero-flux chi^2 2752 / 58 and 1742 / 60 (blank ranges 54-225, 67-169): detected in both rolls.
  S9 contamination test: synthetic / catalogue 1084 F106 0.642, F129 0.894, F158 0.822; 1088 F106 1.179, F129 1.326, F158 2.328
  -> FAILS on roll 1088 F158 (outside 0.75-1.40); red chi^2 3.30 <= 4.0. By the frozen rule the decision is "inconclusive
  (contaminated)", whatever the classifier says.
  Reported: S/N at 1250 measured unblinded 6.8 / 4.7 (pre-registered 6.9 / 4.6 used); masked rows 10 (1084) / 4 (1088); box/profile
  1.028 (1084) / 1.429 (1088); centroid self-check |dx| 0.08-0.15 px; Burgasser indices 1084 H2O-J 0.023, CH4-J 0.149, H2O-H 0.413,
  CH4-H 0.319; 1088 H2O-J 0.336, CH4-J 0.561, H2O-H 0.523, CH4-H 0.221.
POST-UNBLINDING NOTES (not gating; nothing below changes the decision):
- The failing roll is the one with sid 237 (F158 23.61, F184 23.17, r50 0.42", 43 rows along 845's trace) held at s x catalogue SED
  (not refitted). An extra red flux at F158 in roll 1088, with box/profile 1.43 there, fits unmodelled light from that galaxy, but
  this was not tested and is a hypothesis only.
- Roll 1084 alone (one detector/pointing, 2 x 699 s) passes S9 on F129 and F158 (0.89, 0.82) and gives T8 (+527 over the best
  non-T); its F106 reads 0.64 of the catalogue (F106 is reported, not tested). The two rolls disagree on the subtype (T8 vs T4).
- The dry run on an injected T5 at p4 (contamination score matched to 845's) also returned "inconclusive (contaminated)": at this
  S/N and contamination the S9 test has limited power to pass a real T dwarf (1 of 3 dimmed T5 positions failed it).
- WORDING (S11, fixed before): "inconclusive (contaminated)"; 845 stays a photometric candidate. Not "T", not a rejection.
S11 SUMMARY (all six remaining tier-A candidates): 845 inconclusive (contaminated); 1298, 1274, 1495, 1238 not extracted (step-3
S/N 4.4, 3.5, 2.6, 3.7 < 5); 5994 not extracted (no exposure passes the tile check). The tier-A prism results are therefore 311 T6
(confirmed wording), 515 T5 and 764 T7 ("pass the same test"), and none for the other six. Limits of THIS pipeline's geometry and
contamination model, not necessarily of the data: 1495 kept 2 of 11 hosting exposures (no 1088 field model on SCA07/08); 1298
lost a 1084 pair to the tile check; 1274 has roll 1084 only; 5994 has no passing tile. Do NOT rerun pf_spec_unblind2.py on
pf/spec3/t845/unblind_config.json. Any change to the Skydex entry needs a NEW go-ahead from the user.
