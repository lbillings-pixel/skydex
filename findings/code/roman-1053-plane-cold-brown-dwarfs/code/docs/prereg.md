<!-- Published copy: a personal name replaced by 'the operator' (2 places) and any run-branch commit hashes replaced by their public-branch equivalents; otherwise identical to the run-branch file with sha256 d355eec55c9412a843df4d010c02337f241075c127fbf57b954399f98aa7043b. The header time '~19:00' is wrong; amendment A1 gives the real times (commit 18:22 UTC). SUP-001 is an internal period label. -->
# Pre-registration: methane T dwarfs in the Roman 1053 Galactic-plane fields

Written 2026-12-14 (UTC ~19:00), before any colour was formed from 1053 catalogues. Run picked by the operator in period SUP-001.
Machine-readable thresholds: `RULES.json` (same commit). Amendments go at the bottom with time, reason, and whether they came
after seeing results.

## What had been looked at when this was written
- The bucket listing of 1053 L4 (file names, sizes): 8 projection regions, 1,192 sky cells, each with F062, F129 and F184 in two
  passes (1 cell has one pass; 8 cells have four), Galactic l = 20-57 deg, |b| < ~3 deg.
- Six mosaic catalogues of one cell (280m03x45y37, both passes) and one exposure catalogue: column list, row counts, metadata,
  and flux at S/N 5 and 10 for aperture fluxes. No colour was formed; no source was looked at individually.
  The two passes of that cell are 7 minutes apart (66 s per filter), so Roman gives no motion here.
- Sanghi et al. 2024 synthetic Roman photometry (Zenodo 10.5281/zenodo.11199779, CC-BY-4.0): median F129-F184 (AB) by type.
  M6-L9 medians +0.02..+0.73 (minimum single value -0.10); T0-T3 +0.40..-0.23; T4 -0.56; T5-T9 -0.89..-1.71 (`synth_colours.py`).
- The Cao et al. Skydex entry roman-wfi-t-dwarf-candidates (rules, file list): its F062-F087 > 4 for every T/Y ATMO model; its
  use of program 1062 and the known T7 WISEA J035231.80-491059.4 as a blind control. Its candidates' Roman photometry has not
  been read.
- UltracoolSheet v2.1.0 (Zenodo 15802304): 4 known UCDs within 3.5 deg of a region centre; one T (WISE J192841.35+235604.9, T6),
  probably outside the footprint (to be checked against cell footprints, as a blind control if inside).

## Question
Are there point sources in the 1053 fields whose Roman colours, measured independently in both passes, match methane-bearing
T dwarfs (about T4 and later), and are any of them already known?

## Data
Roman WFI program 1053 L4 mosaic catalogues (`*_cat.parquet`) in F062, F129, F184, all cells; read whole through fetch.py from
the public AWS bucket, reduced to the needed columns, originals deleted. Fluxes are PSF fluxes in nJy, AB = 31.4 - 2.5 log10(f).

## Pass construction
In each cell, the F129 catalogues are ordered by `coadd_info.time_mean`; each F129 visit is paired with the F184 and the F062
visit nearest in time (same cell). The first two pairs are passes A and B. Cells with one pass are not searched (listed).

## Stage A: catalogue selection (`select.py`; refuses to run if RULES.json's sha256 differs from the value in this commit)
Per pass, a source is the F129 row; F184 and F062 rows are matched to it by nearest neighbour.
- D1 an F184 row within 0.15 arcsec.
- D2 F129 PSF S/N >= 10 and F184 PSF S/N >= 5; both fluxes > 0.
- Q1 F129 `is_extended` false.
- Q2 no other F129 or F184 row within 0.5 arcsec of the source (blend guard).
- K1 c = F129 - F184 < -0.40 AB.
- K2 c + 2 sigma_c < -0.10 (bluer than every M/L template at 2 sigma).
- V1 reject if an F062 row lies within 0.30 arcsec with F062 - F129 < 4.0.
A candidate passes D1-V1 in **both** passes, with the pass-B position within 0.15 arcsec of pass A. Candidates in overlapping
cells are merged within 0.3 arcsec. No cut on pipeline flag bits (recorded, reported).

## Positive control (`control_1062.py`, run and reported before the 1053 selection is run)
Same code, same RULES, on program 1062 (EDFS; F062/F129/F184 only; first two passes by time).
- PC1 (pass/fail): the known T7 WISEA J035231.80-491059.4 is selected. If it fails for a reason other than its S/N, stop and fix
  before the search; any fix is an amendment.
- PC2 (reported): recall of the Cao et al. T4+ candidates in 1062 with F129 S/N >= 10 in both passes here. Not pass/fail
  (their selection is six-band), but if under 50 %, the reason is found before the search.

## Recall and chance controls (1053; computed from the data, before candidates are viewed individually)
- R1 noise-resampling recall: for isolated point sources in F129 magnitude bins, take each source's two-pass deviations from its
  mean F129 and F184 as the noise; recall = fraction of resamples of a source with true c = -0.56 (T4), -0.9 (T6), -1.5 (T8)
  passing K1, K2 in both passes. Also the fraction of sources lost to Q1/Q2 (crowding). No image-level injection (left out).
- R2 chance two-pass passes: per F129 bin, single-pass pass rates p_A, p_B among all sources; expected chance two-pass count =
  sum over sources of p_A p_B (assumes independent passes; reported with that caveat).

## Stage B: kill tests (per Stage A candidate)
- B1 image check (L3 images of both passes, F062/F129/F184, cutouts 6 arcsec): reject if on a diffraction spike, ghost or
  persistence pattern of a brighter star, at a detector or mosaic edge (< 10 pixels), extended, or not visible in F129 of
  both passes. If more than 40 candidates, B1 runs on all candidates with F129 < 22 and a random 40 of the rest (seed 1053).
- B2 known objects: UltracoolSheet; SIMBAD (CfA mirror) cone 5 arcsec; VizieR CatWISE2020 (II/365) and UKIDSS GPS (II/316)
  cones 15 arcsec, each table with a positive control at a stored row position.
- B3 motion (only F129 < 20.5 AB, where UKIDSS GPS J is deep enough): a GPS or CatWISE counterpart within 15 arcsec with a
  consistent magnitude gives an offset and a motion over the epoch difference; absence of a GPS J source at the Roman position
  for a candidate brighter than GPS's limit is reported as "moved or variable". Fainter candidates get no motion test.

## Claim wording, fixed now
- Survivors >= 1, none known: "N point sources in the Roman 1053 Galactic-plane fields (l = 20-57 deg, |b| < 3 deg) have the
  F129-F184 colours of methane T dwarfs in two independent passes and are in no catalogue searched. They are photometric
  candidates: no spectra; motion tested only for those brighter than F129 = 20.5." claim_type: candidate detection.
- Survivors that are all known: independent recovery. Zero survivors: null result with R1 recall and the area searched.
- Words not to be used unless earned: "confirmed", "discovered T dwarf", "Y dwarf" (Y dwarfs are only included if detected in
  F184; F184 dropouts are not searched).

## Left out (decided now)
F184 dropouts (Y dwarfs fainter than F184 depth); L and early-T dwarfs (colours shared with reddened stars); image-level
injection; spectral typing beyond "T4 and later"; the 1 single-pass cell.

## Amendments
- A1 (written 2026-12-14 18:24 UTC, committed in 2ae4c7c4 at 18:25:47 UTC, before any results): the header time "UTC ~19:00" is wrong;
  the text was written between the pick (18:13:45 UTC) and the commit
  and committed at 18:22:25 UTC (commit ac219296). The AB zeropoint 31.4 for nJy was confirmed afterwards from `kron_abmag`
  vs `kron_flux` in two recon catalogues (spread 1e-6 mag); no rule changed.
- A2 (2026-12-14 18:52 UTC, found while running the 1062 control; before any 1053 selection): 23 of 4,185 1062 catalogues
  are empty (0 rows, no PSF columns). Visits whose catalogue has 0 rows are left out of pass construction; an empty F062
  catalogue counts as no F062 data (V1 then cannot reject). Rules unchanged.
- A3 (2026-12-14 18:54 UTC, after the 1062 control, BEFORE any 1053 selection was run): control results (control_1062.py, purity_1062.py):
  PC1 passed (known T7 selected, c = -1.34/-1.33); PC2 recall 11/19 = 0.58 (misses: 5 D1, 5 K1/K2, 1 D2). Of the 24 1062
  Stage A sources, 12 are in Cao et al.'s final list. By c_max = max(c_A, c_B): <= -0.90: 6 of 6 in Cao's list;
  -0.90..-0.55: 6 of 9; > -0.55: 0 of 8 (faint, near the cut; 7 of 8 fail Cao's six-band stage A). Selection rules are
  unchanged. Added before the search: every 1053 Stage A source gets a purity tier from c_max: tier 1 <= -0.90, tier 2
  -0.90 < c_max <= -0.55, tier 3 > -0.55. Tier 3 is listed but not claimed as candidates; the claim counts tiers 1 and 2
  separately and quotes the 1062 purity per tier (with its small numbers, and that Cao's list is itself candidates).
  Contaminants at high latitude (compact galaxies) differ from those in the plane; this is a caveat, not a correction.
- A4 (2026-12-14 21:19 UTC, AFTER the first 1053 Stage A run; chosen by the operator as option (a)). What had been seen: the Stage A cut-flow and
  count (207 merged), per-region pass-to-pass F129 offsets (m_A - m_B = -0.2..-1.4 mag, flat with magnitude), median
  colours per pass, and the per-region offsets of each visit against 2MASS (calib_check_2mass.py: first 66 s F129 visits
  +1.02..+1.15 vs J in all 8 regions; 132.7 s visits and 280m03's second pass +1.26..+2.53). No individual Stage A source
  was looked at. Finding: catalogue fluxes of some visits are off by 0.2-1.6 mag, and nearest-time pairing made both passes
  share one F184 visit in 6 of 8 regions, so the first run is invalid (kept as work/sel_1053_invalid, reported).
  Change (select_a4.py, CALIB.json; RULES.json unchanged and still hash-checked):
  (1) per cell and filter, the reference visit is the earliest of those with the shortest exposure time; the second
      visit is the next one in time. Pass A = reference F129, F184, F062; pass B = second F129, second F184, reference F062.
  (2) the second visit is put on the reference's scale: offset = median(m_second - m_ref) over sources matched within
      0.15 arcsec with S/N >= 20 in both and no neighbour within 0.5 arcsec (F129 also point-like in both); fewer than 30
      such sources -> cell not searched. Fluxes and errors of the second visit are scaled by 10^(0.4 offset).
  (3) absolute check of the reference visits: per cell, median(m129_ref - J) and median(m184_ref - H) against 2MASS
      (AA quality, Cflg 00, 12 < J < 15.5, match 0.5 arcsec); a cell is not searched if either deviates by more than
      0.25 mag from the median over all checked cells; cells with fewer than 10 matches are searched and marked unchecked.
  (4) the 1062 control is re-run with the same code (PC1 must still pass); R1/R2 and the A3 tiers are recomputed on the
      new pairs. The claim and page will say that the calibration step was added after the first run.
- A5 (2026-12-14 21:37 UTC, after the A4 run; seen: its calibration summary per region and Stage A counts by tier (15: 5/1/9); no
  individual source viewed). The A4 absolute check matched every F129 source to 2MASS, so in crowded cells a 2MASS star
  (2 arcsec resolution) was compared with one of several blended Roman sources: medians +1.2..+1.6 by region, versus
  +1.02..+1.15 from isolated stars in calib_check_2mass.py, on which A4 was based; 363 cells were excluded for crowding,
  not calibration. Fix: the absolute check uses only reference F129 sources with no F129 neighbour within 0.5 arcsec,
  point-like, S/N >= 20 (the same stars as the relative calibration). No other change. This is the last change to
  Stage A: anything found later is reported as a caveat, not fixed by another rerun. The A4 run is kept as
  work/sel_1053_a4_superseded.
- A6 (2026-12-14 21:53 UTC). Two kill tests added AFTER the A5 Stage A table (19 sources: positions, magnitudes, colours, cells) was
  seen; they can only remove candidates. B0 (b0_tmass_colour.py): a 2MASS counterpart within 1.5 arcsec with J-H above the
  largest J-H of any well-measured UltracoolSheet T dwarf (1.15), or F184 disagreeing with 2MASS H by > 0.75 mag after the
  calibration median, rejects. Written after looking at the two 2MASS-matched sources; the threshold is post hoc. B0b
  (b0b_aper_colour.py): aperture (aper01, aperture-corrected per cell) F129-F184 colour >= -0.10 in either pass rejects (a
  PSF-fit failure makes the blue colour). Written after B0 was seen. Caveat: aperture fluxes are themselves unreliable in
  crowded fields (isolated normal stars show a PSF-minus-aperture F184 tail with 16th percentile -1.35 mag at F184 = 17),
  so B0b is weak in the passing direction. The pre-registered B1-B3 still run on all 19 Stage A sources, so their results
  do not depend on B0/B0b. Seen and to be reported, not acted on: 9 of 19 sources fall in region 280m12 (166 of 1041
  searched cells), and the F184 - H offset grows for H < 12.5 (F184 non-linear or saturating for bright stars).
- A7 (2026-12-14 22:06 UTC). B2/B3 data sources: the CfA VizieR mirror returned replies cut short after the column list (II/365) or 504
  (II/316), and CDS VizieR returned 404, so CatWISE2020 is queried from IRSA TAP (catwise_2020, same table) with the same
  positive control; UKIDSS GPS is "not checked" for every source. B3 therefore rests on CatWISE only (6 arcsec resolution,
  confused in the plane). B1 edge rule read as 10 detector pixels = 20 coadd pixels (0.055 arcsec); both are reported.
- A8 (2026-12-14 22:32 UTC). Added after the full prior-claim check reported Gaia DR3 sources about 1.9 arcsec from two survivors (at
  positions rounded to 0.001 deg by a bug since fixed): b2b_gaia.py, a Gaia DR3 cone at full precision with proper motion to
  the Roman epoch; a Gaia source within 0.5 arcsec rejects (a T dwarf at F129 ~ 20 is far below Gaia's limit). Can only
  remove candidates; written before the full-precision result was seen.
- A9 (2026-12-14 22:43 UTC, post hoc, after red-team round 1 reported that all 8 Stage B survivors are extended in F184). B4
  (b4_f184_morph.py): reject a source whose F184 counterpart is is_extended in either visit, the pre-registered B1 "extended"
  criterion applied to F184, which the image check had judged only in F129. Can only remove sources; also run on the 1062
  control, where it must keep the known T7. If no survivor remains, the outcome is the pre-registered null result. Also
  logged here: the claim text had already weakened "two independent passes" to "two visits taken minutes apart".

### Note (2026-12-15 UTC, storage only)
The invalid first 1053 run and the selection superseded by A5 (kept locally under A4) were deleted from local storage on the operator's instruction, together with the raw L4 catalogues (re-downloadable). They were never attached. Galactic coordinates of the searched cells are now computed from the kept two-visit source table (cell_lb.py).
