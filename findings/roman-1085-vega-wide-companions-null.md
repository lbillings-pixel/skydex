---
id: roman-1085-vega-wide-companions-null
name: "No wide cold companion to Vega at 3-10 arcmin in Roman program 1085"
short_description: "No planetary-mass companion found 1,400-4,600 au from Vega in Roman commissioning images; one faint object unconfirmed"
claim: "A pre-registered colour search of Roman WFI program 1085 (F062, F087, F146) found no cold companion to Vega between 3 and 10 arcmin (about 1,400-4,600 au). No candidate with F146 between about 16 and 22.0 survives in the searched 89% of the zone. There, a companion of about 5.0-5.4 M_Jup at 0.45 Gyr (6.4-6.9 M_Jup at 0.70 Gyr; Sonora Bobcat, two colour assumptions) would have been recovered with probability 0.84, or 0.59 if faint point sources fail the shape test as often as galaxies; objects brighter than F146 = 16 (more than about 20 M_Jup at 0.45 Gyr, about 25 at 0.70 Gyr) are not covered. Of six fainter colour candidates (F146 22.0-23.3), two were excluded by unWISE W2 and two by archival Spitzer IRAC 4.5 µm images; V02 is probably background on a forced F087 colour measured after the freeze, and V03 stays unconfirmed. Their number does not exceed the contaminants expected from a 10-15 arcmin control annulus."
claim_type: null-result
kind: wide-companion-search-null-result
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-12'
viewer: data-plot
coords:
  ra_deg: 279.234735
  dec_deg: 38.783689
identifiers:
  - "Vega (HD 172167, alpha Lyr)"
  - "Roman program 1085 (prism with very bright stars), 36 pointings around Vega, 2026-12"
  - "V03 (this search's label for the unconfirmed object): RA 279.140645, Dec 38.683176 at epoch 2026.93"
summary_rows:
  - label: searched
    value: "3-10′ from Vega (1,380-4,600 au)"
    dim: "71% of 3-5′ and 93% of 5-10′ searched (masks remove 3-4%; the rest has too few exposures) · CatWISE lists only 9 flagged artefacts inside 10′"
  - label: bright tier
    value: "0 candidates at F146 16-22.0"
    dim: "≈ 5.0-5.4 M_Jup (0.45 Gyr) · 6.4-6.9 M_Jup (0.70 Gyr) · Teff ≈ 400 K"
  - label: completeness
    value: "0.84 at F146 22.0 in the searched area"
    dim: "0.59 if faint point sources fail the shape test as often as galaxies · 0.74 and 0.53 over the whole annulus · at least 0.89 to F146 20.9"
  - label: faint tier
    value: "6 candidates (F146 22.0-23.3)"
    dim: "control predicts 9.3 · no excess (P = 0.17, 0.97)"
  - label: excluded
    value: "4 of 6"
    dim: "2 by unWISE W2 · V01 and V04 by Spitzer IRAC 4.5 µm (≈ 9σ below prediction)"
  - label: left
    value: "V03 unconfirmed · V02 probably background"
    dim: "V02 (unconfirmed under the frozen rules): forced F087 − F146 = 1.04, bluer than any model · V03: 1.90, model-like"
viewer_data:
  export_pill: "No wide cold companion to Vega at 1,400-4,600 au · Roman program 1085"
  plot:
    mode: scatter
    x_label: "F146 (AB) of a point-like cold companion"
    y_label: "Completeness of the unmasked area"
    y_min: 0
    y_max: 1
    legend_pos: bottom-left
    series:
      - label: "3-5′ (S2 fail fraction from Gaia stars)"
        color: '#b45309'
        style: line+points
        points: [[16.5, 0.916], [17.0, 0.939], [17.5, 0.939], [18.0, 0.925], [18.5, 0.925], [19.0, 0.892], [19.5, 0.889], [20.0, 0.903], [20.5, 0.909], [21.0, 0.828], [21.5, 0.828], [22.0, 0.825], [22.5, 0.822], [23.0, 0.811], [23.3, 0.82]]
      - label: "5-10′ (S2 fail fraction from Gaia stars)"
        color: '#0f766e'
        style: line+points
        points: [[16.5, 0.928], [17.0, 0.951], [17.5, 0.951], [18.0, 0.936], [18.5, 0.936], [19.0, 0.906], [19.5, 0.906], [20.0, 0.92], [20.5, 0.92], [21.0, 0.838], [21.5, 0.838], [22.0, 0.838], [22.5, 0.838], [23.0, 0.835], [23.3, 0.819]]
      - label: "5-10′, pessimistic (S2 fail fraction of all sources)"
        color: '#7c3aed'
        style: line
        points: [[16.5, 0.928], [17.0, 0.951], [17.5, 0.951], [18.0, 0.936], [18.5, 0.936], [19.0, 0.906], [19.5, 0.906], [20.0, 0.92], [20.5, 0.92], [21.0, 0.709], [21.5, 0.709], [22.0, 0.596], [22.5, 0.596], [23.0, 0.392], [23.3, 0.385]]
reproduce:
  command: "see findings/code/roman-1085-vega-wide-companions-null/README.md (order of scripts and arguments)"
  files:
    - path: findings/code/roman-1085-vega-wide-companions-null/README.md
      label: "How the scripts fit together, in order"
    - path: findings/code/roman-1085-vega-wide-companions-null/prereg.md
      label: "Pre-registration (frozen before the search zone was opened) and amendments 1-5"
    - path: findings/code/roman-1085-vega-wide-companions-null/run_selection.py
      label: "The frozen selection S1-S6"
    - path: findings/code/roman-1085-vega-wide-companions-null/select_primary.txt
      label: "Counts after each step, 3-10′"
    - path: findings/code/roman-1085-vega-wide-companions-null/select_control.txt
      label: "Counts after each step, 10-15′ control annulus"
    - path: findings/code/roman-1085-vega-wide-companions-null/survivors_primary.csv
      label: "Colour survivors, 3-10′"
    - path: findings/code/roman-1085-vega-wide-companions-null/excess.csv
      label: "Excess test against the control annulus"
    - path: findings/code/roman-1085-vega-wide-companions-null/unwise_survivors_primary.csv
      label: "unWISE W2 forced photometry of the survivors (V0)"
    - path: findings/code/roman-1085-vega-wide-companions-null/vetting_verdicts.md
      label: "Blind pixel vetting verdicts"
    - path: findings/code/roman-1085-vega-wide-companions-null/irac_check.txt
      label: "Spitzer IRAC 4.5 µm check of V01 and V04"
    - path: findings/code/roman-1085-vega-wide-companions-null/forced_ap.txt
      label: "Forced F146/F087/F062 aperture photometry of V02, V03 and the control V05"
    - path: findings/code/roman-1085-vega-wide-companions-null/completeness.csv
      label: "Completeness per ring and F146 (plotted)"
    - path: findings/code/roman-1085-vega-wide-companions-null/areas.csv
      label: "Annulus, masked and searched areas per ring"
    - path: findings/code/roman-1085-vega-wide-companions-null/s2_fail.csv
      label: "Shape-test failure rates by F146 (Gaia stars and all sources)"
    - path: findings/code/roman-1085-vega-wide-companions-null/limits.csv
      label: "Mass limits per ring, completeness level, age and colour assumption"
    - path: findings/code/roman-1085-vega-wide-companions-null/masslim.csv
      label: "Mass and Teff at each F146 limit, per model and age (F146 − J = 1.77)"
    - path: findings/code/roman-1085-vega-wide-companions-null/masslim.txt
      label: "The same, with the printed 0.45 Gyr tracks"
    - path: findings/code/roman-1085-vega-wide-companions-null/model_colours.csv
      label: "Model colours, including F146 − J"
    - path: findings/code/roman-1085-vega-wide-companions-null/reach.csv
      label: "Known T and Y dwarfs placed at Vega's distance"
    - path: findings/code/roman-1085-vega-wide-companions-null/footprints.csv
      label: "Exposure footprints (36 pointings × 3 filters × 18 detectors)"
    - path: findings/code/roman-1085-vega-wide-companions-null/catwise_within_10arcmin.csv
      label: "The 9 CatWISE2020 rows within 10′ of Vega"
    - path: findings/code/roman-1085-vega-wide-companions-null/verify.py
      label: "Check: recomputes the numbers on this page from the attached files (standard library only)"
  repo: null
  data_inputs: "Public Roman WFI program 1085 L4 *_cat.parquet catalogues and L2 *_cal.asdf / *_wcs.asdf files at s3://stpubdata/roman/public/1085/ (anonymous HTTPS; about 1 GB read and deleted); unWISE neo7 W2 tiles; Spitzer IRAC ch2 mosaics from IRSA (URLs in irac_mosaic_urls.csv); Gaia DR3 and CatWISE2020 cones; Sonora Bobcat evolution and photometry tables; ATMO 2020 spectra (Phillips et al. 2020) for the colour design."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1085; Spitzer IRAC; WISE/NEOWISE (unWISE)"
  measured_by: "Roman Science Operations Center pipeline at STScI (L2 images, L4 catalogues); selection, forced photometry, vetting and limits by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Roman WFI commissioning, program 1085"
  release: "Public files on the STScI/AWS open-data bucket as served on 2026-12-12 (67,734 keys, re-listed the same day and on 2026-12-14: no second epoch)"
  usage_rules: "Public, no proprietary period. Commissioning data; catalogue parameters are not tuned for flight data."
known_check:
  date: "2026-12-14"
  sources:
    - "Janson et al. 2015 (A&A 574, A120): Spitzer 4.5 µm imaging of Vega analysed to 45″ only"
    - "Beichman et al. 2024 (arXiv:2410.16551): JWST NIRCam coronagraphy of Vega; mass limits at 1-10″, sources examined to 60″"
    - "Ouedraogo, Artigau et al. 2026 (arXiv:2607.20673): CatWISE2020 common-proper-motion search around 20-pc stars; Vega is probably in the sample but is not named, no companion is reported, and CatWISE is blind inside Vega's glare"
    - "CatWISE2020: 9 rows within 10′ of Vega (7 at 3-10′), all W2 6.9-9.6 with artefact flags (glare)"
    - "SIMBAD (CfA mirror; Vega found as positive control): nothing within 3″ of any vetted object"
    - "VizieR per-table cones with positive controls (Gaia DR3, 2MASS, AllWISE, PS1 DR2): no counterpart; PS1 rows near V03 (1.15″ and 2.28″ away) are single-epoch detections in Vega's glare"
    - "Re-checked 2026-12-14: SIMBAD and VizieR again return nothing for V03 beyond those PS1 rows; CatWISE and NED were not queried"
  result: "No earlier search found that reaches 3-10′ from Vega; no catalogued counterpart for any vetted object"
reported_to: "not yet"
---

## Evidence

**Why this zone.** Inside about 10′ (4,600 au) Vega's glare blinds WISE: CatWISE lists only 9 rows there, all bright with artefact flags. Published high-contrast imaging stops at about 1′. Roman program 1085 imaged the field in F062, F087 and F146. A cold (T/Y-type) companion would be bright in F146 and faint or absent in the other two.

**Method.** The selection was developed on a 10-15′ control annulus, then frozen before the 3-10′ zone was opened.
- Selection: point-like F146 sources (≥ 3 exposures, F146 ≤ 24.5) outside spikes and masks, red or undetected in F087 and F062.
- Tiers: bright (F146 ≤ 22.0), faint (22.0-23.3), secondary (23.3-24.5, counts only).
- Excess test: survivor counts against the control annulus, scaled by parent counts.
- Vetting of the faint tier: unWISE W2 forced photometry; Gaia; blind pixel vetting; SIMBAD and VizieR; archival Spitzer IRAC 4.5 µm photometry at the position moved with Vega.
- **Fixed after the freeze:** the IRAC rule (amendment 4) was written after V01-V03 were known, though before any IRAC photometry. V04's IRAC check and the forced colours of V02 and V03 (amendment 5) came after review.

## Measured

**Counts (3-10′).** 134,254 F146 sources → 7,044 parents (3,783 bright, 1,711 faint, 1,550 secondary) → 266 colour survivors: **0 bright**, 6 faint, 260 secondary. Control annulus: 0 bright, 14 faint, 372 secondary. No tier shows an excess (faint P = 0.17 at 3-5′ and 0.97 at 5-10′; secondary P = 0.050 and 0.79).

**The six faint candidates.**
- Two: W2 forced flux far below the cold-companion prediction → excluded.
- V01 (3.2′, F146 23.12) and V04 (3.1′, 22.96): 10 and 7 Spitzer IRAC epochs; comoving 4.5 µm flux 8.8 ± 11 and 4.1 ± 12 µJy against about 111 µJy predicted → excluded. One V01 epoch (2012.87) sits on a stray-light streak from Vega and alone reads 116 µJy; without it the flux is −0.1 µJy.
- V02 (5.0′, F146 23.14): forced F087 − F146 = 1.04 ± 0.09, bluer than any model (≥ 1.75) → probably background, but unconfirmed under the frozen rules.
- **V03 (7.6′, F146 23.19): unconfirmed.** Forced F087 − F146 = 1.90 ± 0.12 and no F062 detection, consistent with a cold object. No IRAC coverage. A second Roman epoch (Vega moves 0.35″/yr) or JWST would settle it.

**Limits** (Sonora Bobcat, d = 7.68 pc). Completeness is for the searched area. Masses are for F146 − J = 1.77 (the T8-T9 median, assumed for Y dwarfs) and for the models' own colour. Bobcat gives the largest mass of the four model families tried; the three ATMO 2020 variants give 4.5-4.9 M_Jup at F146 22.0 and 0.45 Gyr (`masslim.csv`).

| F146 | completeness | 0.45 Gyr | 0.70 Gyr | status |
|---|---|---|---|---|
| 20.9 | 0.92 | 6.1-6.6 M_Jup | 7.7-8.3 M_Jup | clean |
| 22.0 | 0.84 (0.59 pessimistic) | 5.0-5.4 M_Jup | 6.4-6.9 M_Jup | clean |
| 23.3 | 0.82 (0.39 pessimistic) | 4.1-4.3 M_Jup | 5.3-5.5 M_Jup | except possibly V02, V03 |

**Limitations.**
- Brighter than F146 ≈ 16 (more than about 20 M_Jup at 0.45 Gyr, about 25 at 0.70 Gyr) is not covered: saturated sources fail the shape test.
- Not searched: inside 3′, and 11% of the zone (29% of 3-5′, 7% of 5-10′; masks remove 3-4%, the rest has too few exposures). Over the whole annulus the completeness at F146 22.0 is 0.74 (0.53 pessimistic).
- Completeness fainter than F146 21 rests on 2 shape-test failures among 16 Gaia stars; the pessimistic value uses all sources.
- The model grids are no longer on disk. `verify.py` re-derives the 0.45 Gyr masses from the printed track and reads the 0.70 Gyr masses from saved tables. The 6.9 M_Jup value is in no attached file, and the bright bound appears only as an earlier rough figure in `prereg.md` (amendment 3: > 25 M_Jup at 0.45 Gyr). Both are carried from the analysis notes of 2026-12-12, which were computed from the grids.
- Single epoch, so no motion test. The vetting was only partly blind.

## Corrections

- 2026-12-12: first posting.
- 2026-12-14: audit with an independent reviewer; the null result is unchanged. The claim now carries completeness, coverage and the bright bound, and masses for both colour assumptions (before: the lower only). Also corrected: CatWISE is not empty inside 10′; 36 pointings, not 35; V02's colour error (0.09, was 0.08) and status; completeness at F146 22.0 is 0.84 / 0.59 for the searched area (was 0.83 / 0.59-0.60, for 5-10′ only) and 0.92 at F146 20.9 (was 0.90); "after masks" was mostly coverage; a line on injected IRAC sources was removed; the timing of amendments 4 and 5 is stated; two papers were added to the prior-work check. The bright bound now reads about 20 M_Jup at 0.45 Gyr and about 25 at 0.70 Gyr (was 21-25). Removed for length: why V02 passed the colour cut (a failed F087 PSF fit), that V04 also looks extended, and that the candidates are too faint for UHS, PS1 or 2MASS.
