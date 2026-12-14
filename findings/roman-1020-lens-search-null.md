---
id: roman-1020-lens-search-null
name: "Roman program 1020 strong-lens search: none claimed; two later candidates missed"
short_description: "Lens search around 13,717 galaxies in early Roman images claimed none; it missed a candidate @montnyc later published"
claim: "A pixel search of 936 Roman WFI program-1020 sky cells (4.5 deg2) around 13,717 bright smooth galaxies claimed no galaxy-scale strong lens. It is not a clean null: one galaxy it scored highly and graded C (w172) was published independently as the strong-lens candidate Roman J162850.04+750754.6 by @montnyc, and Hendrik's candidate 1020_A lies in searched cells but outside the search's design. Injected lenses put round-3 recall at 0.24 (optimistic; at most 0.31) for lensed arcs brighter than F158 23.5 and near zero for fainter ones, among scored galaxies; 15-29% of eligible galaxies in the searched cells were never scored. w175 remains a weak, unconfirmed candidate."
claim_type: null-result
kind: strong-lens-search-null-result
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-10'
viewer: data-plot
images:
  cutouts:
    - src: findings/assets/roman-1020-lens-search-null/cutout_colour.webp
      label: "w175 (weak candidate, not claimed) · Roman F158/F106/F087"
    - src: findings/assets/roman-1020-lens-search-null/cutout_residual.webp
      label: "w175 after subtracting a smooth elliptical galaxy model"
    - src: findings/assets/roman-1020-lens-search-null/cutout_w172.webp
      label: "w172 = Roman J162850.04+750754.6 (candidate published by @montnyc; graded C here) · F158/F106/F087 · 5.0\" across"
  fov_arcsec: 11.8
  scale_label: 'w175 frames 11.8" across, w172 frame 5.0" across; all north up, east left'
coords:
  ra_deg: 328.998906
  dec_deg: -47.915292
identifiers:
  - "DES J215559.73-475454.9"
  - "WISEA J215559.68-475454.9"
  - "Legacy Surveys DR8 8000085806004506"
  - "w175 (this search's label for the weak candidate; the designations above are its host galaxy)"
summary_rows:
  - label: searched
    value: "936 sky cells, 4.51 deg2"
    dim: "13,717 unique galaxies kept of 16,124 rows scored · F158 16.5-20.5 · 15-29% of eligible galaxies never scored"
  - label: score recall
    value: "0.44 (arcs < 23.5) · 0.09 (fainter)"
    dim: "round 3, 3,966 injected SIS lenses, theta_E 0.5-2.0\""
  - label: eye recall
    value: "17/31 bright · 0/8 faint"
    dim: "95% interval 0.38-0.71 bright; optimistic (injections recognisable)"
  - label: combined recall
    value: "0.24, at most 0.31 (arcs < 23.5)"
    dim: "round 3, scored galaxies only; 0.10 over all injected arcs"
  - label: real grades
    value: "0 A · 13 B · 83 C"
    dim: "rounds 2 + 3 (B: 12 galaxies); no lens claimed"
  - label: w172
    value: "missed: graded C, re-vet B"
    dim: "= Roman J162850.04+750754.6 (@montnyc); arc score 116.9 against a cut of 16.6"
  - label: w175
    value: "weak candidate"
    dim: "rule written before 4 tests: 0 for; 0 or 1 against by reading"
viewer_data:
  export_pill: "Roman 1020 lens search · none claimed, one published candidate passed over · round-3 recall 0.24 (<= 0.31) for arcs brighter than 23.5"
  plot:
    mode: scatter
    x_label: "Injected lensed-arc brightness, F158 AB (approximate calibration)"
    y_label: "Fraction recovered"
    y_min: 0
    y_max: 1
    legend_pos: top-right
    highlight_x: 22.22
    annotations:
      - x: 22.22
        y: 0.92
        text: "w175 feature F158 22.2 (colour outside the injected range)"
        align: left
        color: '#b45309'
    series:
      - label: "Score recall at the frozen cut (round 3, host-excluded, binomial errors)"
        color: '#0f766e'
        style: line+points
        points:
          - [22.25, 0.574, 0.021]
          - [22.75, 0.44, 0.022]
          - [23.25, 0.283, 0.02]
          - [23.75, 0.182, 0.017]
          - [24.25, 0.111, 0.014]
          - [24.75, 0.046, 0.009]
          - [25.25, 0.021, 0.006]
      - label: "Eye recall, A/B grades in blind viewing (17/31 bright, 0/8 faint; optimistic)"
        color: '#7c3aed'
        style: points
        points:
          - [22.75, 0.548, 0.089]
          - [24.5, 0.000]
reproduce:
  command: "python verify.py   # in the attachment folder: re-checks this page against the attached outputs. The page itself: python -I tools/lens_entry.py <repo_root>, in a folder holding o3/ (outputs) and tools/ (scripts); see data_inputs"
  files:
    - path: findings/code/roman-1020-lens-search-null/o3_targets.py
      label: "Target list: bright smooth galaxies, F158 16.5-20.5, with an F087 colour"
    - path: findings/code/roman-1020-lens-search-null/o3_cells.py
      label: "Round-2 cell choice (depth and linear-feature rule, fixed before looking)"
    - path: findings/code/roman-1020-lens-search-null/o3_cells2.py
      label: "Round-3 cell list (remaining cells passing the same rule)"
    - path: findings/code/roman-1020-lens-search-null/o3_score.py
      label: "Blue-excess residual, arc/ring/pair scores, star vetoes, PSF borrowing, SIS injections"
    - path: findings/code/roman-1020-lens-search-null/o3_viewlist.py
      label: "Blind view list: passing reals plus ~10% passing injections, one per host"
    - path: findings/code/roman-1020-lens-search-null/o3_unblind.py
      label: "Unblinding: eye recall and real grades"
    - path: findings/code/roman-1020-lens-search-null/o3_hostcheck.py
      label: "Injection recall at the cut, host-excluded"
    - path: findings/code/roman-1020-lens-search-null/o3_r3_final.py
      label: "Round-3 totals, combined recall, expected yield (nominal area; superseded on this page)"
    - path: findings/code/roman-1020-lens-search-null/o3_vet.py
      label: "Curvature (sagitta) and colour vetting of zoomed features"
    - path: findings/code/roman-1020-lens-search-null/o3_lenscov.py
      label: "Lens-list coverage of each searched field"
    - path: findings/code/roman-1020-lens-search-null/o3_knownrecov.py
      label: "Published lens catalogues matched to every searched cell"
    - path: findings/code/roman-1020-lens-search-null/o3_colourloss.py
      label: "Targets lost to the 3 px colour match"
    - path: findings/code/roman-1020-lens-search-null/o3_orient.py
      label: "Pixel scale and sky orientation from the catalogue WCS"
    - path: findings/code/roman-1020-lens-search-null/w175_model.py
      label: "w175 tests 1-2: galaxy-model subtraction, SIS counter-image"
    - path: findings/code/roman-1020-lens-search-null/w175_sed.py
      label: "w175 test 3: seven-band SED"
    - path: findings/code/roman-1020-lens-search-null/w175_ridge.py
      label: "w175 ridge radius against azimuth (descriptive, added after the rule)"
    - path: findings/code/roman-1020-lens-search-null/w175_plaus.py
      label: "w175 SIS velocity dispersion and photo-z neighbours"
    - path: findings/code/roman-1020-lens-search-null/o3_dedup_audit.py
      label: "2026-12-14 audit: unique searched area and galaxies never scored"
    - path: findings/code/roman-1020-lens-search-null/lens_entry.py
      label: "Builds this page; every quoted number is parsed or computed here"
    - path: findings/code/roman-1020-lens-search-null/verify.py
      label: "Re-checks the page's numbers against the files attached here (standard library only)"
    - path: findings/code/roman-1020-lens-search-null/entry_recall_table.csv
      label: "Score recall by lensed-arc magnitude (plotted)"
    - path: findings/code/roman-1020-lens-search-null/entry_numbers.txt
      label: "Every number on this page with its source file"
    - path: findings/code/roman-1020-lens-search-null/dedup_audit.txt
      label: "Audit output: unique area, never-scored bounds, published positions"
    - path: findings/code/roman-1020-lens-search-null/dedup_audit_fields.csv
      label: "Audit output by field"
    - path: findings/code/roman-1020-lens-search-null/w175_followup_rule.md
      label: "w175 decision rule, written before tests 1-4, and its log"
    - path: findings/code/roman-1020-lens-search-null/w175_test3.txt
      label: "w175 SED output"
    - path: findings/code/roman-1020-lens-search-null/w175_tests12.txt
      label: "w175 tests 1-2 output"
    - path: findings/code/roman-1020-lens-search-null/w175_ridge.txt
      label: "w175 ridge output"
    - path: findings/code/roman-1020-lens-search-null/knownrecov.txt
      label: "Known-candidate recovery output"
    - path: findings/code/roman-1020-lens-search-null/lenscov.txt
      label: "Lens-list coverage output"
    - path: findings/code/roman-1020-lens-search-null/r2_vet.txt
      label: "Round-2 B vetting output"
    - path: findings/code/roman-1020-lens-search-null/r3_stats.txt
      label: "Round 2/3 recall output"
    - path: findings/code/roman-1020-lens-search-null/r3_final.txt
      label: "Round 3 totals output (nominal area)"
    - path: findings/code/roman-1020-lens-search-null/known_recheck_20261214.txt
      label: "Prior-work re-check of 2026-12-14"
    - path: findings/code/roman-1020-lens-search-null/r3_real_min.csv
      label: "Round 3: arc score and veto of every target (columns of r3_real.csv)"
    - path: findings/code/roman-1020-lens-search-null/r3_inj_min.csv
      label: "Round 3: every injected lens and its arc score (columns of r3_inj.csv)"
    - path: findings/code/roman-1020-lens-search-null/r3_psf_borrow.csv
      label: "Round 3: cells that borrowed a PSF"
    - path: findings/code/roman-1020-lens-search-null/r3view_key.csv
      label: "Round 3: key to the blind view list"
    - path: findings/code/roman-1020-lens-search-null/r3_grades_full.csv
      label: "Round 3: grades and notes as given"
    - path: findings/code/roman-1020-lens-search-null/r3_unblind.txt
      label: "Round 3: unblinding output"
    - path: findings/code/roman-1020-lens-search-null/r3_zoomlist.csv
      label: "Round 3: targets zoomed after grading"
    - path: findings/code/roman-1020-lens-search-null/r3_vet.txt
      label: "Round-3 B vetting output"
    - path: findings/code/roman-1020-lens-search-null/v006b_numbers.txt
      label: "Round-2 v006 vetting output"
    - path: findings/code/roman-1020-lens-search-null/view_key.csv
      label: "Round 2: key to the view list"
    - path: findings/code/roman-1020-lens-search-null/grades_clean.csv
      label: "Round 2: grades"
    - path: findings/code/roman-1020-lens-search-null/colourloss.txt
      label: "Colour-match loss output"
    - path: findings/code/roman-1020-lens-search-null/w172_verdict.txt
      label: "w172 re-vet of 2026-12-14: summary (its sky position angles are mirrored east-west; array angles stand)"
    - path: findings/code/roman-1020-lens-search-null/w172_measure.txt
      label: "w172 re-vet: measurements (same caveat)"
    - path: findings/code/roman-1020-lens-search-null/w172_features.csv
      label: "w172 re-vet: the three features"
    - path: findings/code/roman-1020-lens-search-null/w172_sagcheck.txt
      label: "Sagitta estimator on synthetic concentric arcs"
    - path: findings/code/roman-1020-lens-search-null/w172_measure.py
      label: "w172 re-vet: measurement script"
    - path: findings/code/roman-1020-lens-search-null/w172_sagcheck.py
      label: "Synthetic-arc test of the sagitta estimator"
  repo: null
  data_inputs: "Roman WFI program 1020 L3 sky-cell coadds (F087, F158; F062-F213 for w175 and w172) and L4 source catalogues from the public STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1020/), read with HTTP range requests; about 148 GB of arrays streamed and not kept. Gaia DR3 for star vetoes. VizieR (CfA mirror) for the catalogue checks."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1020"
  measured_by: "Roman Science Operations Center pipeline at STScI (L3 coadds, L4 catalogues); target selection, scoring, injections, blind grading and follow-up by Claude (Anthropic)"
  found_by: "Search by Claude (Anthropic), in Claude Code sessions directed by @lbillings-pixel. Roman J162850.04+750754.6 (w172) was found and published as a lens candidate by Andrew Montague (@montnyc), and 1020_A by Hendrik (@Ginandstocks); neither is this entry's discovery"
data:
  survey: "Roman WFI commissioning, program 1020"
  release: "Public files on the STScI/AWS open-data bucket as served on 2026-12-09 and 2026-12-10"
  usage_rules: "Public, no proprietary period. Commissioning data; STScI notes the catalogue parameters are not tuned for flight data."
known_check:
  date: "2026-12-14"
  sources:
    - "Skydex (macrogrants/skydex main, 2026-12-14): roman-j162850-750754 (@montnyc, PR #226) is this search's w172; roman-wfi-lens-candidates-hendrik (@Ginandstocks, PR #338) lists 1020_A inside two searched cells. No entry at w175"
    - "VizieR (CfA mirror), 2026-12-14: 22 tables of 14 lens and lens-candidate catalogues, 10\" cones at w175 and w172: no rows"
    - "SIMBAD TAP (CfA mirror), 2026-12-14: nothing within 30\" of w175 or w172"
    - "2026-12-10: 8 lens-candidate catalogues (Diehl+2017, Jacobs+2019 x2, Huang+2020, Huang+2021, Rojas+2022, O'Donnell+2022, Zaborowski+2023), 7,360 entries, downloaded whole from VizieR and matched to every searched cell: 1 entry inside a searched cell (not on a target); none within 3\" of the 96 A/B/C-graded galaxies. Coverage is partial: the DES/DELVE lists reach 5 of the 26 searched fields; 6 fields (119 cells) have no entry of any list within 6 deg"
    - "2026-12-10, at w175: DES DR2 and Legacy Surveys DR8 photo-z (host found); NED TAP, 4 objects within 30\", all WISE sources without redshift (host WISEA J215559.68-475454.9, 0.5\")"
  result: "w172 is a published lens candidate (Roman J162850.04+750754.6, @montnyc), found independently of this search. No known or candidate lens at w175. Two other published candidates lie inside the searched area on galaxies that were not targets: 1020_A (Hendrik) and Jacobs+2019 table 5"
reported_to: "not yet"
---

## Evidence

**Search.** One pixel search in two rounds over Roman WFI program-1020 L3 sky cells: round 2 (259 cells picked by a depth and linear-feature rule; the development round) and round 3 (the other 677 cells passing that rule). Unique area 4.51 deg2; round 3 adds 3.07. Targets are smooth galaxies with F158 16.5-20.5, half-light radius 0.25-1.5", ellipticity < 0.45 and an F087 match: 16,124 target rows scored, 13,717 unique galaxies kept after star and edge vetoes.

**Method.** F087 is PSF-matched to F158 and a scaled F158 subtracted; blue excess at 0.45-3.0" is scored for arcs. The cut (arc score >= 16.6) was set in round 2 and frozen for round 3. Claude graded passing targets A/B/C/N on shuffled sheets that also held injected lenses; B's were zoomed.

**Recall** (round 3; 3,966 injected SIS lenses, theta_E 0.5-2.0", arcs F158 22-25.5; hosts that pass alone excluded). Score recall is 0.436 for arcs brighter than 23.5 and 0.091 fainter. Eye recall is 17/31 for bright arcs (95% interval 0.38-0.71) and 0/8 for faint (upper limit 0.32); every A grade went to an injection, so the viewing was not effectively blind and eye recall is optimistic. Combined recall for bright arcs: 0.24, at most 0.31; 0.10 over all injected arcs.

**Never scored.** Recall covers scored galaxies only. `o3_targets.py` kept one row per galaxy over all cells before the cells were chosen, so a galaxy in a searched cell could be assigned to an overlapping cell that was never fetched. That lost 15-29% of eligible galaxies inside searched cells (2,889-6,487; bounds in `dedup_audit.txt`). The loss is uneven: 11 of 26 fields have none, and at the upper count 6 have more never scored than scored (`dedup_audit_fields.csv`).

## Measured

**Grades.** 0 A, 13 B (12 galaxies), 83 C; no B was vetted as a lens. Measured B features other than w175 are bluer than their galaxies but bow only 0.03-0.46 as much as a galaxy-centred arc would. The estimator reads low (0.29-0.97 on synthetic centred arcs modelled on w172's, `w172_sagcheck.txt`), so w123 (0.46) is not securely straight; the others (at most 0.14) fall below that range, which was not tested at their radii and spans. v112 and v395 could not be measured; w063, w068 and w355 were zoomed and set aside by eye as edge-on galaxies, unmeasured (a zoom-stage judgment not in the attached notes, which say "straight" for all three and "likely an edge-on galaxy" for w355 only). Round 2 also noted v054, a C, as weak: a knotty ring at about 0.6" centred on its galaxy, which a curvature test cannot separate from an Einstein ring (judgment: a star-forming ring; zoom description, the attached note says only "partial ring above the core"). Only 6 of round 3's 50 C's were zoomed.

**w172, passed over.** The galaxy at RA 247.20847, Dec +75.13183 (F158 18.81) scored 116.9 (rank 38 of 6,488 kept round-3 targets), was graded C ("small curved residuals around the core") and so never zoomed. It is Roman J162850.04+750754.6, published independently as a strong-lens candidate by @montnyc (`roman-j162850-750754`) about six hours after this entry. A re-vet from the saved stamps on 2026-12-14 grades it B: three blue tangential features at 0.60", 0.79" and 1.07", 1.4-1.8 mag bluer than the galaxy in F062-F158. Neither an SIS lens nor a plain ring or spiral fits them; @montnyc's lens model was not tested here. Their page puts our miss down to the colour match in cell 248p76x44y49; the galaxy was scored in the overlapping cell 248p76x51y44 and lost at grading.

**w175, weak candidate** (coordinates above). A curved tangential band north of its galaxy over 80 deg, ridge radius falling from 1.87" to 1.52"; F158 22.22; 0.88 mag bluer than the galaxy in F062-F158 (3.6 sigma), outside the injected colour range. Four tests under a rule written first were logged as neither for nor against: no closed ring after model subtraction; a predicted SIS counter-image too faint to test (1.2-3.7 sigma, 5 needed); an SED within 0.9 sigma of the hook that continues the arc and 2.0 of the galaxy's outskirts; no catalogue listing. Read literally, test 3 counts against, because the arc matches the hook; a note logged before the test set that comparison aside. One against still leaves it weak (two are needed). A second curved residual on the SE side suggests a two-armed spiral (judgment).

## Inferred

**Expected number.** Euclid Q1 found about 7.9 grade-A/B lenses per deg2: about 27 in round 3's 3.45 deg2, and about 2 after combined recall and the never-scored fraction, fewer once lens galaxies outside the target cuts are counted. Finding none is not evidence of a deficit.

## Confidence

Counts, areas and recall are computed; recall holds for this injection model only (symmetric SIS, smooth source, F087-F158 -0.3 to +0.3, no added noise). Verdicts on features are judgments. Whether w172 or w175 is a lens is open.

## Left out

- **1020_A** (Hendrik, `roman-wfi-lens-candidates-hendrik`; RA 141.13832, Dec +26.75652) lies in searched cells 142p27x40y40 and 142p27x60y40. Its galaxy was not a target (nearest target 7.9" away; the cut that removed it was not checked), and its red arc at 3.5" is outside the scorer's design (blue excess within 3.0").
- **Colour match.** 1,113 of 25,097 catalogue rows (4.4%) passing the other cuts had no F087 source within 3 px. One is Jacobs+2019 table 5 (RA 329.0754583, Dec -47.9528806), the only entry of 8 lens catalogues inside a searched cell.
- **Also unseen:** arcs fainter than F158 23.5; lens galaxies fainter than 20.5, elongated or within 20" of a bright star; the 1,747 of 2,683 cells not searched. Round 2's recall is not quoted (its score was developed on its own cells).
- **Pixel scale.** Scripts assumed 0.056"/px, the WCS gives 0.055: radii other than w175's and w172's are about 2% large.

## Open questions

- Spectra of w172 and w175.
- Score the never-scored and colour-match-lost galaxies; zoom the remaining C's; test the sagitta estimator at each feature's radius.
- Injections with clumpy sources and a wider colour range.

## Reproduce

`python verify.py` in `findings/code/roman-1020-lens-search-null/` re-checks this page against the attached outputs; `lens_entry.py` builds it.

## Corrections

**2026-12-14**, after an audit. The page was also shortened; the first version is in the repository history.
1. **w172.** The first version said no credible lens was found; w172, graded C and never zoomed, is @montnyc's published candidate. Title and claim changed.
2. **Never scored** galaxies (15-29%) were not disclosed.
3. **Area** was 5.46 deg2, counting overlapping cells more than once; it is 4.51.
4. **Combined recall** "at most 0.24" was the point estimate; the limit is 0.31. Faint eye recall "zero" is 0/8. Expected lenses after losses: about 2, not 3.
5. **Recall splits** by theta_E (0.216 / 0.282 / 0.314 for 0.5-1.0 / 1.0-1.5 / 1.5-2.0") and PSF (0.197 borrowed against 0.295 own) included hosts that pass alone. Host-excluded: 0.173 / 0.251 / 0.282 and 0.168 against 0.259.
6. **w175:** "0 against" depends on the reading of test 3. **Sagitta:** the estimator's bias was unknown; "straight" is withdrawn for w123 and is less secure for the rest. **1020_A** added; prior-work check re-run.
