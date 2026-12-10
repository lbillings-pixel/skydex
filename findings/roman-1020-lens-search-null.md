---
id: roman-1020-lens-search-null
name: "Roman program 1020 strong-lens search: no credible lens (one weak candidate)"
short_description: "No strong lens found around 13,717 galaxies in early Roman images; one weak arc candidate"
claim: "A pixel search of 936 Roman WFI program-1020 sky cells (about 5.5 deg2 nominal) around 13,717 bright smooth galaxies found no credible galaxy-scale strong lens. In round 3, injected lenses put the search's recall at no more than 0.24 for lensed arcs brighter than F158 23.5 and near zero for fainter ones. The most lens-like feature, w175, remains a weak, unconfirmed candidate."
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
  fov_arcsec: 11.8
  scale_label: '11.8" across, north up, east left; centred on the w175 host galaxy'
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
    value: "936 sky cells, ~5.5 deg2"
    dim: "13,717 unique galaxies scored · F158 16.5-20.5"
  - label: score recall
    value: "0.44 (arcs < 23.5) · 0.09 (fainter)"
    dim: "round 3, 3,966 injected SIS lenses, theta_E 0.5-2.0\""
  - label: eye recall
    value: "17/31 bright · 0/8 faint"
    dim: "blind viewing; an upper bound (injections recognisable)"
  - label: combined recall
    value: "<= 0.24 (arcs < 23.5)"
    dim: "round 3; <= 0.10 over all injected arcs"
  - label: real grades
    value: "0 A · 13 B · 83 C"
    dim: "rounds 2 + 3 (B: 12 galaxies); none vetted as a lens; w175 stays weak"
  - label: w175
    value: "weak candidate"
    dim: "4 pre-registered tests: 0 for, 0 against"
viewer_data:
  export_pill: "Roman 1020 lens search · no credible lens · round-3 recall <= 0.24 for arcs brighter than 23.5"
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
      - label: "Eye recall, A/B grades in blind viewing (17/31 bright, 0/8 faint; upper bound)"
        color: '#7c3aed'
        style: points
        points:
          - [22.75, 0.548, 0.089]
          - [24.5, 0.000]
reproduce:
  command: "python -I tools/lens_entry.py <repo_root>   # run in a folder holding o3/ (outputs) and tools/ (the scripts attached here); see data_inputs"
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
      label: "Round-3 totals, combined recall, expected yield"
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
    - path: findings/code/roman-1020-lens-search-null/lens_entry.py
      label: "Builds this page; every quoted number is parsed or computed here"
    - path: findings/code/roman-1020-lens-search-null/entry_recall_table.csv
      label: "Score recall by lensed-arc magnitude (plotted)"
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
      label: "Round 3 totals output"
  repo: null
  data_inputs: "Roman WFI program 1020 L3 sky-cell coadds (F087, F158; F062-F213 for w175) and L4 source catalogues from the public STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1020/), read with HTTP range requests; about 148 GB of arrays streamed and not kept. Gaia DR3 for star vetoes. VizieR (CfA mirror) for the catalogue checks."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1020"
  measured_by: "Roman Science Operations Center pipeline at STScI (L3 coadds, L4 catalogues); target selection, scoring, injections, blind grading and the w175 follow-up by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Roman WFI commissioning, program 1020"
  release: "Public files on the STScI/AWS open-data bucket as served on 2026-12-09 and 2026-12-10"
  usage_rules: "Public, no proprietary period. Commissioning data; STScI notes the catalogue parameters are not tuned for flight data."
known_check:
  date: "2026-12-10"
  sources:
    - "8 published lens-candidate catalogues (Diehl+2017, Jacobs+2019 x2, Huang+2020, Huang+2021, Rojas+2022, O'Donnell+2022, Zaborowski+2023), 7,360 entries, downloaded whole from VizieR and matched to every searched cell. Coverage is partial: the DES/DELVE lists reach only 5 of the 26 searched fields (228m03, 325m38, 325m42, 327m50, 329m42); 6 fields (119 cells) have no entry of any list within 6 deg; the rest are covered at most by the DECaLS/DESI lists (Huang+2020/2021). 1 entry inside a searched cell (not on a target; see Left out); none within 3\" of any of the 96 A/B/C-graded galaxies"
    - "SIMBAD TAP (CfA mirror; the CDS host returned 404; mirror verified at M31): nothing within 30\" of w175; no lens-type object in the program-1020 footprint"
    - "VizieR, targeted tables at w175: DES DR2 (host found, 0.16\"), Legacy Surveys DR8 south photo-z (host found), DESI DR1, Galaxy Zoo DESI and LS DR10 photo-z (no rows within 30\": not covered)"
    - "NED TAP (the objsearch service returned 503 all day; TAP verified at M31, 168 objects): 4 objects within 30\" of w175, all WISE sources without redshift; the host is WISEA J215559.68-475454.9 (0.5\")"
  result: "No known or candidate lens at w175; one CNN-selected candidate (Jacobs+2019 table 5) lies inside the searched area but its galaxy was not on the target list"
reported_to: "not yet"
---

## Evidence

**What was searched.** Two rounds of the same pixel search over Roman WFI program-1020 L3 sky cells: round 2, 259 cells chosen by a depth and linear-feature rule fixed before looking (the development round), and round 3, the remaining 677 cells passing that rule. Nominal area 1.51 + 3.95 = 5.46 deg2 at the catalogue WCS scale of 0.055"/px (cells overlap slightly). Targets are bright, smooth, round-ish galaxies: F158 16.5-20.5, half-light radius 0.25-1.5", ellipticity < 0.45, with an F087 colour; 16,124 target rows, 13,882 kept after star, spike, edge and masked-core vetoes (13,717 unique galaxies).

**How.** For each target, F087 is PSF-matched to F158 and a scaled F158 is subtracted, leaving blue excess; the azimuthally symmetric part is removed and tangential arcs, rings and pairs are scored. The cut (arc score >= 16.6) was set in round 2 and frozen for round 3. Cells without enough PSF stars borrow the PSF of the nearest cell in the same field.

**Recall, measured with injections through the whole pipeline.** Singular-isothermal-sphere lenses of an exponential source (theta_E 0.5-2.0", lensed F158 22-25.5, F087-F158 -0.3 to +0.3) were added to real targets before scoring, 3,966 in round 3. Score recall at the frozen cut, on hosts that do not pass by themselves: 0.236 overall, 0.436 for arcs brighter than 23.5, 0.091 fainter. By Einstein radius (all injections): 0.216 / 0.282 / 0.314 for theta_E 0.5-1.0 / 1.0-1.5 / 1.5-2.0". Cells with borrowed PSFs recover 0.197 against 0.295.

**Blind viewing.** Every passing real target was graded A/B/C/N on shuffled contact sheets that also held injected lenses (9% of round-3 panels), before the key was read, by Claude against a rubric written beforehand. Eye recall on the injections: 17/31 for arcs brighter than 23.5 and 0/8 fainter. All A grades went to injections in both rounds, so the idealised injections are recognisable as a class: the viewing was not effectively blind and eye recall is an upper bound. Combined recall (score x eye) is at most 0.24 for arcs brighter than 23.5, 0.10 over all injected arcs, and zero for fainter arcs.

**Known-candidate check over the whole area.** The 8 lens-candidate catalogues listed under known_check were downloaded whole and matched to every searched cell. Their coverage is partial: the DES and DELVE lists reach only 5 of the 26 searched fields, and 6 fields (119 of 936 cells) have no entry of any list within 6 deg. Only one entry falls inside a searched cell, and its galaxy was not a target (Left out). So recall rests on injections alone; no known lens was available to recover.

## Measured

**Real grades.** Round 2: 0 A, 4 B, 33 C. Round 3: 0 A, 9 B, 50 C. Every B was zoomed. Round 3: edge-on galaxies were rejected on sight and the rest measured (w325 had already been measured in round 2 as v006). The 4 measured round-3 features other than w175 are 0.7-1.0 mag bluer (F087-F158) than their galaxies, but straight or bulging toward the galaxy: ridge sagittas 0.025-0.035" where an arc centred on the galaxy would bow by 0.076-0.341". They read as background galaxies seen edge-on, disks, rings or spiral structure. Round 2's four B's: v006 (sagitta 0.017" against 0.149") and v204 (0.008" against 0.271") are straight; for v112 and v395 the vetting mask merges with the galaxy's own residual, so they could not be measured (judgment: a streak in the outskirts of a bright galaxy, and the blue rim of an inclined disk). Round 2 also noted v054, a C, as weak: a knotty ring at about 0.6" centred on its galaxy, which a curvature test cannot separate from an Einstein ring (judgment: a star-forming ring).

**w175, the one weak candidate.** RA 328.998906, Dec -47.915292; host F158 19.94 (catalogue), DES J215559.73-475454.9 (g 22.2727, r 21.2688, i 20.7547, z 20.4378, Y 20.3881).
- Feature: a tangential curved band north of the galaxy spanning PA ~310 deg through north to ~30 deg (80 deg of azimuth). Its ridge radius falls from 1.87" to 1.52" across it, so it does not sit at one radius about the galaxy.
- Brightness from the seven-band residual (calibration checked against the catalogue's 0.8" apertures): F158 23.50 for the main arc and 22.62 for the hook that continues down its west side, 22.22 together (both about 0.04 mag bright from the pixel-scale convention). Arc colours m - m(F158): F062 +1.12; F087 +0.41; F106 +0.09; F129 +0.14; F184 -0.17; F213 +0.09. Galaxy (r < 1"): F062 +2.00; F087 +1.10; F106 +0.53; F129 +0.38; F184 -0.27; F213 -0.40. PSF/aperture floor 0.22 mag.
- The arc is bluer than the galaxy by 0.88 mag in F062-F158 (3.6 sigma) and 0.69 in F087-F158 (3.0 sigma). Its largest colour step falls at F062->F087, where the galaxy's does (consistent with a similar redshift, not proof). Arc F087-F158 is +0.41, outside the injected colour range, so the measured recall does not strictly cover a feature like this.

**w175 tests, outcome rule written before running them** (2+ against and none for: probably not a lens; 2+ for and none against: candidate; otherwise weak). All four landed in neither column:
1. Model subtraction: residual S/N in the gap between galaxy and arc 1.24 against 0.34 +- 0.48 elsewhere at the same radii; no closed ring.
2. SIS counter-image at the measured tangential stretch: the predicted counter-image would stand 1.2 sigma (clipped mask) or 3.7 sigma (wide mask) above the noise and is not seen; "against" needed 5 sigma.
3. SED: arc against hook at most 0.9 sigma in any colour; arc against the galaxy's outskirts at most 2.0 sigma.
4. Catalogues: not listed anywhere; host photo-z 0.651 +- 0.166 (Legacy Surveys DR8). An SIS needs 245-299 km/s for the Einstein radii of test 2 at that redshift (z_s 2.5-1.5), a massive but possible galaxy; 8 photo-z neighbours within 30" against 4.0 expected.

Outcome: weak candidate. After the rule was applied, a galaxy-model residual (second cutout frame) showed a second curved residual on the SE side at 0.83-1.33" (peak S/N 5.6), wrapping the core opposite the arc. Together they look like a two-armed spiral; this is a judgment call made after the tests and does not change the outcome.

## Inferred

**Expected number.** Euclid Q1 found about 7.9 grade-A/B lenses per deg2. Over round 3's 3.95 deg2 that is about 31 before losses, and about 3 after the combined recall. This ignores lenses whose deflector is not on the target list, which is not quantified, so it is an upper figure. Finding none is therefore not evidence of a lens deficit; the result bounds what this search could see, not the sky.

## Confidence

The recall numbers are computed. They hold for this injection model only: a symmetric SIS, a smooth source, the stated colour range and no added noise. Eye recall is an upper bound. The verdicts on individual features (straight, spiral, ring) are judgment calls supported by the sagitta and colour measurements. Whether w175 is a lens is open.

## Left out

- **Galaxies not on the target list.** The F087 colour match needs a source within 3 px; it dropped 1,113 of 25,097 catalogue rows (4.4%; rows, before removing repeats in overlapping cells) that passed every other cut. The one published candidate inside the searched area, Jacobs+2019 table 5 (CNN-selected, not visually graded) at RA 329.0754583, Dec -47.9528806, is one of them (F158 17.74, F087 centroid 3.3 px away). A non-blind look at the Roman stamp shows a face-on disk with spiral or ring structure and no clear arc.
- **Faint arcs.** The search is effectively blind to lensed arcs fainter than F158 23.5, and to lens galaxies outside the target cuts: fainter than 20.5, elongated, or within 20" of a bright star.
- **Unsearched cells.** 1,747 of the 2,683 program-1020 sky cells with catalogues were not fetched: they fail the depth and linear-feature rule or hold no target.
- **Round 2 recall.** Not quoted as a result: round 2's score was developed on its own cells while looking at top scorers. Round 3 used the frozen cut.
- **An earlier catalogue-only pass** (round 1) is not part of this entry.
- **Pixel scale.** The scripts assumed 0.056"/px; the catalogue WCS gives 0.055"/px. Areas, the w175 ridge radii and the SE-residual radii on this page use the WCS scale; other radii, sagittas and Einstein radii are as the scripts give them (about 2% large), and stamp fluxes are about 0.04 mag bright. Colours, S/N values and test outcomes are unaffected.

## Open questions

- A spectrum of w175's arc and host (lens and source redshifts) would settle it; so would deeper or sharper imaging of the SE residual and the hook.
- Score the galaxies lost to the colour match (1,113 rows), the Jacobs+2019 candidate among them.
- Injections with realistic, clumpy sources and a wider colour range would make the recall less idealised.

## Reproduce

Scripts and outputs are under `findings/code/roman-1020-lens-search-null/`. Run from a working folder that holds the `o3/` outputs: `o3_cells.py` / `o3_cells2.py` (cells), `o3_targets.py` (targets), `o3_score.py` (score, injections), `o3_viewlist.py` and `o3_unblind.py` (blind viewing), `o3_vet.py` (vetting), the `w175_*.py` scripts (follow-up), `o3_knownrecov.py` (catalogue check), and `lens_entry.py` (this page). Pixel data are streamed from the public bucket with HTTP range requests; see data_inputs.

## Corrections

None yet.
