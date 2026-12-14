---
id: roman-ecliptic-stare-rotation
name: 805180 (2016 CY371)
batch_count: 18
short_description: "Candidate super-fast-spinning asteroid (1.81 h) and 17 more spin periods from one Roman stare"
claim: "Candidate super-fast rotator: main-belt asteroid 805180 (2016 CY371), about 0.6-1.7 km across, rotates in 1.813 ± 0.001 h with a 0.26 mag double-peaked light curve, below the ~2.2 h spin barrier; significant in each of the three filter segments of the 13.8 h Roman WFI ecliptic stare (program 1083) and found independently in two of them, with 17 further rotation periods (0.6-4.0 h) for known and uncatalogued asteroids. Not independently confirmed."
claim_type: new measurement (rotation periods; no prior period in JPL SBDB for any of the 15 known objects)
status: candidate
kind: asteroid-rotation
moving: true
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-12'
viewer: data-plot
coords:
  ra_deg: 302.906403
  dec_deg: -19.824477
  epoch_mjd: 61313.9676
identifiers:
- 805180 (2016 CY371)
- Roman program 1083, ecliptic stare 2026-09-30/10-01 (Dataset K)
summary_rows:
- label: "lead object"
  value: "805180 (2016 CY371): P = 1.813 ± 0.001 h"
  dim: "0.26 mag · U = 3 · significant in all 3 filter segments (7.6 rotations)"
- label: "size"
  value: "0.81 km (albedo 0.25) to 1.65 km (0.06)"
  dim: "H = 17.58 from this photometry; JPL H = 18.09 gives 0.64 to 1.31 km"
- label: "weakest link"
  value: "peak count: 3.5σ margin (3σ rule of 2026-12-11)"
  dim: "four peaks per turn would mean a normal 3.63 h rotator; four-peak test p = 0.35"
- label: "periods"
  value: "18 at U ≥ 2 (3 at U = 3)"
  dim: "15 known asteroids, 3 uncatalogued · 105 of 187 tracks analysed"
- label: "fast fraction"
  value: "0.015 at ≥ 0.3 km (1 of 80)"
  dim: "0.030 over all sizes (N = 102) · completeness-corrected"
- label: "controls"
  value: "2,923 injected constant trails · 1,050 variable"
  dim: "false-alarm calibration failed its registered check; recalibrated (disclosed)"
viewer_data:
  export_pill: "805180 spins in 1.81 h · candidate super-fast rotator · Roman WFI"
  plot: {"mode": "phase", "x_label": "Rotational phase (P = 1.813 h, double-peaked)", "y_label": "Magnitude relative to segment mean", "invert_y": true, "series": [{"label": "Roman F106", "color": "#16a34a", "style": "points", "points": [[0.1369, 0.1285, 0.0146], [0.1843, 0.1267, 0.0155], [0.2318, 0.1534, 0.0158], [0.2792, 0.0991, 0.0151], [0.3267, 0.0237, 0.0137], [0.4691, -0.0981, 0.0131], [0.5165, -0.1033, 0.0136], [0.564, -0.1126, 0.0136], [0.6114, -0.0438, 0.014], [0.7063, 0.0048, 0.0142], [0.7538, 0.003, 0.0142], [0.8013, 0.0335, 0.0138], [0.9436, -0.0593, 0.013], [0.9911, -0.0567, 0.0134], [0.3708, -0.0331, 0.0139], [0.608, -0.0653, 0.0143], [0.6555, -0.0146, 0.0133], [0.7979, -0.0104, 0.0147], [0.8928, -0.0008, 0.0141], [0.9402, -0.0362, 0.0142], [0.9877, -0.0251, 0.0141], [0.0352, -0.0231, 0.0135], [0.0826, 0.08, 0.0148], [0.1775, 0.1239, 0.0158], [0.225, 0.136, 0.0161], [0.2724, 0.129, 0.0157], [0.3199, 0.0501, 0.0145], [0.3674, -0.0346, 0.0133]]}, {"label": "Roman F146", "color": "#2563eb", "style": "points", "points": [[0.0, -0.0536, 0.0077], [0.0475, 0.0109, 0.0076], [0.0949, 0.0671, 0.0082], [0.1424, 0.1185, 0.0084], [0.1898, 0.1329, 0.0084], [0.2373, 0.1381, 0.0087], [0.2847, 0.0934, 0.008], [0.3322, 0.0145, 0.0081], [0.3797, -0.0425, 0.0079], [0.4746, -0.1164, 0.0074], [0.522, -0.1181, 0.007], [0.5695, -0.0782, 0.0075], [0.6169, -0.0538, 0.0071], [0.6644, -0.0162, 0.0075], [0.7119, 0.0015, 0.0081], [0.7593, 0.0045, 0.0081], [0.8068, 0.0134, 0.0075], [0.8542, -0.0015, 0.0081], [0.9491, -0.0425, 0.0074], [0.9966, -0.0454, 0.0076], [0.0915, 0.0745, 0.0082]]}, {"label": "Roman F158", "color": "#dc2626", "style": "points", "points": [[0.4104, -0.0598, 0.014], [0.6002, -0.049, 0.0136], [0.6477, -0.0033, 0.013], [0.6952, 0.0584, 0.0139], [0.8375, 0.0222, 0.0146], [0.9324, -0.0161, 0.013], [0.9799, -0.0472, 0.0124], [0.0274, 0.0047, 0.0141], [0.0748, 0.0485, 0.0142], [0.1223, 0.1322, 0.0141], [0.1697, 0.1462, 0.0137], [0.3596, -0.0048, 0.0136], [0.407, -0.0543, 0.0145], [0.4545, -0.0916, 0.0132], [0.5494, -0.0882, 0.0126], [0.6443, -0.0198, 0.0136], [0.6918, 0.0165, 0.0127], [0.7392, 0.03, 0.014], [0.8816, 0.0045, 0.0141], [0.929, -0.0227, 0.0135], [0.9765, -0.0339, 0.0131], [0.024, -0.0234, 0.0138], [0.0714, 0.0641, 0.016], [0.1663, 0.1218, 0.0149], [0.2138, 0.1888, 0.0156], [0.2612, 0.1337, 0.0161], [0.3087, 0.0475, 0.0143], [0.3562, 0.0033, 0.0133], [0.4511, -0.0835, 0.0127], [0.4985, -0.0929, 0.0127], [0.546, -0.0956, 0.0127], [0.5935, -0.0367, 0.0127]]}, {"label": "two-harmonic fit", "color": "#111827", "style": "line", "points": [[0.0, -0.0243], [0.01, -0.0171], [0.02, -0.009], [0.03, -0.0001], [0.04, 0.0095], [0.05, 0.0197], [0.06, 0.0303], [0.07, 0.0411], [0.08, 0.0521], [0.09, 0.0631], [0.1, 0.0739], [0.11, 0.0844], [0.12, 0.0943], [0.13, 0.1036], [0.14, 0.1121], [0.15, 0.1197], [0.16, 0.1262], [0.17, 0.1316], [0.18, 0.1357], [0.19, 0.1384], [0.2, 0.1398], [0.21, 0.1397], [0.22, 0.1381], [0.23, 0.1351], [0.24, 0.1306], [0.25, 0.1247], [0.26, 0.1175], [0.27, 0.109], [0.28, 0.0993], [0.29, 0.0886], [0.3, 0.0769], [0.31, 0.0644], [0.32, 0.0513], [0.33, 0.0377], [0.34, 0.0238], [0.35, 0.0098], [0.36, -0.0042], [0.37, -0.0181], [0.38, -0.0315], [0.39, -0.0444], [0.4, -0.0567], [0.41, -0.0681], [0.42, -0.0786], [0.43, -0.0879], [0.44, -0.0962], [0.45, -0.1031], [0.46, -0.1088], [0.47, -0.1131], [0.48, -0.116], [0.49, -0.1175], [0.5, -0.1177], [0.51, -0.1165], [0.52, -0.114], [0.53, -0.1103], [0.54, -0.1056], [0.55, -0.0997], [0.56, -0.093], [0.57, -0.0855], [0.58, -0.0774], [0.59, -0.0688], [0.6, -0.0599], [0.61, -0.0507], [0.62, -0.0416], [0.63, -0.0325], [0.64, -0.0237], [0.65, -0.0153], [0.66, -0.0075], [0.67, -0.0002], [0.68, 0.0063], [0.69, 0.0119], [0.7, 0.0167], [0.71, 0.0205], [0.72, 0.0233], [0.73, 0.0251], [0.74, 0.0258], [0.75, 0.0256], [0.76, 0.0244], [0.77, 0.0224], [0.78, 0.0194], [0.79, 0.0158], [0.8, 0.0115], [0.81, 0.0067], [0.82, 0.0014], [0.83, -0.0041], [0.84, -0.0098], [0.85, -0.0155], [0.86, -0.0211], [0.87, -0.0264], [0.88, -0.0313], [0.89, -0.0357], [0.9, -0.0394], [0.91, -0.0424], [0.92, -0.0445], [0.93, -0.0457], [0.94, -0.0459], [0.95, -0.045], [0.96, -0.043], [0.97, -0.04], [0.98, -0.0358], [0.99, -0.0306], [1.0, -0.0243]]}]}
reproduce:
  command: "see findings/code/roman-ecliptic-stare-rotation/README.md (pipeline order and arguments)"
  files:
  - path: findings/code/roman-ecliptic-stare-rotation/README.md
    label: How to rebuild, in order
  - path: findings/code/roman-ecliptic-stare-rotation/catalog.csv
    label: "The 18 rotation periods (U >= 2, headline scheme B): period, amplitude, flags, sizes, colours"
  - path: findings/code/roman-ecliptic-stare-rotation/rotation_objects.csv
    label: "All 187 tracks: selection, labels under the three FAP schemes, H, sizes"
  - path: findings/code/roman-ecliptic-stare-rotation/fast_fraction.csv
    label: "Fast-rotator fraction per size bin and scheme, with intervals"
  - path: findings/code/roman-ecliptic-stare-rotation/k0123_lightcurve.csv
    label: "K0123 = 805180 photometry: JD (UTC, mid-exposure), filter, AB mag, relative mag, phase"
  - path: findings/code/roman-ecliptic-stare-rotation/hf_lightcurve_check.csv
    label: "Light-curve tests on the independent Hugging Face photometry"
  - path: findings/code/roman-ecliptic-stare-rotation/crossmatch_report.txt
    label: "Cross-match with the Hugging Face release and other Skydex 1083 entries"
  - path: findings/code/roman-ecliptic-stare-rotation/bad_epochs.csv
    label: "Correction 2026-12-14: epochs with a displaced forced position (sweep of all 105 objects)"
  - path: findings/code/roman-ecliptic-stare-rotation/verify.py
    label: "Check: recomputes the 805180 numbers and the table from the attached files (standard library only)"
  - path: findings/code/roman-ecliptic-stare-rotation/abstract.md
    label: "Abstract"
  - path: findings/code/roman-ecliptic-stare-rotation/prereg_rotation.md
    label: "Pre-registration, with the dated log of every deviation (section 11)"
  - path: findings/code/roman-ecliptic-stare-rotation/results_rotation.md
    label: "Results note (R6) and cross-match"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_sample.py
    label: "Pipeline: rot_sample.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_controls.py
    label: "Pipeline: rot_controls.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_cutouts.py
    label: "Pipeline: rot_cutouts.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_phot.py
    label: "Pipeline: rot_phot.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_select.py
    label: "Pipeline: rot_select.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_period.py
    label: "Pipeline: rot_period.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_inject_params.py
    label: "Pipeline: rot_inject_params.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_eps.py
    label: "Pipeline: rot_eps.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_horizons.py
    label: "Pipeline: rot_horizons.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_results.py
    label: "Pipeline: rot_results.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_crossmatch.py
    label: "Pipeline: rot_crossmatch.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_k0123_export.py
    label: "Pipeline: rot_k0123_export.py"
  - path: findings/code/roman-ecliptic-stare-rotation/rot_badepoch.py
    label: "Pipeline: rot_badepoch.py"
  repo: https://github.com/lbillings-pixel/skydex/tree/982204111b18952db0d9ed8a87764acc93c16269/analyses/ecliptic-movers
  data_inputs: "Public Roman L2 *_cal.asdf images and L4 *_cat.parquet catalogues of program 1083 at s3://stpubdata/roman/public/1083/ (anonymous; 463 GB of _cal files streamed and deleted); track list from findings/code/roman-ecliptic-stare-asteroids/; JPL Horizons (observer 500@-211) and JPL SBDB; Hugging Face dataset rpinho1/roman-1083-ecl-moving-objects (revision 07a344509baf) for the cross-check."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, WFI, program 1083 (STScI commissioning Dataset K); public data from MAST"
  measured_by: "@lbillings-pixel with Claude (Anthropic)"
  found_by: "@lbillings-pixel with Claude (Anthropic)"
data:
  survey: "Nancy Grace Roman Space Telescope, Wide Field Instrument"
  release: "Program 1083 L2/L4 products, public on MAST / s3://stpubdata (visits r0108301001-003)"
  usage_rules: "Public, non-proprietary archive data"
known_check:
  date: '2026-12-14'
  sources:
  - "JPL SBDB API, phys-par (rotation period field, from the Asteroid Lightcurve Database): no period for any of the 15 known objects; positive control 1566 Icarus returns 2.2726 h"
  - "ALCDEF database search (alcdef.org, updated 2026-12-12): no matches for 805180 or 2016 CY371; positive control 1566 Icarus returns 52 lightcurve blocks"
  - "arXiv API full-text search for 2016 CY371 and for 805180 + asteroid: 0 results. A general web search was blocked (not checked)"
  - "Identity of the known objects: JPL SB Identification and Horizons, as in roman-ecliptic-stare-asteroids"
  - "Hugging Face release rpinho1/roman-1083-ecl-moving-objects (2026-12-09): same images, independent photometry, no periods published"
  - "Other Skydex entries on program 1083 (@Paulhb7, @Alhwyn, @Belzedar94, @twobitapps, @hparadiz, @Paureel): no overlap with the 187 tracks"
  - "Re-checked 2026-12-14: JPL SBDB still has no period for any of the 15 (control 1566 Icarus 2.2726 h); Zenodo search finds no record on the rotation of 805180"
  - "Skydex entry roman-commissioning-mover-rotation-limits (@pmcao, 2026-12-12): 11 distant movers in programs 1020 and 1049, none of these objects"
  - "Note: the automatic SkyBoT check is geocentric; from Roman (near L2) 805180 can be shifted by up to about 18 arcmin of parallax (0.01 au baseline at 1.87 au), so it need not be in that cone"
  result: "No published rotation period found: for 805180 in JPL SBDB, ALCDEF or arXiv; for the other 14 known objects in JPL SBDB (3 objects are uncatalogued)."
reported_to: "not yet (ALCDEF light-curve file prepared, not submitted)"
---

## Summary

**805180 (2016 CY371) is a candidate super-fast rotator.** In the 13.8-hour Roman stare at the ecliptic of
2026-09-30/10-01, this roughly 1 km main-belt asteroid brightens and fades twice every 1.813 ± 0.001 h, by 0.26 mag.
Rubble piles larger than about 0.3 km rarely spin faster than about 2.2 h. It is a *candidate* because two maxima per
rotation are preferred over four by only 3.5σ; with four it would be an ordinary 3.63 h rotator.

The same analysis gives 17 more periods (0.6–4.0 h). The plan was registered before the full run, and every departure
is logged in `prereg_rotation.md` §11.

## Evidence for 805180

- **Period:** 1.8131 h from all 81 epochs. F106 alone gives 1.815 ± 0.010 h and F158 alone 1.810 ± 0.010 h. F146 alone
  covers one rotation and gives 1.93 ± 0.06 h. Each filter segment is significant at the joint period (Δχ² 560–680).
- **Not instrumental:** it passes the six registered vetoes (second aperture, pixel phase, null trails at the same
  frequency, jitter and background, robust refit, leave-one-epoch-out). An independent re-fit from the attached light
  curve gives 1.8131 h and 0.264 mag (`verify.py`).
- **Two peaks, not one:** the single-peaked reading at half the period is worse by Δχ² = 832.
- **Two peaks, not four:** harmonic 2 exceeds harmonic 1 by 3.5σ, against a 3σ rule set on 2026-12-11, before the full
  run. A four-peak fit at 3.63 h does not improve on it (p = 0.35). This does not rule 3.63 h out.
- **Injections:** of 374 slow variable trails put through the pipeline, 2 were labelled fast, neither double-peaked.
- **Independent photometry** (rpinho1, same images, 3× our scatter) neither confirms nor contradicts the period.

## Measured

| object | name | U | P_rot (h) | amp. (mag) | D (km) | flags |
|---|---|---|---|---|---|---|
| K0181 |  | 2 | 0.595 ± 0.002 | 0.41 | 0.28–0.57 | h |
| K0087 |  | 2 | 1.540 ± 0.026 | 0.05 | 0.53–1.09 | h, a |
| K0123 | 805180 (2016 CY371) | 3 | 1.813 ± 0.001 | 0.26 | 0.81–1.65 |  |
| K0044 | (2020 BS153) | 2 | 2.423 ± 0.056 | 0.12 | 0.50–1.02 | h |
| K0039 | (2004 DN69) | 2 | 2.724 ± 0.009 | 0.16 | 0.44–0.89 | h, a |
| K0073 | 125356 (2001 VW62) | 3 | 2.820 ± 0.005 | 0.17 | 1.51–3.08 |  |
| K0118 | 58170 (1990 SB5) | 3 | 2.846 ± 0.004 | 0.28 | 1.75–3.57 |  |
| K0119 |  | 2 | 3.046 ± 0.013 | 0.16 | 0.38–0.78 | h, m |
| K0163 | 311089 (2004 FJ13) | 2 | 3.066 ± 0.412 | 0.18 | 1.48–3.01 | a |
| K0111 | (2022 UQ134) | 2 | 3.089 ± 0.013 | 0.11 | 0.61–1.25 | h, a |
| K0109 | 305365 (2008 BA47) | 2 | 3.141 ± 0.018 | 0.14 | 1.28–2.62 | m |
| K0058 | (2021 RB235) | 2 | 3.341 ± 0.013 | 0.11 | 0.58–1.19 | h, a |
| K0074 | 649299 (2011 CW40) | 2 | 3.478 ± 0.010 | 0.13 | 0.69–1.41 | a |
| K0068 | 398855 (2013 CL50) | 2 | 3.513 ± 0.010 | 0.11 | 0.97–1.98 | h, a |
| K0081 | 273081 (2006 EP14) | 2 | 3.589 ± 0.020 | 0.10 | 1.01–2.06 | h |
| K0101 | 2021 QS12 | 2 | 3.590 ± 0.018 | 0.10 | 0.53–1.08 | h |
| K0086 | 615549 (2003 TK48) | 2 | 3.750 ± 0.023 | 0.10 | 1.06–2.16 | h, a |
| K0126 | 796440 (2009 UT192) | 2 | 3.992 ± 0.004 | 0.44 | 0.59–1.20 | h |

- Flags: **h** = the period may be half this value; **m** = one peak or two per rotation is undecided (margin below
  3σ), so the period may be off by a factor of two; **a** = alias peaks present. Every U = 2 row carries at least one.
  D is for albedo 0.25–0.06.
- **K0074 and K0086 are corrected** (see Corrections). As first posted: K0074 3.470 ± 0.247 h, 0.15 mag; K0086
  3.767 ± 0.346 h, 0.19 mag.
- Period errors come from a bootstrap whose result depends on run order. In one repeat run some U = 1 errors changed
  by up to 2.5×; the U ≥ 2 errors above changed by at most 15%.
- 105 of 187 tracks pass the photometric cut. The other labels: 25 U = 1, 21 lower limits, 41 flat.
- **K0181** (0.595 h) is *not* a candidate: its size straddles the 0.3 km cut and 4 of its 20 control trails peak at
  the same frequency.
- **Reliability from 1,050 injections:** a wrong period in 11/261 at U = 3 (0/249 for double-peaked shapes) and in
  41/197 at U = 2.

## Inferred

- **Size of 805180:** 0.81–1.65 km from our H = 17.58 (albedo 0.25–0.06). JPL's H = 18.09 gives
  0.64–1.31 km. Both are above 0.3 km.
- **Fast-rotator fraction** (P < 2.2 h, amplitude ≥ 0.1 mag, completeness-corrected): 0.015 at D ≥ 0.3 km (1 of 80).
  It rests on one object.

## Confidence

- **805180:** the period is secure. Whether the rotation is 1.81 h or 3.63 h rests on the 3.5σ margin; only an
  independent light curve can settle it.
- **The other 17:** U = 3 periods are reliable by injection. U = 2 periods may be half or twice the true value where
  flagged.
- **False-alarm calibration:** the registered calibration failed its own check, and the headline uses an empirical
  recalibration chosen after that. It runs about 2.5× optimistic for the brightest third. The results as frozen give
  the same fast rotators (`results_rotation.md` §2, §6).

## Left out

- 82 tracks fail the photometric cut. Periods longer than about 4 h cannot be measured.

## Reproduce

`README.md` in the code folder lists the pipeline in order. `verify.py` checks the page against the attached files.

## Corrections

- 2026-12-12: first posting.
- 2026-12-14: an audit with an independent reviewer found one bad epoch (detector WFI10, exposure 50), where the
  forced position was about 37 px off the track of K0014, K0074 and K0086 and the photometry measured empty sky. A
  sweep of every epoch of all 105 objects for positions more than 3 px off found no other case (`bad_epochs.csv`). With it
  removed, K0074 and K0086 change as shown: both lose flag m; K0074 also loses h and one of two aliases; K0086 keeps h and a (peak-count margins
  2.3σ → 5.2σ and 1.5σ → 8.2σ); K0014 stays flat; the other 102 objects are unchanged. This is a
  change after the freeze, logged in `prereg_rotation.md` §11. Also corrected: the table now shows the flags; F146
  alone does not give the period independently; the 3σ peak-count rule dates from 2026-12-11; JPL-based sizes are
  given, and the claim's size range is now 0.6-1.7 km (was 0.8-1.7) to include JPL's H. The Hugging Face
  cross-match files use the first-posted periods: with the corrected period K0086 no longer matches (same period for
  4 of 17, not 5; `results_rotation.md` §10). The corrected tables take the three objects' rows from the rerun and all
  other rows from the first posting, because the period code draws every object's bootstrap from one random stream. The text was shortened; the first posting is in the page history.
