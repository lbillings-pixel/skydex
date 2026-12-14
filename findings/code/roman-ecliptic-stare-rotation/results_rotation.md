# Results C1: rotation light curves of the Dataset K asteroids (stage R6)

**Status:** written 2026-12-12 from the frozen pipeline (R3–R5) under the pre-registration
`docs/04_prereg_rotation.md`. That document's §11 logs every deviation, including two crashes after the freeze,
the failed FAP check and its remedy, and this note's plan. The rules in this note were fixed before the code that
produced it was run (commit 152ec07), but they are not blind: R4 periods had already been seen (§11). Published
2026-12-12, with the user's go-ahead, as the Skydex entry `roman-ecliptic-stare-rotation`. Nothing has been sent to
ALCDEF or the Minor Planet Bulletin: drafts are in `outputs/rotation_results/k0123/` and `docs/drafts/` (see §9).

Code: `tools/rot_cutouts.py`, `rot_phot.py`, `rot_select.py`, `rot_period.py` (R3/R4), `rot_inject_params.py`,
`rot_eps.py` (R5), `rot_horizons.py`, `rot_results.py` (R6). Tables: `outputs/rotation_results/`.

## 1. Summary

- **Sample:** 187 tracks; 105 pass the §2 selection (≥ 20 usable epochs over ≥ 1.7 h at median S/N ≥ 10 in one
  segment). Sizes D_p25 0.21–3.4 km (median 0.53 km) for p_V = 0.25, about twice that for p_V = 0.06.
- **Periods (U ≥ 2):** 18 objects under the headline scheme (3 at U = 3, 15 at U = 2), all with P_rot = 0.6–4.0 h. Another
  25 are U = 1, 21 are lower limits (a significant trend within a segment, P ≳ T_seg; Δm 0.04–0.89 mag) and 41 are flat.
- **One super-fast-rotator candidate (§7.3):** K0123 = 805180 (2016 CY371), P_rot = 1.813 ± 0.001 h, 0.26 mag,
  U = 3, significant in all three segments, D = 0.81 km (p_V 0.25) to 1.65 km (p_V 0.06). It rests on a 3.5σ margin
  in the peak count: with fewer peaks it would be a normal 3.63 h rotator, and every slow-labelled-fast injection in R2
  was a U = 3 of this kind. About 0.4 such leaks are expected in its size bin (all shapes; 0 for double-peaked shapes). See §4.
- **K0181** (unmatched): P_rot = 0.595 ± 0.002 h, 0.41 mag, U = 2 from one segment. D_p25 = 0.28 km is just under the
  0.3 km cut, so it is not a candidate by the registered rule. That is borderline: the size scatter from its
  rate-relation distance is 0.23–0.32 km (16–84%), and it would be 0.57 km for a dark surface. 4 of its 20 null trails
  peak at the same frequency, one short of the veto (§4).
- **Fast-rotator fraction** (P < 2.2 h, amplitude ≥ 0.1 mag, efficiency-corrected, development set excluded):
  0.030 over all 102 objects (bootstrap 68%: 0.012–0.053), 0.015 at D_p25 ≥ 0.3 km (1 object of 80) and 0.09 at
  D_p25 < 0.3 km (1 of 20). Each bin rests on one object.

## 2. Method in brief, and what changed after the freeze

- R3 photometry (forced trailed-PSF capsule photometry on difference images, refit tracks), R4 period search
  (two-harmonic Fourier fit per segment offsets, max-of-K χ²₄ FAP from 30 injected constant trails per object, six
  vetoes), R5 completeness (1,050 injected variable trails).
- **Crashes after the freeze** (fixed and logged, every affected stage rerun): the PSF builder rejected every
  stamp with one flagged pixel (fixed; the development results were reproduced); a NaN centroid error stopped two
  photometry workers (fixed; the 162 objects already done are bit-identical).
- **FAP calibration failed the §5.1 check** (50 of 2,923 null trails at FAP ≤ 1e-3, against 2.9 expected). The user
  chose remedy **B**: every FAP is replaced by its rank among the pooled null maxima. That is the headline here.
  The method as frozen, and remedy A (the global cut tightened to 7.9e-7), are reported alongside.
- **Caveat on B:** pooled ranks hold the rate on average only. With each host left out, the bright third of hosts
  (S/N > 62) shows about 2.5× the nominal false-alarm rate at 1e-2, and the faint third about 0.3×. End to end, no null
  trail gets a period label under B.

## 3. Periods

U ≥ 2 objects (headline scheme B). P_rot follows the double-peaked convention; "P or P/2" means a single-peaked
reading at half the period is not excluded at Δχ² 9 (inflated); "peaks ambiguous" means harmonic 1 and 2 differ by
< 3σ; aliases are other periodogram peaks within Δχ² 9. Colours are segment levels of the light-curve model.

| object | name | U | P_rot (h) | amplitude (mag) | flags | D (km), p_V 0.25 / 0.06 | F106 − F146 | F158 − F146 |
|---|---|---|---|---|---|---|---|---|
| K0181 |  | 2 | 0.595 ± 0.002 | 0.41 | P or P/2, 1 segment | 0.28 / 0.57 |  |  |
| K0087 |  | 2 | 1.540 ± 0.026 | 0.05 | P or P/2, 2 alias | 0.53 / 1.09 | −0.04 | −0.01 |
| K0123 | 805180 (2016 CY371) | 3 | 1.813 ± 0.001 | 0.26 |  | 0.81 / 1.65 | +0.02 | −0.07 |
| K0044 | (2020 BS153) | 2 | 2.423 ± 0.056 | 0.12 | P or P/2 | 0.50 / 1.02 | −0.01 | −0.02 |
| K0039 | (2004 DN69) | 2 | 2.724 ± 0.009 | 0.16 | P or P/2, 1 alias | 0.44 / 0.89 | −0.06 | +0.11 |
| K0073 | 125356 (2001 VW62) | 3 | 2.820 ± 0.005 | 0.17 |  | 1.51 / 3.08 | −0.04 | −0.03 |
| K0118 | 58170 (1990 SB5) | 3 | 2.846 ± 0.004 | 0.28 | development set | 1.75 / 3.57 | +0.07 | −0.04 |
| K0119 |  | 2 | 3.046 ± 0.013 | 0.16 | peaks ambiguous, P or P/2, 1 segment | 0.38 / 0.78 | −0.15 | +0.07 |
| K0163 | 311089 (2004 FJ13) | 2 | 3.066 ± 0.412 | 0.18 | 1 alias | 1.48 / 3.01 |  |  |
| K0111 | (2022 UQ134) | 2 | 3.089 ± 0.013 | 0.11 | P or P/2, 1 alias | 0.61 / 1.25 | −0.11 | +0.03 |
| K0109 | 305365 (2008 BA47) | 2 | 3.141 ± 0.018 | 0.14 | peaks ambiguous | 1.28 / 2.62 | −0.10 | +0.07 |
| K0058 | (2021 RB235) | 2 | 3.341 ± 0.013 | 0.11 | P or P/2, 1 alias | 0.58 / 1.19 | −0.18 | +0.05 |
| K0074 | 649299 (2011 CW40) | 2 | 3.470 ± 0.247 | 0.15 | peaks ambiguous, P or P/2, 2 alias | 0.69 / 1.41 | −0.10 | +0.04 |
| K0068 | 398855 (2013 CL50) | 2 | 3.513 ± 0.010 | 0.11 | P or P/2, 1 alias | 0.97 / 1.98 | −0.05 | +0.03 |
| K0081 | 273081 (2006 EP14) | 2 | 3.589 ± 0.020 | 0.10 | P or P/2 | 1.01 / 2.06 | −0.11 | +0.05 |
| K0101 | 2021 QS12 | 2 | 3.590 ± 0.018 | 0.10 | P or P/2 | 0.53 / 1.08 | −0.10 | +0.02 |
| K0086 | 615549 (2003 TK48) | 2 | 3.767 ± 0.346 | 0.19 | peaks ambiguous, P or P/2, 1 alias | 1.06 / 2.16 | +0.01 | −0.06 |
| K0126 | 796440 (2009 UT192) | 2 | 3.992 ± 0.004 | 0.44 | P or P/2 | 0.59 / 1.20 | −0.13 | +0.05 |

- **Label counts of the 105 selected objects:** B: 3 U = 3, 15 U = 2, 25 U = 1, 21 lower limit, 41 flat. As frozen:
  3, 17, 32, 17, 36. Remedy A: 3, 16, 29, 17, 36 (4 demoted). No object gains a period under B.
- 15 of the 18 are known objects (two of them, K0044 and K0058, seen 19–46″ from their predicted places); 3 are
  unmatched (K0087, K0119, K0181). 10 are in the bright S/N tercile, 7 mid, 1 faint (K0181). (Corrected 2026-12-12:
  this line first said 13, counting only the status "known".)
- No period is longer than 4.0 h: a period counts only if a full rotation fits in one segment (§4.3), so slow
  rotators appear as lower limits or flat.
- **Reliability, from R5 injections:** a wrong rotation period at U = 3 in 4% (11/261) over all injected shapes and
  0/249 for double-peaked shapes; at U = 2 in 21% (41/197) over all shapes and 5% (8/162) for double-peaked ones, all 8
  flagged "peaks ambiguous". The all-shapes rates measure how often a body breaks the double-peaked convention in the
  injected shape prior, not only the pipeline.
- **The six objects disclosed beforehand** (variability flagged by the live entry): the four selected are K0031 and
  K0097 (U = 1), K0113 and K0120 (lower limits). None has a U ≥ 2 period.
- **Colours** (U ≥ 2, 16 with all three filters): F106 − F146 median −0.08 mag, F158 − F146 median +0.03 mag.

## 4. Super-fast-rotator candidate K0123 and the K0181 case

**K0123 = 805180 (2016 CY371).** It passes every registered test: FAP far below the pool (empirical FAP at the
3.4e-4 resolution floor), all six vetoes, significant in all three segments separately (7.6 rotations in 13.8 h),
no aliases, no "P or P/2" flag (Δχ² between the double- and single-peaked readings 832). Peak count: the
light curve is double-peaked, with harmonic 2 (0.073) above harmonic 1 (0.063, smear-corrected) by 3.5σ, against the 3σ
ambiguity threshold. That is the weakest link. If the light curve had four peaks per rotation (a strong 4th harmonic), the
rotation would be 2 × 1.81 = 3.63 h, a normal rotator. All four slow-labelled-fast injections of R2 were of exactly
this kind: U = 3 with peak margins of 3.0–7.2σ. In R5, 2 of 374 slow injections that pass §2 were labelled fast, all with
shapes that break the double-peaked convention. That gives about 0.4 expected leaks among the 79 slow objects of its size
bin over all shapes, and 0 for double-peaked shapes. Null trails: 3 of 30 reach a raw (parametric) FAP ≤ 1e-2 and 1 of 30
peaks at its frequency. Its host is in the bright tercile, where pooled FAPs are optimistic by about 2.5× (§2), but at its
significance (Δχ² 560–680 in each segment) that does not matter. Size: H = 17.58 from our photometry and Horizons
geometry, D = 0.81 km (p_V 0.25) to 1.65 km (p_V 0.06), above the 0.3 km cut either way. It needs independent
photometry before any claim beyond "candidate".

**K0181** (unmatched). P_rot = 0.595 ± 0.002 h, 0.41 mag, U = 2 from one segment, faint tercile (S/N 14). The light
curve is almost a pure sinusoid at 0.30 h (harmonic 1 at 0.007 against harmonic 2 at 0.18), read as double-peaked.
Of its 20 null trails, none reaches a raw FAP of 1e-2, but **4 peak at the same frequency**. The veto needs 5 (of 30
registered; this object has only 20), so a frequency of instrumental origin is not excluded. Its distance comes from the
circular-orbit rate relation. Against Horizons for 45 known objects, that relation gives sizes with 16–84% scatter of
0.82–1.14, so D_p25 = 0.23–0.32 km, straddling the 0.3 km cut. Moved into the ≥ 0.3 km bin, it would give 2 fast
objects of 81 there (f ≈ 0.038) and 0 of 19 below. Not a candidate under the registered rule.

## 5. Sizes

- H from the new photometry (filter medians, V − AB offsets of §7.2, H–G with G = 0.15), with Horizons (from Roman)
  for the 54 known objects and the Phase B rate relation otherwise. K0157 and K0175 fall outside the rate relation and
  have no size; they count only in the all-sizes bin (both flat).
- **Checks:** the flux scale matches the published catalogue to a median 0.01 mag per filter. H − H_SBDB over 50
  selected known objects: median +0.03 mag (16–84%: −0.20 to +0.19). NEOWISE: at the NEOWISE albedos, our sizes are
  14–22% smaller than NEOWISE's for K0063 (1.76 vs 2.05 km), K0113 (3.27 vs 3.8 km) and K0165 (3.83 vs 4.9 km), with our
  H 0.16–0.28 mag fainter than SBDB's for these three. The rate relation used for unmatched objects, compared with
  Horizons for 45 known objects: size factor median 0.98, 16–84% 0.82–1.14.

## 6. Fast-rotator fraction (§7.4)

f_fast = (Σ 1/ε_i over fast rotators) / N_sel; fast = U ≥ 2, P_rot < 2.2 h, amplitude ≥ 0.1 mag (with an ambiguous
peak count, 2 P_best < 2.2 h too). ε_i from R5 (K0123: 0.84; K0181: 0.54). Development set excluded. Intervals:
bootstrap over objects for the weighted f; Clopper–Pearson (CP) on the unweighted count.

| scheme | bin | N_sel | fast | f_fast | bootstrap 68% | bootstrap 95% | CP 95% (unweighted) | leak-corrected |
|---|---|---|---|---|---|---|---|---|
| **B** | D_p25 < 0.3 km | 20 | K0181 | **0.093** | 0–0.19 | 0–0.28 | 0.001–0.25 | 0.083 |
| **B** | D_p25 ≥ 0.3 km | 80 | K0123 | **0.015** | 0–0.030 | 0–0.044 | 0.000–0.068 | 0.009 |
| **B** | all sizes | 102 | both | **0.030** | 0.012–0.053 | 0–0.078 | 0.002–0.069 | 0.022 |
| as frozen | < 0.3 / ≥ 0.3 / all | 20 / 80 / 102 | same | 0.076 / 0.015 / 0.027 | | | | 0.069 / 0.009 / 0.019 |
| A | < 0.3 / ≥ 0.3 / all | 20 / 80 / 102 | same | 0.081 / 0.015 / 0.028 | | | | 0.073 / 0.009 / 0.020 |

- **Without the six disclosed objects** (B): 0.098 (N = 19), 0.015 (N = 77), 0.031 (N = 98).
- **Sensitivity** (ε_i scaled for ambiguous recoveries that cannot count as fast): changes f by ≤ 0.001 under B.
- **Leak correction:** 2 of 374 slow injections passing §2 were labelled fast (all with non-double-peaked shapes).
- The two schemes that differ from B change only the efficiency weights; the same two objects are fast under all three.

**Comparison with published fractions (verified in the papers; definitions differ).** No reference gives a P < 2.2 h
fraction with an amplitude cut, or a debiased fraction in its text. So the secondary definition P < 2 h, any amplitude,
is computed here as well: 0.030 at D_p25 ≥ 0.3 km (K0087, K0123; N = 80) and 0.042 over all sizes (3 objects, N = 102;
CP 95% on the count 0.006–0.084).
- Chang et al. 2019, ApJS 241, 6 (Pan-STARRS1): "only seven out of the 876 reliable rotation periods were found to be
  shorter than 2 hours" (§4.2; about 1%, not debiased; §4.3 says eight), and about 0.4% (1/237, inner belt) and 3.1%
  (6/193, mid belt) at 0.3 < D < 2 km.
- Lo et al. 2020, AJ 159, 25 (sub-km main-belt asteroids, mostly 21.5–22.5 mag): 122 reliable periods, 22 below 2 h,
  13 confirmed super-fast rotators (about 11%), not debiased.
- Pravec et al. 2008, Icarus 197, 497 (D = 3–15 km): no fraction stated; the spin-rate distribution is uniform from
  1 to 9.5 rev/day.
- Our fraction at D ≳ 0.3 km is consistent with the Pan-STARRS1 values within its large uncertainty (1 object). The
  sub-km bin has one object and cannot be compared meaningfully with Lo et al.

## 7. Limits

- One object per size bin: the fractions are dominated by counting noise.
- The FAP remedy (B) is post hoc, chosen after the registered check failed; its calibration depends on host
  brightness (§2).
- P ≤ 4 h only: the fraction of slow rotators is not measured, and f_fast relies on ε for the fast periods only.
- Sizes of unmatched objects use a circular-orbit rate relation (±20% in r); albedos are unknown.
- Colours are relative segment levels; the per-filter zero points come from the L2 photometric keywords.
- The R3 cutouts were deleted after R5 (§11): any new photometry needs the 463 GB of `_cal` files again.

## 8. Cross-match with other work (2026-12-12)

The plan and tests were fixed in §11 of the pre-registration before any light curve was examined. Credit and
positions are in `docs/01_relation_to_prior_work.md`.
- **Hugging Face release rpinho1/roman-1083-ecl-moving-objects:** 141 of our 187 tracks match. 17 of our 18 U ≥ 2
  objects are in it; K0181 is not.
- **Light-curve check on its photometry.** That photometry is the same exposures through an independent extraction,
  from the L4 source catalogues.
  - Its per-epoch scatter is about 3× ours (robust rms of null-model residuals: median 0.16 against 0.05, and ours
    includes the light-curve signal), with about 30% fewer epochs. So the check is weak, and a non-confirmation means
    little.
  - **T1** (two harmonics at our period): p < 0.01 for 4 of 17 (K0058, K0109, K0126, K0163) and p < 0.05 for 9.
  - **T2** (free period): the same period for 5 of 17 (K0058, K0086, K0118, K0126, K0163). No object gives a
    significant different period.
  - **K0123:** not confirmed (T1 p = 0.19; at its 0.26 mag amplitude, 50 HF epochs at 0.18 scatter give an
    expected Δχ² of only about 11).
- **Four-peak test** (harmonics 1–4 at 2 P_rot against 2 and 4 only):
  - **K0123:** p = 0.35 on our photometry (Δχ² 0.16) and 0.37 on HF's. Nothing favours the 3.63 h reading, though
    nothing excludes it either.
  - **K0181:** p = 0.60 on ours.
- **Skydex entries on Program 1083** (@Paulhb7, @Alhwyn, Belzedar94, Varun, @hparadiz, @Paureel): none overlaps the 187 tracks.
  The TNO candidates all move at 0.74–1.03″/h, below our slowest track (1.28″/h). The faint asteroid candidates of
  @Alhwyn and @hparadiz lie ≥ 84″ from our tracks.

## 9. Reporting (2026-12-12)

- The user gave the go-ahead to publish on Skydex, push this branch, update the live entry, contact rpinho1 and
  report K0123.
- The MPC takes astrometry, not rotation periods. Light curves go to ALCDEF, and papers to the Minor Planet Bulletin.
  Both need the submitter's own name and contact details, so they are prepared as drafts for the user to send.
- 2026-12-12, user go-ahead given: tell rpinho1 about the two split objects (K0053 = ROMAN-1083E-076 + -095; K0116 =
  -094 + -071, whose first point is 6.8″ off the track), and list HF's two fast movers (-097, -098) in the live entry
  after a pixel check (`tools/hf_fast_pixcheck.py`).

## 10. Correction of 2026-12-14: one bad epoch (K0014, K0074, K0086)

At detector 10, exposure index 50, the forced position of these three objects is about 37 px off their own tracks, so that epoch measured empty sky (`outputs/rotation_results/bad_epochs.csv`; prereg §11, 2026-12-14). With it removed:

| Object | U | P_rot (h), was | P_rot (h), now | Amplitude (mag) | Flags now |
|---|---|---|---|---|---|
| K0074 | 2 | 3.470 ± 0.247 | 3.478 ± 0.010 | 0.15 → 0.13 | 1 alias |
| K0086 | 2 | 3.767 ± 0.346 | 3.750 ± 0.023 | 0.19 → 0.10 | P or P/2, 1 alias |

K0014 stays flat. The K0074 and K0086 rows in §3 are superseded by these. The Hugging Face cross-match rows for K0074 and K0086 (§8; `hf_lightcurve_check.csv`, `crossmatch_report.txt`) use the first-posted periods and were not rerun: with the corrected period (P_best 1.875 ± 0.012 h against HF's 2.975 h) K0086 no longer matches, so T2 gives the same period for 4 of 17, not 5. The independent review of this correction reported the same off-track epoch for two unselected tracks, K0021 and K0170 (38.0 and 35.7 px); they are not among the 105 (best S/N 6.9 and 7.6 against the cut of 10 with the epoch removed), so nothing reported changes, and we did not rerun them. No other object's period, amplitude, label or U changes, and the fast-rotator fractions in §6 are unchanged.
