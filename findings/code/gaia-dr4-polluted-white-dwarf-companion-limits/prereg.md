# Pre-registration: project A, giant planets and brown dwarfs around polluted white dwarfs in Gaia DR4 (2026-12-15)

Written and committed before any search statistic is computed on sample stars. Code frozen in the same commit:
`dr4epoch.py` (validated in a separate setup stage), `search.py`, `build_s40.py`, `tap.py`. Later changes are
logged as numbered amendments with reasons, committed before the results they affect.

## Question
Do metal-polluted white dwarfs (WDs) host more (or fewer) detectable giant planets / brown dwarfs on 0.3-15 AU orbits
than non-polluted WDs? Measure occurrence limits for both groups in a volume-complete sample using DR4 epoch
astrometry. Pollution is thought to need planetary perturbers; massive outer planets are a candidate source.

## Sample
- S40: O'Brien et al. 2024 40 pc sample (online table v3, 1078 WDs), DR3 source_id -> DR4 via
  `gaiadr4.dr3_neighbourhood` (probable_match = true, nearest). Unmatched stars are listed and excluded.
- Groups: **P** (polluted) = spectral type contains "Z"; **N** = all others. Secondary comparison: H-atmosphere
  only (SpT starting "DA": DA vs DAZ*).
- Excluded from the search (listed): fewer than 20 transits after selection.
- WD mass: `corrected_mass`, else `gaia_mass`, else 0.6 Msun. Parallax: DR4.
- Secondary sample S100P (detection only, no comparison): polluted WDs from MWDD/DESI with DR4 parallax > 10 mas
  not in S40. Run only after S40 is complete, with the same code and thresholds.

## Noise model (fixed before the search)
sigma_i^2 = err_i^2 + s(G)^2, with err_i the per-transit error of the NSS-style binned transit
(`dr4epoch.read_transits`). s(G) = median over N-group stars with RUWE < 1.4 and no DR4 NSS solution of the per-star
excess noise that makes the 5-parameter fit chi2/nu = 1, in 1-mag bins of G (bins with < 10 stars merged with
neighbours). Computed by `noise_model.py` (committed here; it uses only the 5-parameter fit, not any companion
statistic). Epoch data fetched by `fetch_epochs.py`. The search driver (`run_search.py`, which only applies
`search.analyse` to every star and pools results) is committed as amendment 1 before it runs.

## Search (search.py)
- At most one outlying transit (|z| > 5 vs the 5-parameter fit) removed per star.
- Statistics: dchi2_curv = chi2(5) - chi2(5 + acceleration + jerk); dchi2_orb = chi2(5) - min over grid (P 30-3000 d,
  500 log steps; e in {0, 0.35, 0.7}; 6 periastron phases; linear Thiele-Innes and astrometry profiled) of chi2(12).
- Rescaled versions (_rs): sigma inflated so the alternative model has chi2/nu = 1 when it is > 1.
- Per star: 200 null simulations (Gaussian, the noise model, the star's own sampling) and 300 injections into the
  real data: M_p log-U(0.5, 80) M_J, a log-U(0.3, 15) AU, e U(0, 0.6), isotropic orientation, dark companion
  (photocentre = WD), P from Kepler's law with the WD mass. Seed = source_id mod 2^32.

## Detection rule
- alpha per star per statistic = 0.025 / N_searched (expected false positives over the sample <= 0.05).
- T_curv = chi2 survival-function inverse at alpha with 4 dof (analytic; checked against the simulations).
- T_orb: pooled null simulations of all searched stars; exponential fit to the tail above the pooled 99th percentile,
  extrapolated to alpha.
- Detection = (dchi2_orb > T_orb AND dchi2_orb_rs > T_orb) OR (dchi2_curv > T_curv AND dchi2_curv_rs > T_curv).
- Calibration check K0 (before reading any detections): for N-group stars, real-data per-star p-values against their
  own nulls must be consistent with uniform (KS p > 0.01) and the count of real exceedances of the pooled 99th
  percentile must be within the 99.9% Poisson range. If K0 fails, only the _rs statistics are used (both terms of
  each rule replaced by _rs) and this is stated as a deviation.

## Vetting of detections (all reported, whatever the outcome)
- K1 known: O'Brien SpT/comp/comment (e.g. "+dM", double degenerate), DR4 NSS tables, prior Skydex/Zenodo/arXiv
  claims (docs/prior_claims.md), wobble-sieve candidate table.
- K2 robustness: (a) dropping any one of 8 equal-count time blocks keeps the statistic above 0.5 x threshold;
  (b) for orbits with P < 1000 d, fitted a0 in first and second halves agree within 3 sigma.
- K3 scan-angle systematics: a model sum_{n=1,2}(u_n cos n psi + v_n sin n psi) must not reach > 50% of the
  candidate's dchi2.
- K4 photometry: colour/absolute magnitude consistent with a single WD (O'Brien flags, BP-RP vs M_G position).
- K5 DR4 NSS: if a DR4 solution exists, compare period/acceleration.
Candidates passing K1-K5 are "candidate substellar companion" if the implied mass (for a dark companion, minimum over
inclination for curvature-only) is < 80 M_J at the 1-sigma upper end; otherwise "stellar or WD companion candidate".
No candidate is called confirmed.

## Limits and comparison
- Completeness c_i(cell) = fraction of injections in the cell passing the detection rule, per star.
  Cells: a in [0.3, 1), [1, 3), [3, 10) AU x M_p in [1, 4), [4, 13), [13, 80) M_J.
- Group occurrence: k detections in the cell (candidates with orbit/mass consistent with the cell after vetting);
  95% upper limit = Poisson upper limit for k / sum_i c_i (if k = 0: 3.0 / sum c_i). Point estimates with
  Poisson 68% intervals when k > 0.
- Primary comparison: P vs N occurrence in each cell (rates and limits side by side); for any cell with detections in
  either group, a two-sided Poisson rate-ratio test (conditional binomial) on k_P, k_N with exposures sum c.
  Secondary: DA vs DAZ*.

## Claim wording per outcome
- No vetted detections in P: "In the 40 pc sample, Gaia DR4 epoch astrometry detects no giant planet or brown dwarf
  around N_P polluted white dwarfs; 95% upper limits on occurrence are ... (P) and ... (N)." Claim type: null result /
  limits.
- Vetted substellar candidate(s): "candidate" only, with the vetting table; occurrence comparison as above.
- If K0 fails and _rs statistics are used: say so in the claim's caveats.
- van Maanen 2 (DZ, in S40; DR4 jerk-only exoplanet-candidate row left unassessed in Skydex #1217) is analysed like any
  other star and reported individually whatever the result.

## Not in scope / known limits
Joint RV fits; luminous companions (photocentre dilution) beyond the K4 flag; periods > 15 AU-equivalent; WDs outside
40 pc for the comparison. Prior partial overlap: AstroTaj91/gaia-wobble-sieve (blind 50 pc sweep, no pollution
split), Skydex wd-1917-386, #1217; credited in the entry.

## Amendments
1. (9b7ae77) search driver run_search.py.
2. (cf16145) build_s40.py: fixed 64-bit source_id corruption from a left join; sample rebuilt before any search.
3. (5b281f1) analyse_results.py and vet.py committed before the search.
4. K3 uses scan-angle harmonics n = 2, 3: the pre-registered n = 1 terms are identical to the position-offset columns of the 5-parameter model (singular design). Found in a code test on non-S40 stars, before the search.

5. K6 perspective acceleration (added before any search statistic, after reading the DR4 van Maanen 2 catalogue row): for curvature detections, compute the perspective acceleration 2 * mu * plx * v_r / 4.74047 (mu in mas/yr, plx in arcsec, v_r km/s) for |v_r| <= 100 km/s; if it can explain >= 50% of the fitted acceleration, flag the detection as possibly perspective. Our model has no perspective term; DR4 used an RV for this star (rv_used = 3).

6. Typo in amendment 5: the perspective acceleration is 2 * mu * v_r * plx_rad / 4.74047 with plx in radians (plx_arcsec / 206265), i.e. 2 * mu * (v_r/d). For van Maanen 2 (mu 2977 mas/yr, plx 0.2317 arcsec, v_r 54 km/s) this is 0.076 mas/yr^2. Rule unchanged.

7. (after the S40 search and first vetting pass) vet_manual.py: K6 is applied to every curvature detection, as the pre-registration says, not only to curvature-only ones (a code bug, found for WDJ133631.85+034045.94); K6 uses the acceleration component along the proper motion. New K1b: a known wide companion in O'Brien+2024 Table A6 whose Newtonian acceleration at the projected separation (companion 0.6 Msun if WD, else 0.3 Msun) is >= 50% of the fitted acceleration explains a curvature detection. K1b was added after seeing WDJ093659.79-372130.80 (which had already failed K2a), so it is post hoc; it changes no survivor count by itself.

8. (post hoc, after an internal review of the first vetting pass) Vetting losses in completeness: inj_vet.py replays
   the injections of a seeded random subsample of 60 S40 stars, applies K2a and K3 exactly as vet.py does to those
   passing the detection rule, and the per-cell pass fraction multiplies the exposures (K2b and manual rules not
   applied to injections).
9. (post hoc, same review) vet_manual.py: (a) the ">= 3 transits with |z| > 10" contamination rule is removed: it
   fires on any strong real orbit; K4 now uses only the O'Brien comment ("contaminated", "blend") and
   ipd_frac_multi_peak > 10; Sirius B is K1 (known MS primary). (b) DR4 NSS stars go through K2/K3 like the others,
   and K5 compares the DR4 period/a0 with ours. (c) For cell counts, a detection whose O'Brien comment marks a
   double degenerate (luminous WD companion; the dark-companion mass is then not valid) is excluded from substellar
   cells, and N limits are given both with and without such exclusions (counting each in the cell of its
   dark-companion fit). (d) The pre-registered rate-ratio test is run for every cell with a count.
10. S100P (secondary, detection only; logged before its search runs): same search code; threshold from S100P's own
    pooled nulls at alpha = 0.025 / N_S100P (T_curv from chi2_4); S100P has no N group, so K0 cannot be run and the
    S40 outcome (K0 failed) is carried over: rescaled-only rule. Detections vetted with vet.py and vet_manual.py
    (amendment-9 rules); no occurrence rates.
11. (post hoc, red team round 1) limits.py: per-cell completeness of the 30 detected stars is removed from the
    exposures unless that star is itself counted in the cell's variant; k = 0 upper limit exactly 3.0.
    persp_test.py: perspective term extended with the parallax change (d plx/dt = -plx v_r/d) and evaluated at the
    DR4 all_source_rvs radial_velocity_single (fetched after round 1).
