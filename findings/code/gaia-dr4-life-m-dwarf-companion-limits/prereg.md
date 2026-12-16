# C pre-registration: DR4 companion detection-limit maps for LIFE M-dwarf targets (2026-12-15)

Design approved by the owner 2026-12-15 (DESIGN.md). Written before any target or control epoch file is downloaded.

## Question and product
For each LIFE M-dwarf target within 20 pc: the companion mass DR4 epoch astrometry would detect at 90% (and 50%)
completeness as a function of period (30-3000 d), plus any detections. Main product: the per-star limits table.

## Sample (frozen by build_sample.py)
- Targets: life_td.star_basic (GAVO TAP), class_temp = 'M', dist_st_value <= 20 pc, mag_g_value 6-16, with a
  'Gaia DR3 <id>' identifier (1,558 of 1,573). DR3 -> DR4 via same source_id, else gaiadr4.dr3_neighbourhood
  probable match. Strata reported separately: d <= 10 pc (Gaia team's nearest_stars_dynamics overlap) vs 10-20 pc;
  LIFE binary_flag True/False.
- Host mass: LIFE mass_st_value; if missing, 0.3 Msun (flagged). Parallax: DR4 gaia_source.
- Exclusions (logged per star): no DR4 match; no epoch astrometry; < 20 transits after the reader (A's NSS-style
  read_transits, unchanged); also stars sharing a DR4 source within 2 arcsec with G difference < 3 (blend risk) are
  flagged, not removed.
- Controls: M dwarfs (bp_rp > 1.8) with DR4 parallax 30-45 mas, parallax_over_error > 20, G 6-16, RUWE < 1.4, no DR4
  NSS row, not in the target list; 400 drawn (fixed seed) to match the targets' G distribution in 1-mag bins. Known
  bias: RUWE/NSS cuts make controls cleaner than targets; controls estimate the non-Gaussian false-alarm rate only.

## Statistics (frozen dr4epoch.py and search.py from A, byte-identical; new driver search_c.py)
- Per transit sigma = the DR4 formal error only (no population jitter). Per-star noise is handled by the rescaled
  statistics of search.py: S_orb = dchi2_orb_rs (sigma inflated so the best Keplerian has chi2/nu = 1 when > 1) and
  S_curv = dchi2_curv_rs. Both are invariant to an overall error scale, so each star is judged against its own scatter
  (lesson of B, red team r1).
- Their Gaussian null distributions depend on the number of transits n. Nulls: Gaussian noise with the formal errors
  around the star's 5-parameter fit, 100 per star (targets and controls); pooled in n bins (20-29, 30-39, 40-59,
  60-89, >= 90); thresholds T_orb(n), T_curv(n) at alpha = 0.025/N_searched each, from an exponential fit to the
  pooled tail above its 99th percentile (A's method).
- Epoch/colour systematics test (before targets are read): for controls, ratio of the 5-parameter residual RMS
  (normalised by formal error) after vs before 2018.5, per G bin. If the median ratio in any G bin exceeds 1.3 and its
  bootstrap 95% interval excludes 1, sigma is scaled per era per star (two factors from the 5-parameter fit) before the
  statistics, for targets, controls, nulls and injections alike. The outcome is recorded either way.
- Control check K0: at T(n), control exceedances (either statistic) must not exceed the Poisson 99.9% upper bound of the
  expected count. If K0 fails, no target is called a detection, and the limits are computed at a raised threshold
  T' = max(T, highest control value of that statistic in the n bin), stated as such.

## Detection limits (product 1)
- Injections on each star's real epochs and errors (same rule, same statistics, the star's own rescaling applied to
  each injected data set): 12 periods log-spaced 30-3000 d x 10 masses log-spaced 0.3-80 M_J x 16 draws (isotropic
  orientation, e uniform 0-0.5, random phase). Dark companion: photocentre = host (flux ratio ignored; caveat stated
  above ~0.1 Msun hosts' brown-dwarf limit).
- Detected if S_orb >= T_orb(n) or S_curv >= T_curv(n). M90(P), M50(P): lowest mass with completeness >= 0.9 / 0.5,
  interpolated in log mass; "> 80 M_J" if not reached. Separation a(P) from host mass.

## Positive controls (stage 1; stage 2 = all other targets, run only after stage 1 is reported to the owner)
Stage 1 runs the controls, the PC1 stars and the PC2 stars. Stage 2 runs the remaining targets.
- PC1: targets with a DR4 Orbital/OrbitalAlternative/AstroSpectroSB1 solution with 30 < P < 3000 d and significance
  > 20: >= 80% detected by our rule, and >= 80% of those with best period within 10% (or a 2:1 / 1:2 alias, counted
  separately). Evaluated with the NSS rows only; failing PC1 stops the project for the owner's review.
- PC2: stars <= 10 pc with nearest_stars_dynamics model_type 'acc' and acceleration SNR > 5: our curvature-fit
  acceleration agrees within 3 combined sigma for >= 80%.

## Detections and vetting (by-product)
Detections are listed with DR4 NSS status and a literature/prior-claim check; A's vetting (8-block jackknife, n = 2, 3
scan-angle harmonics, split-half Thiele-Innes agreement for P < 1000 d, perspective acceleration). Any star not
already known as a companion host goes to the owner before any claim.

## Claim wording
"DR4 epoch astrometry would have detected, with 90% completeness, a dark companion above M90(P) around this star
(isotropic orientation, e <= 0.5; DR4 formal errors rescaled to the star's own scatter)." Non-detections are limits,
never "no companion". If K0 fails, the limits are stated at the raised threshold.

## Stops for the owner
After PC1/PC2 and K0 (before target results are read); at results (before any entry).

## Amendments
1. (2026-12-15, before any control epoch or statistic) Control pool: the DR4 gaia_source parallax-range query
   fails (sync 408 at 0.5-mas slices; async job error after 78 s). Pool instead: LIFE target-database M dwarfs at
   20-30 pc (life_td, class_temp 'M', Gaia DR3 id), DR4 source via same id or dr3_neighbourhood probable match, then the
   same cuts (DR4 parallax_over_error > 20, bp_rp > 1.8, G 6-16, RUWE < 1.4, no NSS row, not a target) and the same
   G-matched draw of 400 (seed 20261215). Same population (nearby field M dwarfs), slightly more distant.
   Outcome: pool 1,721; 364 controls drawn (36 short of 400 where G bins of the pool are thin); 44 NSS rows dropped.

## Outcome: epoch/colour systematics test (run on 363 controls before any target statistic)
Triggered. Median RMS ratio (after/before 2018.5) per G bin: 9-10 1.23; 10-11 1.55; 11-12 1.87; 12-13 1.98; 13-14 1.78;
14-15 1.45; 15-16 1.23 (bootstrap 95% intervals all exclude 1; >1.3 in G 10-15). Per-era sigma scaling is applied as
pre-registered (out/era_test.csv, data/era_scaling.json).

## Amendment 2 (2026-12-16, after stage 1 was reported, before any stage-2 statistic)
Stage 1 passed (K0 0 of 364 controls; PC1 47/48 detected, 45/47 P within 10%; PC2 63/68). Fixed now, before stage 2:
- Final thresholds T_orb(n), T_curv(n) are refit from the pooled nulls of controls and ALL targets (stage 1 + 2),
  as the method already says; K0, PC1 and PC2 are re-evaluated at the final thresholds and reported (stage-1 values
  were provisional). If any of them then fails, the original rules apply (K0: raised T'; PC1: stop).
- An n bin with < 500 pooled null samples gets no threshold: its stars are reported as "not searched", with no limits
  and no detections (stage 1: n 20-29 had too few; 14 targets fall in it).
- Stars with < 20 transits (3 targets) are listed as not searched.
- Limits use the star's injections at the final thresholds; host mass as in the sample (LIFE, default 0.3 Msun).
- Deviation (found when stage-2 results were loaded, before any target statistic was read): one target
  (DR4 4268226078065241600) has 20 transits but 19 after the frozen one-outlier rejection, below every n bin. It is
  listed as not searched; N_searched (alpha) still counts it (slightly conservative).

## Amendment 3 (2026-12-16, POST HOC: after stage-2 results were computed and the detection count seen; chosen by the owner)
Found (docs/scaling_issue.md): the per-star era factors from the real data's 5-parameter residuals absorb a real
signal (S <= n for 99% of stars) while nulls and injections reuse them, so real data and injections were not
judged alike (limits optimistic; n < ~41 undetectable by the orbit statistic). Replaced by a signal-independent
factor; everything is rerun (controls, stage 1, stage 2; new output tags *_b; old outputs kept for comparison):
- Late-era (epoch >= 2018.5) sigma *= R(G), early-era sigma unchanged, for real data, nulls and injections alike.
  R(G) = max(1, median RMS ratio of the controls' 1-mag G bin) from the era test already run (out/era_test.csv;
  9-10 1.229, 10-11 1.546, 11-12 1.874, 12-13 1.979, 13-14 1.784, 14-15 1.450, 15-16 1.225); G < 9 uses the 9-10 bin.
  The star's overall scale is still absorbed by the rescaled statistics (chi2/nu of the best model = 1).
- Parallax for injections: DR4 gaia_source parallax; if missing (61 targets whose DR4 solution is in the NSS
  acceleration table), 1000 / LIFE distance. (Bug: their injections were all NaN, limits read as unconstrained.)
- Same nulls, injection grid, seeds, thresholds method, n bins, alpha, K0/PC1/PC2 rules. K0, PC1 and PC2 are
  re-evaluated on the *_b outputs before any stage-2 statistic is read; a failure stops the project for the owner.
- Reported as a post-hoc change; the stage-2 run with the old factors (bba513a) is kept and its detection count stated.

## Amendment 4 (2026-12-16, POST HOC: after the amendment-3 PC2 failure; chosen by the owner)
PC2 failed on the *_b run (49 of 68). Our curvature fit (the model the S_curv statistic uses) has acceleration and
jerk terms; the pre-registered reference rows were nearest_stars_dynamics model_type 'acc' (acceleration only), a
different model. The amendment-3 errors are no longer inflated (median 3x smaller), which exposed the mismatch.
PC2 now compares like with like: the same 68 stars (selected as before by the 'acc' row, SNR > 5), our acc+jerk
acceleration against the 'jrk' row of the same star (with and without its perspective term), within 3 combined sigma,
>= 80%. Our model and every other rule are unchanged. Diagnostic before this choice: 60 of 68 agree (diag/pc2_models.py);
the failing pre-registered comparison (49 of 68) is reported alongside.

## Amendment 5 (2026-12-16, before any stage-2 *_b statistic was read): vetting driver
vet_C.py implements the pre-registered vetting for the *_b detections (rules in its docstring): K2a 8-block
jackknife (min >= 0.5 T), K2b split-half Thiele-Innes for orbit detections with P < 1000 d (p > 0.0027), K3 scan-angle
harmonics n = 2, 3 (<= 0.5 of the candidate's chi2 drop), K6 perspective acceleration removed with the DR4 radial
velocity (detection must persist; no RV = untestable), K5 DR4 NSS status; polished orbit fit and dark-companion mass.
A detection is "vetted" if K2a, K3, K6 (pass or untestable) and, where applicable, K2b pass. Candidates without a DR4
NSS solution then get a literature/prior-claim check; any not already known as a companion host goes to the owner.

## Deviation 2 (2026-12-16, the owner's choice, after vetting results were read): literature-check scope
Amendment 5 sends every vetted non-NSS candidate to a literature/prior-claim check (105 under K2b as written; 122 with
the scaled-K2b diagnostic, not adopted). Narrowed: full check (DR3 NSS / DR3 RUWE, arXiv API by name and coordinates,
SIMBAD identifiers where reachable) for the 'clean' and 'unconstrained_fit' classes of out/candidates_b.csv under either
K2b variant (17 stars); quick check (is the star already a known binary or companion host?) for the
'flagged_binary_or_blend', 'both_components' and 'in_NSD' classes. K2b choice still open.

## Amendment 6 (2026-12-16, POST HOC, the owner's choice, after vetting and prior-claim results were read): scaled K2b
As written, K2b compares the split-half Thiele-Innes constants with their formal covariances; it failed 38 of 65 stars
with a DR4 NSS orbital solution. Now each half's covariance is multiplied by max(1, chi2_half / (n_half - 9)) before
the test (p > 0.0027 unchanged). Diagnostic before this choice (diag/k2b_scaled.py, pipeline-identical fits): 60 of
65 NSS-orbit stars pass. vet_C.py reports both p values; the amendment-5 vetting table is kept as
out/vetting_b_amend5.csv and results under the written rule are reported alongside.

## Deviation 3 (2026-12-16, found by the final review after all results were read): 10 pc stratum
build_sample.py set within10 = dist_pc_dr4 <= 10, which is False for the 61 targets without a DR4 parallax, so 20 of
them within 10 pc by LIFE distance (the distance used for their limits) fell in 10-20 pc. The stratum now uses the
same distance as the limits: DR4 parallax distance, else LIFE distance (215 targets, 213 searched, 139 without a
detection; was 195 / 193 / 137). No statistic, threshold or limit changes; data/targets.csv keeps the original column.
