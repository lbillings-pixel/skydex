# Per-era scaling absorbs real signals (found 2026-12-16, after stage-2 results; nothing published)

- era_sigma scales each era's sigma by its 5-parameter residual RMS of the REAL data (floor 1), as pre-registered
  ("two factors from the 5-parameter fit"). A real signal raises that RMS, so the scaled c5 <= n and S_orb, S_curv <= n.
  Measured: S_orb/n <= 1 for 99% of 1,907 stars (exceptions: eras with < 5 points, left unscaled).
- Nulls and injections reuse the real data's sigma (factors not re-derived per data set), so their statistics are not
  capped. Detection rule on real data and on injections therefore differ: limits are optimistic.
- Consequences: stars with n below about T_orb (~41) cannot be detected by the orbit statistic at any amplitude
  (e.g. PC1 miss BD-02 3000, n = 40, T_orb 40.8); mid-n detections need much larger signals than the injections imply.
- Size (diag/cap_check.py, 30 non-detections, uniform-factor approximation g^2 = max(1, c5_j/n) per injected set):
  M90 at ~1,000 d: n <= 41 finite -> unconstrained; n 44-53 ~3x worse; n 55-90 ~1.5-2x; n >= 90 little change.
- Also found: 61 stars have all-NaN injection statistics (1,920 columns each; their limits read as unconstrained);
  cause not yet investigated.
- K0 0/364 bounds false alarms to about 1% per star (up to ~15 among 1,542), not zero.
Status: detection list and limits PROVISIONAL; options to the owner (any fix is post hoc and will be labelled so).
