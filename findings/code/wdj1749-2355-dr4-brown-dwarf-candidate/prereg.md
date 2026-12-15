# Pre-registration: vetting the DR4 short-period orbits around polluted 40 pc white dwarfs (2026-12-15)

Written and committed before any of the tests below are run. Follows from caveat "periods below 30 d not searched"
in the published entry gaia-dr4-polluted-white-dwarf-companion-limits (Skydex #1728).

## Targets (fixed list; from out/s40_k5_missed.csv, polluted, DR4 nss_two_body_orbit P < 30 d)
WDJ174935.61-235500.63 (DAZ, 13.07 d), WDJ091602.69+101110.69 (DQZ, 1.32 d), WDJ163441.85+173634.09 (DAZ, 2.07 d,
catalogued double degenerate), WDJ221948.31-652917.49 (DZ, 2.23 d), WDJ234315.00-165941.02 (DZ, 2.33 d).
Known before registration: our fixed-period dchi2 and a0 (s40_k5_missed.csv) and the DR4 rows. Nothing else.

## Tests (per star; DR4 P, e, t_periastron fixed unless stated)
- R1 reproduction: impose the full DR4 solution (5 parameters refit) with the official NSS mask and DR4 jitter;
  consistent if chi2_imposed <= chi2_free + 9.49 (chi2_4, 95%).
- R2 significance at the DR4 period, our pipeline (per-transit binning, own noise floor s(G)): dchi2 of the 4
  Thiele-Innes terms over the 5-parameter fit; p from chi2_4 (optimistic: the period was chosen from these data).
- R3 jackknife: 8 equal-count time blocks left out in turn; pass if min dchi2 >= 0.5 x full dchi2.
- R4 scan-angle: dchi2 of n = 2, 3 scan-angle harmonics <= 0.5 x orbit dchi2.
- R5 split halves: Thiele-Innes vectors of the two time halves agree, p > 0.0027.
- R6 period search 1-30 d, our pipeline, d ln P = 0.0004, e in {0, 0.3, 0.6, e_DR4} x 8 periastron phases: rank of
  the DR4 period among local minima; FAP = 1 - (1 - p_chi2_4(best dchi2))^N_peaks (conservative). Pass if the DR4
  period is the best peak and FAP < 0.01.
- R7 perspective: rv_used and rv_used_in_astrometry from the DR4 row; if rv_used has bit 1 set, repeat R1 with the
  full perspective term at that velocity and flag.
- R8 blend (descriptive): RUWE, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, Gaia DR4 sources within 5 arcsec
  with G < G_star + 5.
- Mass: dark-companion mass from our a0 at the DR4 period (as vet.py); a luminous companion would raise it.

## Classification
- Survives: R1-R6 pass, no R7 flag, no R8 blend evidence. Reported as a candidate, with its mass range.
- Otherwise: report which test failed. The catalogued double degenerate is classed as such whatever the tests say.
- An IR or spectroscopic check is follow-up, not part of this registration.
