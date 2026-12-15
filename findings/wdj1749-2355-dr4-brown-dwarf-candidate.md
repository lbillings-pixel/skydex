---
id: wdj1749-2355-dr4-brown-dwarf-candidate
name: "WDJ174935.61-235500.63: weak Gaia DR4 brown dwarf candidate around a polluted white dwarf"
short_description: "Unverified, weak: a 13 d astrometric companion of about 29 Jupiter masses (if circular) around a polluted white dwarf"
claim: "Unverified, weak candidate: the Gaia DR4 13.07 d orbit of the polluted white dwarf WDJ174935.61-235500.63
  survives pre-registered epoch-level vetting, with an empirical false-alarm probability of about 0.008. For a circular
  orbit and a dark companion the mass is about 29 Jupiter masses, a brown dwarf; the eccentricity is unconstrained, and
  for e of 0.9 or more the mass exceeds 80 Jupiter masses. A 17.27 d solution competes. Radial velocities are needed."
claim_type: archival candidate
status: candidate
kind: dark-companion-candidate
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-15'
viewer: sky-cutout
coords:
  ra_deg: 267.39888000
  dec_deg: -23.91746499
  epoch_mjd: 57936.375
identifiers:
- WDJ174935.61-235500.63
- UCAC4 331-122279
- Gaia DR4 4068499305485306240
summary_rows:
- label: status
  value: Weak candidate, unverified
  dim: 'AI-assisted archival analysis; empirical false-alarm probability about 0.008; no spectroscopy'
- label: period
  value: 13.07 d (17.27 d competes)
  dim: 'Circular fits: dchi2 31.3 vs 26.1; with eccentricity free within 1 (33.7 vs 33.7 at e = 0.75)'
- label: companion mass if dark
  value: about 29 M_J if circular
  dim: '23-36 M_J (1 sigma); 29-55 M_J for e up to 0.75; over 80 M_J (a star) for e of 0.9 or more'
- label: radial-velocity amplitude expected
  value: 3.6 km/s × sin i if circular
  dim: '9 km/s at e = 0.75, 21 km/s at e = 0.9; white dwarf mass 0.57 M_sun'
reproduce:
  command: python3 findings/code/wdj1749-2355-dr4-brown-dwarf-candidate/verify.py findings/code/wdj1749-2355-dr4-brown-dwarf-candidate findings/wdj1749-2355-dr4-brown-dwarf-candidate.md
  files:
  - path: findings/code/wdj1749-2355-dr4-brown-dwarf-candidate/verify.py
    label: Checks the stated numbers against the bundled outputs
  - path: findings/code/wdj1749-2355-dr4-brown-dwarf-candidate/vet_short.csv
    label: Pre-registered tests for all five short-period DR4 orbits around polluted 40 pc white dwarfs
  - path: findings/code/wdj1749-2355-dr4-brown-dwarf-candidate/posthoc2_1749.json
    label: Post hoc eccentricity profile, empirical false-alarm probabilities and window geometry
  - path: findings/code/wdj1749-2355-dr4-brown-dwarf-candidate/prereg.md
    label: Pre-registration, committed before the tests ran
  data_inputs: Gaia DR4 EPOCH_ASTROMETRY and EPOCH_FLAGS_NSS for source 4068499305485306240 (DataLink), its
    nss_two_body_orbit row, and gaia_source within 5 arcsec; the O'Brien et al. 2024 40 pc table (white dwarf mass);
    the per-magnitude noise floor of the parent entry (bundled as noise_model.csv).
credit:
  observed_by: ESA Gaia Mission (DR4)
  measured_by: AI-assisted archival analysis (Claude)
  found_by: '@lbillings-pixel with Claude (Anthropic)'
data:
  survey: Gaia DR4
  release: Gaia DR4 epoch astrometry, nss_two_body_orbit and gaia_source
  usage_rules: Public archive data (ESA Gaia Archive)
known_check:
  date: '2026-12-15'
  sources:
  - SIMBAD references (40 pc spectroscopic surveys, accretion and pollution catalogues)
  - slopdealer/space-dealer-dr4-wd-dark-companions (Zenodo 24930422) and AstroTaj91/gaia-wobble-sieve
  - Skydex findings and pull requests, arXiv, Zenodo, GitHub
  result: No publication on a companion, radial velocities, eclipses or infrared excess. The star is listed without
    vetting in the two DR4 white dwarf census tables named above.
reported_to: not yet
images:
  fov_arcsec: 30
  survey: auto
---

## Evidence

**Origin.** The 40 pc polluted white dwarf survey (Skydex gaia-dr4-polluted-white-dwarf-companion-limits) did not
search periods below 30 d. Five polluted white dwarfs there have DR4 orbits of 1-13 d. Eight tests were written and
committed before running: reproduction of the DR4 fit, significance at the DR4 period, a time-block jackknife,
scan-angle terms, split halves, a 1-30 d period search, perspective, and blends.

**Results for all five.** The known double white dwarf PG 1632+177 passes every test and its DR4 period is clearly
the best, as a control. Three fail the period search: their DR4 period is not the best peak, or the best peak is not
significant. WDJ174935.61-235500.63 (DAZ, 26.6 pc, G = 15.4) passes R1-R7; the neighbours listed by R8 are cleared
post hoc (Blends, below):

- The DR4 orbit (P = 13.07 d, circular, a0 = 0.17 mas) reproduces exactly from the epochs. Our fit at that period
  gives a0 = 0.16 ± 0.03 mas (dchi2 = 31.2 over the single-star model).
- The signal stays when any eighth of the time series is dropped (at least 71% of dchi2), a scan-angle model gains
  only 38% as much, and the two halves of the data agree (p = 0.34).
- Among 1175 peaks from 1 to 30 d (eccentricities 0, 0.3, 0.6), the best is at 13.08 d with a pre-registered
  analytic false-alarm probability of 0.0015. A 17.27 d peak is almost as good (dchi2 32.3 vs 32.8).

**Post hoc checks (after the pre-registered tests).** Simulated noise on the star's own 70 transits gives a
false-alarm probability of 0.007-0.008 for the same search (Monte Carlo uncertainty about ± 0.003), about five times
the analytic value: consistent with the registered 0.01 cut but not clearly below it. Four orbits were put through
the period search, so the chance that at least one passes by noise is about 0.03. With circular orbits only, 13.07 d
is clearly best (dchi2 31.3; 17.27 d 26.1). With eccentricity free the two agree within about 1 in chi2 (33.7 vs
33.7 at e = 0.75), and 17.27 d is slightly preferred above e = 0.8. The sampling window has no peak at their 54 d
beat, so 17.27 d is a competing solution, not a known alias.

**Mass.** For a dark companion around a 0.57 M_sun white dwarf (Gaia photometric fit in O'Brien et al. 2024:
log g 7.96, T_eff 7255 K, normal for a single white dwarf and against a near-equal double white dwarf, the known false
positive of this class), a circular orbit gives 29 ± 6 M_J. At 13.07 d the
fit improves by only 2-3 in chi2 from e = 0 to 0.95, so eccentricity is not constrained, and the mass rises with it:
29-55 M_J up to e = 0.75 (either period), and over 80 M_J, a low-mass star, for e of 0.9 or more. A luminous companion would need a larger mass still.

**Blends.** The star lies towards the Galactic bulge (l = 4.8°, b = +1.8°). Four sources of G = 20.1-20.7 lie within
5 arcsec. The two at 4.5 and 4.9 arcsec are within 5 magnitudes of the target, the pre-registered blend cut. Post hoc,
none of the four falls inside the 18 × 12 pixel measurement window (about 1.2 arcsec to the corner) on any of the 70
transits. Dropping the third of transits where the nearest (G = 20.7 at 1.56 arcsec) is closest along the scan
leaves dchi2 = 29.6. RUWE is 1.00 and no transit shows multiple image peaks.

**Why it may not be real.** DR4 rates this OrbitalAlternative solution at significance 5.8. The empirical
false-alarm probability is about 0.008 for this star (roughly 2.5 sigma) and about 0.03 across the four orbits tested
(about 2 sigma), and DR4 selected the star from the same data. Short-period OrbitalAlternative solutions are
over-represented (slopdealer census, Zenodo 24930422: 127 of 450 below 30 d). Peaks at 1.05 d (dchi2 30.4) and 1.25 d (29.5) are close behind.

**Test.** For a circular orbit the white dwarf's radial-velocity amplitude is 3.6 km/s × sin i, about 3.4 km/s at
DR4's inclination of 106°; an eccentric orbit
would give more (9 km/s at e = 0.75). The sharp metal lines of this DAZ make that measurable with a high-resolution
spectrograph, which would also settle the period and the eccentricity.
