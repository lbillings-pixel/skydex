---
id: van-maanen-2-dr4-orbit-perspective-artefact
name: The Gaia DR4 planet-candidate solution for van Maanen 2 compensates for a rejected radial velocity
short_description: DR4's van Maanen 2 acceleration and 6.24 d orbit absorb a perspective correction for an invalid 902 km/s
claim: Gaia DR4's exoplanet-candidate solution for van Maanen 2 (Gaia-ASOI-07932) includes a perspective correction,
  and the public epoch astrometry fixes its velocity at +902 km/s, the value that DR4's spectrometer pipeline flags as
  invalid. The solution's 1.33 mas/yr² acceleration cancels the position part of that correction, and its 0.27 mas,
  6.24 d orbit absorbs most of the parallax-change part. Without the correction, an orbit at that period fits at
  0.10 ± 0.03 mas, a third of DR4's value; the correction turns a weak feature near 6.2 d into the published orbit.
claim_type: model comparison
status: candidate
kind: white-dwarf-orbit-model-test
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-15'
viewer: sky-cutout
coords:
  ra_deg: 12.29725567
  dec_deg: 5.37542639
  epoch_mjd: 57936.375
identifiers:
- van Maanen 2
- WD 0046+051
- Gaia DR4 2552928187080872832
- Gaia-ASOI-07932
summary_rows:
- label: Velocity in DR4 all_source_rvs
  value: +902.5 ± 3.9 km/s, flagged invalid
  dim: 'Per-transit velocities span -927 to +963 km/s'
- label: DR4 acceleration vs perspective at that velocity
  value: 1.33 vs 1.27 mas/yr²
  dim: '3° from the proper-motion direction'
- label: DR4-size orbit (0.27 mas) needed only with the correction
  value: chi2 212 → 80 when the orbit is added
  dim: 'Free orbit recovers DR4 a0 = 0.27 mas; without the correction a0 = 0.10 ± 0.03 mas'
reproduce:
  command: python3 findings/code/van-maanen-2-dr4-orbit-perspective-artefact/verify.py findings/code/van-maanen-2-dr4-orbit-perspective-artefact findings/van-maanen-2-dr4-orbit-perspective-artefact.md
  files:
  - path: findings/code/van-maanen-2-dr4-orbit-perspective-artefact/verify.py
    label: Checks the stated numbers against the bundled outputs
  - path: findings/code/van-maanen-2-dr4-orbit-perspective-artefact/vm2_orbit_test.json
    label: Epoch-fit chi2 for models with and without the correction
  - path: findings/code/van-maanen-2-dr4-orbit-perspective-artefact/persp_test.csv
    label: Perspective fits with each DR4 solution imposed (van Maanen 2, EGGR 199, seven other rv_used = 3 solutions)
  - path: findings/code/van-maanen-2-dr4-orbit-perspective-artefact/vm2_check_output.txt
    label: Fits at the DR4 period; its a0 0.038 mas is without acceleration terms (the entry's 0.10 mas includes them)
  data_inputs: Gaia DR4 EPOCH_ASTROMETRY and EPOCH_FLAGS_NSS for source 2552928187080872832 (DataLink), its
    nss_multiple_orbits row and its all_source_rvs row.
credit:
  observed_by: ESA Gaia Mission (DR4)
  measured_by: AI-assisted archival analysis (Claude)
  found_by: '@lbillings-pixel with Claude (Anthropic)'
data:
  survey: Gaia DR4
  release: Gaia DR4 epoch astrometry, nss_multiple_orbits and all_source_rvs
  usage_rules: Public archive data (ESA Gaia Archive)
known_check:
  date: '2026-12-15'
  sources:
  - Gaia Collaboration, Sozzetti et al. 2026, DR4 exoplanet candidate catalogue (Sect. 10.4, Table 2)
  - Skydex findings and PRs (eggr-199-orbit-interpretation, gaia-dr4-false-brown-dwarfs-around-white-dwarfs)
  - AS-047 and AS-012 (slopdealer.com); Planet Hunt Wave 3 (rpinho/planet-hunt)
  - CadeSummers/Hybrasil pull request 44 (older Hipparcos-Gaia claim for van Maanen 2)
  - arXiv API, Zenodo and GitHub searches for van Maanen 2 and DR4 (rechecked 2026-12-15 14:10 UTC)
  result: The DR4 catalogue lists van Maanen 2 as a candidate without a velocity caveat, and the Skydex white dwarf
    review left it unassessed. Hybrasil pull request 44 rejects an older proper-motion-anomaly planet claim as mostly
    perspective and rates the DR4 candidate unlikely on period grounds, without linking it to the RVS velocity. The
    mechanism was established for EGGR 199 (Skydex entry, AS-047); no one has applied it to this DR4 solution.
reported_to: not yet
images:
  fov_arcsec: 60
  survey: auto
---

## Evidence

**The solution.** DR4 gives van Maanen 2 (4.3 pc) an OrbitalAlternativeJerk solution with a 6.24 d orbit of
a0 = 0.27 mas plus an acceleration of 1.33 mas/yr², and lists it as an exoplanet candidate. The row has rv_used = 3:
in the DR4 data model, bit 1 means a radial velocity "was used to correct for μ_r", that is, for perspective
acceleration. This table does not give the velocity used. Imposing the DR4 solution and fitting the velocity of the
correction gives +902.4 ± 4.1 km/s. The star's all_source_rvs row gives
radial_velocity_single = +902.5 ± 3.9 km/s, flagged invalid; its 41 per-transit velocities range from -927 to
+963 km/s. At that velocity, perspective acceleration is 1.27 mas/yr² against the proper motion. DR4's fitted
acceleration is 1.33 mas/yr², 3° from the proper-motion direction, so it cancels most of the correction.

**Epoch fits.** We fitted the public along-scan epochs with DR4's observation mask and jitter, refitting the five
astrometric parameters in every model. The correction has a position part, -μ(v_r/d)·Δt², and a parallax part,
-ϖ(v_r/d)·Δt.

| Model (perspective correction at +902.5 km/s, acceleration and jerk free) | chi2 (81 transits) | Orbit a0 |
| --- | ---: | ---: |
| Correction, no orbit | 211.9 | |
| Correction, orbit free at DR4's period, e and periastron | 80.1 | 0.266 mas |
| Correction, DR4 orbit imposed | 80.1 | 0.266 mas |
| No correction, no orbit | 98.3 | |
| No correction, orbit free at DR4's period | 72.7 | 0.10 ± 0.03 mas |

The free acceleration absorbs the position part. With the parallax part alone, the orbit is still needed (chi2 212
without it, 80 with it), so DR4's orbit absorbs that part. Fitted on its own, the parallax-change term prefers
-208 ± 102 km/s, not +902. Without the correction, the same model fits better and the orbit at DR4's period is 0.10 ±
0.03 mas, about a third of DR4's. With DR4's jitter, 95% of noise-only fits fall below 0.07 mas; with our own transit
selection and the larger noise floor we calibrated on 1067 white dwarfs, this orbit is not significant. A scan of 14,857 periods (1.05-400 d,
acceleration and jerk free) puts the best orbit at 6.24 d with the correction (chi2 83.3; next peak 96.6). Without
it, 6.24 d is the second-best of 1770 peaks (70.1, behind 66.9 at 2.23 d; median 87.0).

**Controls.** The same code reproduces EGGR 199, whose orbit is known to compensate an invalid +746 km/s velocity
(Skydex eggr-199-orbit-interpretation). It also reproduces four slower OrbitalAlternativeJerk solutions without any
correction (imposed chi2 equal to the free fit).

**Prior work.** Gaia Collaboration, Sozzetti et al. (2026) list van Maanen 2 as a white dwarf exoplanet candidate
(Sect. 10.4, Table 2) without a velocity caveat. The Skydex white dwarf review left it unassessed.
Hybrasil PR #44 (GitHub) treats an older Hipparcos-Gaia claim for this star as mostly perspective, and calls the DR4
candidate unlikely for its short period. The mechanism is
from the EGGR 199 work (Skydex entry; AS-047). New here are its application to van Maanen 2 and the split between the
two terms: the acceleration absorbs the position part and the 6.24 d orbit the parallax-change part. We noticed the
star in a Gaia DR4 search of the 40 pc white dwarf sample (gaia-dr4-polluted-white-dwarf-companion-limits).

**Limits.** This shows the published solution is not evidence for a companion. It does not exclude a smaller orbit
at this or another period. The velocity of DR4's correction is inferred from the fit.
