---
id: gaia-dr4-polluted-white-dwarf-companion-limits
name: No giant planet or brown dwarf detected around 118 nearby polluted white dwarfs in Gaia DR4 astrometry
short_description: Gaia DR4 epoch-astrometry search of the 40 pc white dwarfs, with polluted vs clean occurrence limits
claim: A blind search of Gaia DR4 epoch astrometry for all 1067 white dwarfs within 40 pc finds no giant planet or brown
  dwarf at 0.3-10 au (periods above 30 d) around any of the 118 polluted (metal-line) white dwarfs. The 95% upper
  limits on occurrence are 2.7-27% per mass-separation cell, against 0.3-5.3% for the 949 unpolluted white dwarfs;
  the comparison cannot detect a difference at the level of known giant-planet rates.
claim_type: null-result
status: candidate
kind: white-dwarf-companion-search-null-result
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
- WDJ021348.83-334530.03
- WDJ184257.75-110853.18
summary_rows:
- label: Polluted white dwarfs searched
  value: '118 (of 1067 within 40 pc)'
  dim: 'No detection survives vetting; the one polluted detection is a blend. DR4 short-period (1-13 d) solutions at five polluted WDs not assessed'
- label: 95% upper limit, polluted
  value: 2.7-27% per cell
  dim: '0.3-10 au, 1-80 M_J; tightest 2.7% at 1-3 au, 13-80 M_J'
- label: 95% upper limit, unpolluted
  value: 0.3-5.3% per cell
  dim: 'Same cells, 949 white dwarfs; noise calibration failed in the tail (both groups affected alike)'
- label: Detections vetted
  value: 30
  dim: '20 with DR4 orbit or acceleration solutions recovered blind; one rule-labelled substellar candidate, mass unconstrained'
reproduce:
  command: python3 findings/code/gaia-dr4-polluted-white-dwarf-companion-limits/verify.py findings/code/gaia-dr4-polluted-white-dwarf-companion-limits findings/gaia-dr4-polluted-white-dwarf-companion-limits.md
  files:
  - path: findings/code/gaia-dr4-polluted-white-dwarf-companion-limits/verify.py
    label: Recomputes the headline numbers from the bundled tables
  - path: findings/code/gaia-dr4-polluted-white-dwarf-companion-limits/s40_limits.csv
    label: Completeness and 95% limits per cell, both groups
  - path: findings/code/gaia-dr4-polluted-white-dwarf-companion-limits/s40_vet_manual.csv
    label: Vetting of all 30 detections
  data_inputs: O'Brien et al. 2024 40 pc white dwarf sample (DR3 ids, mapped to DR4 with gaiadr4.dr3_neighbourhood);
    Gaia DR4 EPOCH_ASTROMETRY and EPOCH_FLAGS_NSS from the Gaia DataLink service; DR4 nss_two_body_orbit,
    nss_acceleration_astro and nss_multiple_orbits.
credit:
  observed_by: ESA Gaia Mission (DR4)
  measured_by: AI-assisted archival analysis (Claude)
  found_by: '@lbillings-pixel with Claude (Anthropic)'
data:
  survey: Gaia DR4
  release: Gaia DR4 epoch astrometry and non-single-star tables
  usage_rules: Public archive data (ESA Gaia Archive)
known_check:
  date: '2026-12-15'
  sources:
  - Skydex findings and PRs (gaia-dr4-false-brown-dwarfs-around-white-dwarfs, eggr-199-orbit-interpretation, wd-1917-386)
  - Gaia Collaboration, Sozzetti et al. 2026, DR4 exoplanet candidate catalogue (Sect. 10.4, Table 2)
  - AS-012 and AS-047 (slopdealer.com); Planet Hunt Wave 3 (rpinho/planet-hunt)
  - AstroTaj91/gaia-wobble-sieve (blind 50 pc white dwarf sweep)
  - arXiv API title and abstract search
  result: No polluted versus unpolluted comparison or 40 pc occurrence limits found. gaia-wobble-sieve searched 961 white
    dwarfs within 50 pc without a pollution split.
reported_to: not yet
images:
  fov_arcsec: 60
  survey: auto
---

## Evidence

**Sample and search.** All 1078 white dwarfs of the O'Brien et al. (2024) 40 pc sample were mapped to DR4 (1067
matched). Polluted means a spectral type containing Z (118 stars); the rest (949) are the comparison group. For each
star the DR4 along-scan epochs were binned per transit as in the DR4 non-single-star pipeline. A population noise
floor s(G) was added. Each star was then searched for an orbit (30-3000 d) and for an acceleration with jerk. Each
star has its own 200 noise-only simulations and 300 injected companions. The design, thresholds, vetting tests and
claim wording were committed before the search. Eleven logged amendments followed; amendments 7-9 and 11 came after
the first results and are marked as post hoc.

**Calibration.** The pre-registered check on the unpolluted group failed in the tail: 69 stars exceeded the pooled
noise 99th percentile against 9.5 expected, though the median chi2/nu is 1.00. The pre-registered fallback, which
uses only statistics rescaled by each model's own chi2/nu, gives the same 30 detections as the original rule, because
rescaling never raised a statistic. The tail excess (a third of it from stars with DR4 binary solutions) is therefore
not removed, but the same rule applies to both groups and to the injections.

**Detections.** Thirty stars pass the threshold, 1 of them polluted. Twenty have DR4 orbit or acceleration
solutions. For the 15 recovered at DR4's period, our period and photocentre orbit size agree with DR4 within 5%. The
polluted detection, WDJ021348.83-334530.03, is a blend: its catalogue notes contamination by a nearby star, 22% of
its transits show multiple peaks, and its outliers come in transit pairs. Vetting used a time-block jackknife, a
scan-angle model, split halves, contamination, known wide companions and perspective acceleration. No polluted
detection survives it. Most survivors are known or suspected double white dwarfs. One unpolluted star,
WDJ184257.75-110853.18, gets the pre-registered "candidate substellar companion" label. The orbit statistic
found it, but the orbit is unconstrained (e at the 0.95 bound, a0 0.6 ± 5.2 mas). Our acceleration, 0.09 ± 0.02
mas/yr², is near DR4's acceleration solution (0.11 mas/yr²), which would imply 0.7 M_J at 3 au up to stellar mass
beyond 35 au. It is counted in a cell for the limits.

**Limits.** Completeness per cell counts injections into each star's own data. It includes losses to the time-block
jackknife and scan-angle tests, measured on injections, and excludes stars that already have an uncounted
detection. Every detection consistent with a cell is counted, with double white dwarfs excluded or, as a second version, included. The 95% upper
limits are then 2.7-27% for polluted and 0.3-5.3% for unpolluted white dwarfs. Every rate-ratio test gives p = 1.
Known giant-planet rates are a few per cent, so the polluted-group limits cannot test whether pollution tracks giant
planets; DR5 or a larger sample is needed.

**More distant polluted white dwarfs.** A detection-only search of 564 further polluted white dwarfs (MWDD and DESI,
parallax above 10 mas) gave two weak orbit signals: one fails the scan-angle test, and the other is unconstrained in
mass and lies in a crowded Galactic-plane field. Neither is classed as substellar by the rule.

**van Maanen 2.** This polluted white dwarf has a DR4 exoplanet-candidate solution (6.24 d). Our blind search
(30-3000 d) finds nothing (dchi2 8.0). The DR4 solution compensates for a perspective correction made with an invalid
+902 km/s velocity; see the separate entry van-maanen-2-dr4-orbit-perspective-artefact.

**Caveats.** The calibration check failed in the tail; the limits include that excess. Dark companions are assumed;
double white dwarfs are excluded only by catalogue comment. Periods below 30 d were not searched, so short-period DR4
solutions around five polluted white dwarfs were not assessed. The search model has no perspective term (flagged
instead). A detected star that is counted keeps its completeness in all cells (at most about one star-equivalent).
Losses to the split-halves and contamination tests were not measured on injections.
Our acceleration errors are about twice DR4's.
