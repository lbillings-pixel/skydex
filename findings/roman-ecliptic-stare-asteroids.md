---
id: roman-ecliptic-stare-asteroids
name: 133 Faint Asteroid Candidates in a Roman Ecliptic Stare
batch_count: 133
short_description: 133 faint asteroid candidates with no catalogue match, tracked for hours in one Roman Space Telescope stare
claim: '133 candidate asteroids with no match in JPL SB Identification or IMCCE SkyBoT, each tracked for 0.8-13.8 h and seen as a moving source in difference images, in the Roman WFI ecliptic stare of 2026-09-30 (program 1083); 54 further tracks match known asteroids. These are single-night arcs: no orbits, no designations, and most are too faint to follow up.'
claim_type: new discovery
status: candidate
kind: asteroid-candidates
moving: true
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-10'
viewer: data-plot
images:
  cutouts:
  - src: findings/assets/roman-ecliptic-stare-asteroids/epoch1.webp
    label: Roman WFI F146 · 2026-09-30 16:38 UTC · K0087 marked
  - src: findings/assets/roman-ecliptic-stare-asteroids/epoch2.webp
    label: Roman WFI F146 · 2026-09-30 17:25 UTC · K0087 marked
  - src: findings/assets/roman-ecliptic-stare-asteroids/epoch3.webp
    label: Roman WFI F146 · 2026-09-30 18:06 UTC · K0087 marked
  cutout_label: Roman WFI F146, data + dumo (N up, E left) · K0087, the brightest unmatched object
  fov_arcsec: 56
  scale_label: 56" field; K0087 moves 19.9"/h
coords:
  ra_deg: 303.122787
  dec_deg: -19.925675
  epoch_mjd: 61313.9684
identifiers:
- Roman program 1083, visits r0108301001001001001 / r0108301002001001001 / r0108301003001001001
- STScI commissioning dataset K (CAR-916.1, CAR-916.2, CAR-916.3)
summary_rows:
- label: tracks
  value: 187 moving objects confirmed in pixels
  dim: 188 linked · 1 rejected as a static diffraction spike
- label: no match
  value: 133 candidates
  dim: JPL SB Ident + IMCCE SkyBoT, from Roman's position · 54 others are known asteroids
- label: brightness
  value: 22.3-26.4 AB (median 25.0)
  dim: 'matched known asteroids: 19.1-23.9 (median 22.1)'
- label: motion
  value: 1.3-23.0 arcsec/h
  dim: search covered 1-60 arcsec/h; poor above about 30
- label: arcs
  value: 0.8-13.8 h (median 9.8)
  dim: 8-120 detections each · 97 of 133 seen in two or three filters
- label: controls
  value: 0, 1, 1 tracks in three time-shuffled runs
  dim: against 188 in the real data · 0 tracks moving west
- label: field
  value: RA 303.12° · Dec -19.93°
  dim: ecliptic latitude 0° · 0.28 deg² · 120 x 294 s over 13.8 h · no dithers
viewer_data:
  export_pill: 187 movers in one 13.8 h Roman stare · 133 unmatched
  plot:
    mode: scatter
    x_label: Sky motion (arcsec per hour)
    y_label: AB magnitude (mean of F146 / F106 / F158 difference-image fluxes)
    invert_y: true
    series:
    - label: No catalogue match (133)
      color: '#d97706'
      style: points
      points:
      - - 1.28
        - 26.41
        - 0.12
      - - 1.61
        - 24.83
        - 0.03
      - - 2.3
        - 24.75
        - 0.04
      - - 2.33
        - 23.17
        - 0.02
      - - 2.85
        - 25.54
        - 0.06
      - - 3.53
        - 24.59
        - 0.04
      - - 3.98
        - 24.88
        - 0.06
      - - 4.17
        - 26.01
        - 0.15
      - - 4.75
        - 24.24
        - 0.05
      - - 4.81
        - 25.99
        - 0.09
      - - 4.99
        - 25.82
        - 0.14
      - - 5.09
        - 24.57
        - 0.11
      - - 5.16
        - 25.71
        - 0.13
      - - 5.41
        - 25.79
        - 0.11
      - - 5.49
        - 25.8
        - 0.12
      - - 5.87
        - 25.95
        - 0.08
      - - 6.07
        - 25.11
        - 0.07
      - - 6.15
        - 25.91
        - 0.18
      - - 6.57
        - 25.26
        - 0.05
      - - 6.62
        - 25.34
        - 0.07
      - - 6.66
        - 24.67
        - 0.06
      - - 6.73
        - 25.79
        - 0.13
      - - 6.73
        - 24.34
        - 0.03
      - - 6.81
        - 25.74
        - 0.15
      - - 7.36
        - 25.28
        - 0.06
      - - 7.43
        - 26.03
        - 0.11
      - - 7.43
        - 25.27
        - 0.07
      - - 7.47
        - 26.17
        - 0.14
      - - 7.5
        - 23.69
        - 0.06
      - - 7.58
        - 25.2
        - 0.07
      - - 7.63
        - 25.76
        - 0.11
      - - 7.97
        - 25.1
        - 0.08
      - - 8.06
        - 25.73
        - 0.18
      - - 8.18
        - 25.84
        - 0.12
      - - 8.28
        - 25.02
        - 0.06
      - - 8.35
        - 24.65
        - 0.06
      - - 8.37
        - 25.46
        - 0.09
      - - 8.46
        - 25.31
        - 0.08
      - - 8.46
        - 25.66
        - 0.14
      - - 8.55
        - 25.12
        - 0.06
      - - 8.56
        - 24.49
        - 0.07
      - - 8.72
        - 24.62
        - 0.06
      - - 8.91
        - 25.17
        - 0.07
      - - 9.03
        - 25.39
        - 0.09
      - - 9.11
        - 25.9
        - 0.11
      - - 9.25
        - 25.56
        - 0.14
      - - 9.43
        - 24.43
        - 0.04
      - - 9.48
        - 25.07
        - 0.1
      - - 9.56
        - 25.22
        - 0.12
      - - 9.56
        - 25.97
        - 0.15
      - - 9.76
        - 25.98
        - 0.14
      - - 9.82
        - 25.43
        - 0.08
      - - 9.89
        - 23.61
        - 0.03
      - - 9.92
        - 24.04
        - 0.04
      - - 9.93
        - 25.03
        - 0.09
      - - 10.23
        - 25.08
        - 0.06
      - - 10.29
        - 26.1
        - 0.13
      - - 10.29
        - 24.05
        - 0.06
      - - 10.38
        - 25.42
        - 0.13
      - - 10.49
        - 25.86
        - 0.13
      - - 10.55
        - 23.28
        - 0.03
      - - 10.86
        - 25.07
        - 0.09
      - - 10.93
        - 25.23
        - 0.07
      - - 10.94
        - 24.7
        - 0.04
      - - 10.97
        - 25.68
        - 0.12
      - - 11.07
        - 24.54
        - 0.05
      - - 11.11
        - 25.94
        - 0.12
      - - 11.13
        - 24.84
        - 0.08
      - - 11.3
        - 24.02
        - 0.05
      - - 11.35
        - 24.56
        - 0.04
      - - 11.37
        - 25.7
        - 0.1
      - - 11.47
        - 24.08
        - 0.05
      - - 11.49
        - 23.98
        - 0.04
      - - 11.51
        - 23.06
        - 0.02
      - - 11.54
        - 24.97
        - 0.09
      - - 11.55
        - 25.5
        - 0.08
      - - 11.6
        - 25.48
        - 0.1
      - - 11.61
        - 25.33
        - 0.08
      - - 11.61
        - 24.55
        - 0.05
      - - 11.73
        - 25.69
        - 0.14
      - - 11.86
        - 25.03
        - 0.05
      - - 11.97
        - 25.08
        - 0.08
      - - 12.1
        - 24.42
        - 0.04
      - - 12.15
        - 24.54
        - 0.05
      - - 12.15
        - 24.8
        - 0.1
      - - 12.18
        - 24.02
        - 0.04
      - - 12.29
        - 25.41
        - 0.09
      - - 12.4
        - 25.66
        - 0.08
      - - 12.44
        - 22.85
        - 0.02
      - - 12.61
        - 25.27
        - 0.08
      - - 12.61
        - 25.16
        - 0.13
      - - 12.66
        - 24.4
        - 0.05
      - - 12.75
        - 24.87
        - 0.07
      - - 12.78
        - 25.54
        - 0.16
      - - 12.8
        - 25.38
        - 0.12
      - - 12.93
        - 24.98
        - 0.07
      - - 12.95
        - 23.89
        - 0.04
      - - 13.1
        - 24.46
        - 0.05
      - - 13.14
        - 23.28
        - 0.04
      - - 13.25
        - 24.66
        - 0.08
      - - 13.29
        - 25.04
        - 0.11
      - - 13.39
        - 25.13
        - 0.1
      - - 13.44
        - 24.42
        - 0.09
      - - 13.66
        - 25.28
        - 0.08
      - - 13.71
        - 25.03
        - 0.07
      - - 13.77
        - 25.07
        - 0.1
      - - 13.84
        - 25.11
        - 0.1
      - - 13.92
        - 24.2
        - 0.06
      - - 14.15
        - 23.55
        - 0.05
      - - 14.2
        - 24.65
        - 0.05
      - - 14.2
        - 25.69
        - 0.09
      - - 14.67
        - 25.11
        - 0.07
      - - 14.91
        - 23.48
        - 0.03
      - - 14.93
        - 24.3
        - 0.05
      - - 15.01
        - 24.74
        - 0.06
      - - 15.31
        - 24.3
        - 0.06
      - - 15.96
        - 22.75
        - 0.02
      - - 15.99
        - 24.53
        - 0.07
      - - 16.26
        - 24.23
        - 0.05
      - - 16.4
        - 23.93
        - 0.03
      - - 16.7
        - 23.9
        - 0.05
      - - 16.81
        - 24.61
        - 0.06
      - - 17.07
        - 24.49
        - 0.07
      - - 17.52
        - 24.24
        - 0.08
      - - 18.04
        - 25.46
        - 0.14
      - - 18.24
        - 24.36
        - 0.05
      - - 18.77
        - 25.02
        - 0.09
      - - 19.35
        - 23.9
        - 0.07
      - - 19.73
        - 23.34
        - 0.04
      - - 19.91
        - 22.26
        - 0.01
      - - 20.19
        - 24.56
        - 0.05
      - - 22.89
        - 24.19
        - 0.07
      - - 22.99
        - 23.62
        - 0.05
    - label: Known asteroids (54)
      color: '#2563eb'
      style: points
      points:
      - - 4.89
        - 23.21
        - 0.03
      - - 6.43
        - 23.91
        - 0.03
      - - 7.47
        - 23.46
        - 0.02
      - - 7.56
        - 20.97
        - 0.0
      - - 8.31
        - 21.89
        - 0.01
      - - 8.52
        - 22.98
        - 0.01
      - - 8.89
        - 23.43
        - 0.02
      - - 8.93
        - 23.93
        - 0.05
      - - 9.14
        - 22.98
        - 0.02
      - - 10.31
        - 22.54
        - 0.01
      - - 10.41
        - 21.61
        - 0.0
      - - 10.79
        - 23.39
        - 0.03
      - - 10.98
        - 22.41
        - 0.01
      - - 11.37
        - 22.58
        - 0.02
      - - 11.38
        - 22.45
        - 0.01
      - - 11.95
        - 21.57
        - 0.01
      - - 11.99
        - 21.69
        - 0.01
      - - 12.19
        - 22.85
        - 0.02
      - - 12.21
        - 20.95
        - 0.01
      - - 12.49
        - 22.07
        - 0.01
      - - 12.59
        - 22.24
        - 0.01
      - - 12.64
        - 23.25
        - 0.06
      - - 12.66
        - 22.09
        - 0.01
      - - 12.67
        - 22.77
        - 0.01
      - - 12.9
        - 20.6
        - 0.01
      - - 13.27
        - 20.49
        - 0.0
      - - 13.4
        - 23.44
        - 0.03
      - - 13.81
        - 19.68
        - 0.0
      - - 14.07
        - 21.45
        - 0.01
      - - 14.49
        - 22.8
        - 0.02
      - - 14.75
        - 22.66
        - 0.02
      - - 15.14
        - 22.09
        - 0.02
      - - 15.66
        - 20.87
        - 0.0
      - - 16.09
        - 21.39
        - 0.01
      - - 16.21
        - 19.13
        - 0.0
      - - 16.89
        - 21.76
        - 0.01
      - - 16.94
        - 22.63
        - 0.02
      - - 17.9
        - 20.71
        - 0.0
      - - 17.92
        - 22.43
        - 0.01
      - - 18.14
        - 21.02
        - 0.0
      - - 18.75
        - 22.34
        - 0.05
      - - 18.93
        - 21.73
        - 0.01
      - - 19.33
        - 22.38
        - 0.02
      - - 19.62
        - 20.94
        - 0.0
      - - 20.26
        - 22.75
        - 0.02
      - - 23.58
        - 20.89
        - 0.0
      - - 23.73
        - 22.31
        - 0.02
      - - 25.23
        - 20.34
        - 0.0
      - - 25.58
        - 22.53
        - 0.04
      - - 26.4
        - 21.54
        - 0.01
      - - 28.79
        - 19.09
        - 0.0
      - - 28.98
        - 20.92
        - 0.01
      - - 29.16
        - 21.21
        - 0.0
      - - 36.12
        - 19.61
        - 0.0
reproduce:
  command: 'python3 findings/code/roman-ecliptic-stare-asteroids/k_final2.py k/p2 k/out2   # after the stages listed in findings/code/roman-ecliptic-stare-asteroids/README.md'
  files:
  - path: findings/code/roman-ecliptic-stare-asteroids/README.md
    label: Pipeline order, inputs and commands
  - path: findings/code/roman-ecliptic-stare-asteroids/catalog.csv
    label: 'All 188 tracks: status, positions, motion, magnitudes, pixel-confirmation statistic'
  - path: findings/code/roman-ecliptic-stare-asteroids/detections_unmatched.csv
    label: Every detection (UTC mid-time, RA, Dec, filter, detector) of the 133 unmatched objects
  - path: findings/code/roman-ecliptic-stare-asteroids/detections_known.csv
    label: Every detection of the 54 objects matched to known asteroids
  - path: findings/code/roman-ecliptic-stare-asteroids/summary.json
    label: Every number quoted in this entry
  - path: findings/code/roman-ecliptic-stare-asteroids/fetch_kcat.py
    label: Download the 2,160 L4 source catalogues
  - path: findings/code/roman-ecliptic-stare-asteroids/k_orphans.py
    label: 'Stage 1: remove stationary sources'
  - path: findings/code/roman-ecliptic-stare-asteroids/k_link.py
    label: 'Stage 2: link tracklets within each filter block (and the time-shuffle control)'
  - path: findings/code/roman-ecliptic-stare-asteroids/k_join.py
    label: 'Stage 3: acceptance rule and join across blocks'
  - path: findings/code/roman-ecliptic-stare-asteroids/hz.py
    label: JPL Horizons vectors for the Roman spacecraft
  - path: findings/code/roman-ecliptic-stare-asteroids/k_known.py
    label: JPL SB Identification queries from Roman's position
  - path: findings/code/roman-ecliptic-stare-asteroids/k_match.py
    label: Match tracks to JPL predictions; known-object recovery
  - path: findings/code/roman-ecliptic-stare-asteroids/k_skybot.py
    label: IMCCE SkyBoT cross-check with parallax shift
  - path: findings/code/roman-ecliptic-stare-asteroids/k_vmatch.py
    label: Velocity-led match for known objects with offset orbits
  - path: findings/code/roman-ecliptic-stare-asteroids/fetch_cal.py
    label: Download L2 images
  - path: findings/code/roman-ecliptic-stare-asteroids/k_phot2.py
    label: Difference-image forced photometry and empty-sky controls
  - path: findings/code/roman-ecliptic-stare-asteroids/k_conf.py
    label: Pixel-confirmation rule and per-filter fluxes
  - path: findings/code/roman-ecliptic-stare-asteroids/k_final2.py
    label: Final catalogue and every quoted number
  - path: findings/code/roman-ecliptic-stare-asteroids/k_cutout.py
    label: North-up cutouts
  - path: findings/code/roman-ecliptic-stare-asteroids/k_entry.py
    label: Writes this entry from the outputs
  - path: findings/code/roman-ecliptic-stare-asteroids/inventory.py
    label: List the public Roman bucket
  - path: findings/code/roman-ecliptic-stare-asteroids/exposures.py
    label: Read exposure headers
  - path: findings/code/roman-ecliptic-stare-asteroids/itf_field.py
    label: 'Added 2026-12-10: extract MPC Isolated Tracklet File observations near the field'
  - path: findings/code/roman-ecliptic-stare-asteroids/itf_match.py
    label: 'Added 2026-12-10: match every track to every ITF tracklet over Roman-observatory distance'
  - path: findings/code/roman-ecliptic-stare-asteroids/itf_k0087.py
    label: 'Added 2026-12-10: K0087 vs Pan-STARRS tracklet P22qzt7, with chance rates'
  - path: findings/code/roman-ecliptic-stare-asteroids/k_mpcheck3.py
    label: 'Added 2026-12-10: MPChecker objects missing from the JPL list, projected into Roman''s view'
  - path: findings/code/roman-ecliptic-stare-asteroids/itf_field.csv
    label: 'Added 2026-12-10: the 4 ITF tracklets near the field (MPC 80-column fields)'
  - path: findings/code/roman-ecliptic-stare-asteroids/itf_k0087.txt
    label: 'Added 2026-12-10: output of itf_k0087.py (every K0087/P22qzt7 number quoted)'
  - path: findings/code/roman-ecliptic-stare-asteroids/mpcheck_missing_onfield.csv
    label: 'Added 2026-12-10: output of k_mpcheck3.py'
  - path: findings/code/roman-ecliptic-stare-asteroids/hf_fast_pixcheck.py
    label: 'Added 2026-12-12: pixel check of rpinho1''s fast movers ROMAN-1083E-097 and -098 (rule fixed before running)'
  - path: findings/code/roman-ecliptic-stare-asteroids/hf_fast_pixcheck.csv
    label: 'Added 2026-12-12: output of hf_fast_pixcheck.py (object and 12 control tracks each)'
  - path: findings/code/roman-ecliptic-stare-asteroids/crossmatch_hf.csv
    label: 'Added 2026-12-12: every track matched against rpinho1''s Hugging Face release (revision 07a344509baf)'
  repo: null
  data_inputs: 'Public Roman data at s3://stpubdata/roman/public/1083/ (anonymous): L4 *_cat.parquet for all 2,160 detector-exposures of the three visits (7.8 GB) and 409 L2 *_cal.asdf images (about 82 GB; the exposure and detector of each is in README.md); JPL SB Identification, JPL Horizons and IMCCE SkyBoT web services; the MPC Isolated Tracklet File (itf.txt.gz, downloaded 2026-12-10) and MPChecker.'
credit:
  observed_by: NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1083 (CAR-916, PI Hedges)
  measured_by: Roman Science Operations Center pipeline at STScI (L2 images, L4 source catalogues); linking, known-object matching and difference-image photometry by Claude (Anthropic)
  found_by: Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel
data:
  survey: Roman WFI commissioning, program 1083, STScI dataset K (ecliptic field)
  release: Public release of 2026-12-08 on the STScI/AWS open-data bucket (L2 and L4 products as served on 2026-12-09)
  usage_rules: Public, no proprietary period. STScI describes these as commissioning data taken before final focus, with catalogue parameters not tuned for flight data.
known_check:
  date: '2026-12-10'
  sources:
  - JPL Small-Body Identification API, two-pass, observer placed at Roman's heliocentric position (JPL Horizons, spacecraft -211), three epochs (2026-09-30 16:23, 23:14 and 2026-10-01 06:08 UTC), box +/-0.8 x 0.6 deg, no magnitude limit
  - IMCCE SkyBoT cone search, 1 deg radius, geocentric, same three epochs, each position shifted by the Earth-to-Roman parallax (SkyBoT does not accept Roman as an observer)
  - Velocity-led search of the same JPL lists for known objects up to 20 arcmin from their predicted place
  - 'Added 2026-12-10: MPC Isolated Tracklet File (downloaded 2026-12-10), every observation within about 4 deg of the field from 2026-09-15 to 10-15, compared with every track for Roman-observatory distances 0.2-8 au (from the geocentre; the observing site''s position was added for the K0087 match): 4 tracklets, all Pan-STARRS (F52) on 2026-10-01; no observations from Roman (code 289) anywhere in the file'
  - 'Added 2026-12-10: MPC MPChecker, 50 arcmin radius, 2026-09-30.97 UT, code 289 (MPChecker returns geocentric positions for it, so each object was projected into Roman''s view for distances 1.2-5 au): of the objects not in the JPL list, three can fall on the footprint; one is 2021 QS12 (already matched, via SkyBoT) and two are lost objects with 3- and 4-day arcs (2018 BM128, 2014 HM323), each similar in motion to several unmatched tracks'
  - 'NOT checked: no search of other telescopes'' archives for the same objects. Lost objects with short arcs cannot be excluded by position, so the two above are examples, not a complete list'
  result: 50 tracks match a known asteroid within 5 arcsec and 1 arcsec/h (median separation 0.07 arcsec); 3 match a known short-arc asteroid in motion but 19-46 arcsec from its predicted place; 1 is a possible match; 133 have no known object within 60 arcsec moving at a similar rate. One of the 133, K0087, is the unlinked Pan-STARRS tracklet P22qzt7 in the MPC Isolated Tracklet File (an independent detection, not a known orbit).
reported_to: not yet
---

## Evidence

Roman stared at one ecliptic field (latitude 0°, 114° from the Sun) for 13.8 hours on 2026-09-30 without moving: 24 exposures in F146, then 48 in F106, then 48 in F158, 294 s each. Because the pointing never changed, anything that moves stands out, and one exposure can be subtracted from another pixel for pixel.

- **Search.** From the 17.6 million sources in the pipeline's per-exposure catalogues, the ones that sit still were removed (417,330 left). The rest were linked into straight-line tracklets inside each filter block, then joined across blocks. The acceptance rule was set from the control below, before any candidate was looked at: fit scatter at most 0.20″, and at least 8 detections filling half the arc (10 detections and 70% for motion slower than 3″/h).
- **Control: shuffled time.** The same search on the same detections with the exposure times shuffled inside each block gives 0, 1 and 1 tracks in three runs. The real data give 188.
- **Control: direction.** All 188 tracks move toward position angles 9°-171° (east through north or south). None moves west, though the search had no preferred direction.
- **Known asteroids recovered blind.** Of 52 known asteroids that JPL predicts on a detector at mid-stare, 44 were found within 5″ of the predicted place (median offset 0.07″ across all matches) and 2 more lie within 60″ of a track (one with matching motion, one a possible match). Among those moving slower than 30″/h, 45 of 46 were found, down to predicted V = 24.1.
- **Pixels: not a static feature.** Each track was measured on difference images (exposure minus another exposure of the same detector and filter) at the position the track predicts, using data + dumo. 187 of 188 tracks pass the rule (stacked signal at least 5σ with at least two separate epochs above 2σ; median 15 epochs per object). The one failure, K0182, has the same flux at the same pixels in the reference exposures: a diffraction spike, not a mover. It is listed as rejected. Changes made after the first run are logged in the README: the rule's cosmic-ray clip was revised twice, and 13 marginal tracks were given more exposures.
- **Pixel control on empty sky.** The same measurement at 8 empty positions 24 px from every track passes the rule for 2 of 1,498 control tracks (0.1%).
- **Pixel control on refused tracklets.** The same rule applied to a random sample of tracklets (300 drawn, 287 measured on two or more epochs) that the linker made but the acceptance rule refused fails 261 of them. In 169 of those the reference exposures, taken when the tracklet says the object was elsewhere, show flux at the same place above 5σ (244 above 2σ): something that does not move. The 26 that pass look like real movers the acceptance rule was too strict for (see Left out).
- **Prediction test.** A stricter check uses only exposures in which the catalogue did not detect the object, so the track alone predicts where to look. 152 of 187 objects have at least two such exposures measured, and all 152 show flux there above 3σ (lowest 3.2σ; 141 above 5σ). For the unmatched objects this is 124 of 133 (29 of the 36 single-block ones). The other 9 unmatched objects had fewer than two such exposures to test. Of the exposures used here, 110 were downloaded after the first run specifically for this test, for the 50 unmatched objects that had fewer than two.
- **Hide the middle.** For the 97 objects seen in all three blocks, the first and last block (10.7 h apart) were joined ignoring the middle one. 96 agree within 1″ and the other within 1.1″.
- **Independent detection of K0087 (added 2026-12-10).** The MPC's Isolated Tracklet File holds four tracklets within about 4° of the field in the month around the stare, all from Pan-STARRS (F52) on 2026-10-01 between 05:54 and 06:46 UTC. One of them, P22qzt7 (w = 22.2), is K0087 (V = 22.4), the brightest unmatched object and the one in the cutouts. With the Earth-to-Roman parallax and the observatory's position included, its three positions lie 0.49, 0.62 and 0.82″ from K0087's track for a distance of 1.79 AU from Roman. Its motion agrees too: 19.63″/h at position angle 85.1°, against 19.91″/h at 85.6°. It is the only track-tracklet pair of 4 × 187 that agrees in rate within 0.5″/h and direction within 2°, and 0 of 3,000 randomly shifted copies of the tracklets give such a match (rms under 1″ with rate and direction). The other three tracklets match no track. This tests the positions, times and parallax handling end to end. K0087 has no orbit and stays in the 133; it is the only unmatched object clearly bright enough for Pan-STARRS (next: K0078, V = 22.9).

## Measured

- 187 moving objects: 50 known (49 in both JPL and SkyBoT; K0101 = 2021 QS12 in SkyBoT only), 3 known with offset orbits (2020 BS153, 2021 RB235, 2021 QK52), 1 possibly known (2022 QE120, 19″ away, rate differs by 0.7″/h), 133 unmatched.
- Unmatched objects: 8-120 detections (median 56), arcs 0.8-13.8 h (median 9.8 h), motion 1.3-23.0″/h (median 11.1). 97 were seen in two or three filter blocks, 36 in one block only.
- Track fit scatter: median 0.09″, 90% below 0.16″ (catalogue centroids on Roman's own astrometric solution).
- Brightness (AB, mean of available filters, difference-image capsule apertures scaled to the catalogue's Kron scale with stars): unmatched 22.3-26.4, median 25.0; matched known 19.1-23.9, median 22.1. Per-filter values and errors are in `catalog.csv`. 41 unmatched objects have one filter only; 4 differ by more than 0.6 mag between blocks (the filters were taken hours apart, so this may be rotation).
- Colours of objects measured consistently in several filters: F106 - F158 median -0.08, F146 - F158 median -0.03 (not simultaneous).
- Timing: for 47 numbered asteroids the track sits 0.05″ ahead of the prediction along the direction of motion (scatter 0.06″) and -0.01″ across it. That is equivalent to 14 s, using SkyBoT positions shifted to Roman by hand. Against JPL's Roman-centred predictions (40 numbered asteroids) the offsets are +0.03″ along and -0.03″ across (scatter 0.07″ and 0.04″). Nothing is corrected; treat 0.05″ as the systematic floor of the positions.
- **The pipeline catalogue fluxes of movers are too low.** The ramp fit treats a moving source as a jump and moves its flux from `data` to `dumo`. Difference-image flux divided by catalogue Kron flux is 1.2 for trails under 5 px, 1.9 at 8-12 px, 3.0 at 12-20 px and 6.5 above 20 px. Adding `dumo` back also adds cosmic rays: 7% of 183,375 empty control apertures are more than 5σ from zero, so every flux here is a median over epochs.

## Inferred

- **Predicted V.** The matched objects give V(JPL) - AB = +0.15 (F146), +0.27 (F106), +0.12 (F158), scatter about 0.2 mag. On that scale the unmatched objects are V = 22.4-26.6, median 25.2; the faintest matched known asteroid is V = 24.1.
- **Where they are (assumption).** The motion is what main-belt asteroids show at this elongation, and the 50 matched objects are at 2.0-3.5 AU from the Sun. A 14-hour arc does not give a distance, so nothing here says an individual unmatched object is in the main belt.
- **Size (assumption).** If an unmatched object sits at the median distance of the matched ones (2.63 AU from the Sun, 2.07 AU from Roman, phase angle 21°, G = 0.15), V = 25.2 means H = 20.5, or about 272 m across for albedo 0.15 and 471 m for 0.05. The full range V = 22.4-26.6 is H = 17.7-21.9.
- **Sky density.** 187 movers in 0.28 deg² is about 665 per deg² on the ecliptic at this depth. This is a raw count: completeness was not measured, and fast movers are under-counted.

## Confidence

- That the 187 tracks are real moving sources: high, and computed. The shuffled-time control predicts about 0.7 chance track among 188; one was found and rejected in the pixels. We expect at most about one false track among the remaining 187.
- That the 133 are not known objects: this is "no match in two catalogues", not "new". Short-arc known asteroids can be off their predicted place by more than the 60″ searched; three were found that way at 19-46″. MPChecker adds no well-determined object, but lost objects with arcs of a few days cannot be excluded by position: two of them (2018 BM128 and 2014 HM323) could be on the field. One unmatched object, K0087, was also recorded by Pan-STARRS as an unlinked tracklet.
- The 36 single-block objects (arcs of 0.8-4 h) rest on one filter and fewer detections. All pass the pixel rule and 29 pass the prediction test, but they are the weakest part of the list.
- Magnitudes: the statistical errors in the catalogue are from empty-sky scatter. A systematic of about 0.1 mag from the aperture scaling is a judgment call. The V scale carries the 0.2 mag scatter of the known-object comparison.

## Left out

- **Fast movers.** Above about 30″/h the search mostly fails: of 6 known asteroids predicted at 30-45″/h, 1 was linked (V = 20.1). The other 5 (2010 TW75, 2012 QD71, 2019 OZ37, 2019 QY133, 2019 RB43; V = 22.0-22.9) are plainly visible as 30-40 px trails at the predicted places. Below 30″/h the linker also missed at least two faint uncatalogued movers that rpinho1's Hugging Face release lists: ROMAN-1083E-097 (22.4″/h) and -098 (23.3″/h). Both were found by rpinho1, not by us; the pixel check added on 2026-12-12 is in Corrections.
- **Real movers refused by the acceptance rule.** In the sample of 287 refused tracklets (of 1,125 with at least 8 detections), 26 pass the pixel rule. Their median motion is 18″/h and 12 have fit scatter above the 0.20″ limit, which long trails exceed. Scaled up, roughly 100 real tracklets (fewer objects, since one object can leave several) are not in this catalogue. They were not matched against known asteroids.
- **Slow movers.** Anything slower than about 1″/h is removed with the stationary sources; the ceiling of the search was 60″/h.
- K0182, rejected as a static feature (kept in `catalog.csv`, flagged).
- 4,872 of 5,302 tracklets are not part of an accepted track and were not examined one by one. Of eight looked at, six lay on diffraction spikes of bright stars.
- Sources within 12 px of a detector edge, and the gaps between the 18 detectors.
- No orbit fits, and no report to the Minor Planet Center.

## Open questions

- Do any of the 133 appear in other deep imaging of this field within a few days of 2026-09-30? That is the only way to turn a 14-hour arc into an orbit. The MPC's isolated-tracklet file gives one (K0087, above). At V = 25-26.6 most are beyond ground-based surveys; the 13 brighter than V = 24 are the ones worth trying.
- May observations measured by a third party from public Roman data be reported to the MPC under Roman's observatory code (289)? The MPC documents found do not say, and the MPC's records hold no code-289 observations yet.
- A second pass that accepts tracklets on the pixel test instead of the fit scatter should recover the fast movers; how many of those are unknown?
- An independent linker run on the same catalogues should reproduce the 187 tracks. Partly answered (2026-12-12): rpinho1's independent Hugging Face release, from the same catalogues, matches 141 of the 187 (see Corrections).

## Reproduce

Code, the full catalogue and every detection are in `findings/code/roman-ecliptic-stare-asteroids/`; `README.md` there gives the order of the stages and the commands. Inputs are the public Roman products for program 1083 (three visits), fetched anonymously over HTTPS, plus the JPL and IMCCE web services queried on 2026-12-09/10. `summary.json`, written by `k_final2.py`, holds the numbers quoted above, with these exceptions: the 17.6 million source count is printed by `k_orphans.py`; the cutout times come from the exposure table; "six of eight" is from looking at the cutouts; and the counts of exposures added after the first run (13 tracks, 110 exposures for 50 objects, 300 tracklets drawn) are from the download log described in the README. The numbers added on 2026-12-10 (ITF, MPChecker, K0087) come from the scripts and outputs under "Checks added 2026-12-10" in the README, not from `summary.json`.

## Corrections

- 2026-12-10: `data_inputs` showed an unfilled placeholder in place of the number of L2 images (409); fixed. Added the MPC Isolated Tracklet File and MPChecker checks to the known-object check, with the independent Pan-STARRS detection of K0087 (Evidence) and the lost-object caveat (Confidence); updated Open questions to match. Scripts and outputs for these checks are in the code folder (README, "Checks added 2026-12-10"). The count of 133 is unchanged.
- 2026-12-10 (second update): `known_check` said the comparison of every track with the ITF tracklets included the observing site's position; only the K0087 match did, and the all-track comparison was made from the geocentre. The code README named `k_known.py` as the writer of `k/jpl_roman.csv`; it is `k_match.py`. No number changed.
- 2026-12-12: **Earlier independent release acknowledged.** rpinho1 published 176 movers from the same stare on Hugging Face (rpinho1/roman-1083-ecl-moving-objects, 2026-12-09 19:45 UTC). That was before this entry, so the release has priority for the objects in both lists. It matches 141 of our 187 tracks (median separation ≤ 1″ over ≥ 5 shared detections): 50 known objects and 91 of our 133 unmatched candidates. Two objects appear in it as two entries each, split in time (our K0053 = -076 + -095; K0116 = -094 + -071). Its fast movers ROMAN-1083E-097 and -098 are not in our catalogue (see Left out). A pixel check fixed before running (`hf_fast_pixcheck.py`) stacks the difference images along each track and compares 12 control tracks offset from it. **-097 is real:** S/N 7.6 in the 65 exposures rpinho1's list does not use, against at most 2.3 for any control. **-098 is not shown by our rule:** S/N 6.1 in the exposures not used, but 2.6 in the 15 listed exposures, and one control track 200 px away reaches 12.1 (probably another source there). This does not refute -098. The count of 133 is unchanged; 46 of our 187 tracks are not in the release. Rotation periods for 18 of these tracks, including the candidate super-fast rotator 805180 (K0123), are in skydex.org/roman-ecliptic-stare-rotation.
