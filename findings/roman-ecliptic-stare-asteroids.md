---
id: roman-ecliptic-stare-asteroids
name: 42 Faint Asteroid Candidates in a Roman Ecliptic Stare
batch_count: 42
short_description: 42 faint asteroid candidates in neither of two catalogues nor 9 other lists, plus 91 independent recoveries, Roman stare
claim: '42 candidate asteroids with no match in JPL SB Identification or IMCCE SkyBoT (queried 2026-12-09/10) and in none of 9 other public lists of movers in these data compared on 2026-12-14, each tracked for 0.8-13.8 h (29 of them in one filter block only, median arc 1.9 h) and seen as a moving source in difference images, in the Roman WFI ecliptic stare of 2026-09-30 (program 1083). The same search independently recovers 91 uncatalogued objects first released by rpinho1 on 2026-12-09, and 54 known asteroids. Single-night arcs: no orbits, no designations, and most are too faint to follow up.'
claim_type: new discovery (42 candidates) and independent recovery (91)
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
  cutout_label: Roman WFI F146, data + dumo (N up, E left) · K0087, the brightest unmatched object (also in rpinho1's release)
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
- label: in no other list
  value: 42 candidates
  dim: no match in JPL SB Ident or IMCCE SkyBoT, and not in 9 other lists of movers in this stare
- label: recovered
  value: 91 uncatalogued objects released first by rpinho1
  dim: and 54 known asteroids
- label: the 42
  value: 23.6-26.2 AB (median 25.4)
  dim: 4.8-23.0 arcsec/h · 29 seen in one filter block only (median arc 1.9 h)
- label: controls
  value: 27 tracks in 11 time-shuffled runs, 14 of them slow real objects and 13 chance (1.2 per run)
  dim: against 188 in the real data · 0 tracks moving west
- label: field
  value: RA 303.12° · Dec -19.93°
  dim: ecliptic latitude 0° · 0.28 deg² · 120 x 294 s over 13.8 h · no dithers
viewer_data:
  export_pill: 187 movers in one 13.8 h Roman stare · 42 in no other list
  plot:
    mode: scatter
    x_label: Sky motion (arcsec per hour)
    y_label: AB magnitude (mean of F146 / F106 / F158 difference-image fluxes)
    invert_y: true
    series:
    - label: In no other list (42)
      color: '#d97706'
      style: points
      points:
      - - 4.81
        - 25.99
        - 0.09
      - - 7.47
        - 26.17
        - 0.14
      - - 7.63
        - 25.76
        - 0.11
      - - 7.97
        - 25.1
        - 0.08
      - - 8.06
        - 25.73
        - 0.18
      - - 8.46
        - 25.66
        - 0.14
      - - 8.56
        - 24.49
        - 0.07
      - - 8.91
        - 25.17
        - 0.07
      - - 9.56
        - 25.97
        - 0.15
      - - 9.76
        - 25.98
        - 0.14
      - - 9.89
        - 23.61
        - 0.03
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
      - - 10.97
        - 25.68
        - 0.12
      - - 11.11
        - 25.94
        - 0.12
      - - 11.13
        - 24.84
        - 0.08
      - - 11.3
        - 24.02
        - 0.05
      - - 11.37
        - 25.7
        - 0.1
      - - 11.47
        - 24.08
        - 0.05
      - - 11.55
        - 25.5
        - 0.08
      - - 11.6
        - 25.48
        - 0.1
      - - 11.61
        - 25.33
        - 0.08
      - - 11.73
        - 25.69
        - 0.14
      - - 11.86
        - 25.03
        - 0.05
      - - 12.29
        - 25.41
        - 0.09
      - - 12.4
        - 25.66
        - 0.08
      - - 12.61
        - 25.27
        - 0.08
      - - 12.61
        - 25.16
        - 0.13
      - - 12.78
        - 25.54
        - 0.16
      - - 12.8
        - 25.38
        - 0.12
      - - 13.66
        - 25.28
        - 0.08
      - - 14.2
        - 25.69
        - 0.09
      - - 14.67
        - 25.11
        - 0.07
      - - 14.93
        - 24.3
        - 0.05
      - - 17.07
        - 24.49
        - 0.07
      - - 18.04
        - 25.46
        - 0.14
      - - 18.77
        - 25.02
        - 0.09
      - - 19.35
        - 23.9
        - 0.07
      - - 22.89
        - 24.19
        - 0.07
      - - 22.99
        - 23.62
        - 0.05
    - label: Unmatched, released first by rpinho1 (91)
      color: '#6b7280'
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
      - - 7.5
        - 23.69
        - 0.06
      - - 7.58
        - 25.2
        - 0.07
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
      - - 8.55
        - 25.12
        - 0.06
      - - 8.72
        - 24.62
        - 0.06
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
      - - 9.82
        - 25.43
        - 0.08
      - - 9.92
        - 24.04
        - 0.04
      - - 9.93
        - 25.03
        - 0.09
      - - 10.23
        - 25.08
        - 0.06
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
      - - 11.07
        - 24.54
        - 0.05
      - - 11.35
        - 24.56
        - 0.04
      - - 11.49
        - 23.98
        - 0.04
      - - 11.51
        - 23.06
        - 0.02
      - - 11.54
        - 24.97
        - 0.09
      - - 11.61
        - 24.55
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
      - - 12.44
        - 22.85
        - 0.02
      - - 12.66
        - 24.4
        - 0.05
      - - 12.75
        - 24.87
        - 0.07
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
      - - 14.91
        - 23.48
        - 0.03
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
      - - 17.52
        - 24.24
        - 0.08
      - - 18.24
        - 24.36
        - 0.05
      - - 19.73
        - 23.34
        - 0.04
      - - 19.91
        - 22.26
        - 0.01
      - - 20.19
        - 24.56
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
  command: 'python3 findings/code/roman-ecliptic-stare-asteroids/verify.py findings/code/roman-ecliptic-stare-asteroids findings/roman-ecliptic-stare-asteroids.md   # checks this page; the pipeline order is in findings/code/roman-ecliptic-stare-asteroids/README.md'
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
    label: Numbers from the pipeline (k_final2.py)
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
  - path: findings/code/roman-ecliptic-stare-asteroids/k_xlists.py
    label: 'Added 2026-12-14: compare the unmatched tracks with every other public list of movers in this stare'
  - path: findings/code/roman-ecliptic-stare-asteroids/k_shufsum.py
    label: 'Added 2026-12-14: time-shuffled control over 11 seeds'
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
  - path: findings/code/roman-ecliptic-stare-asteroids/only_here.csv
    label: 'Added 2026-12-14: the 42 unmatched tracks that are in no other list'
  - path: findings/code/roman-ecliptic-stare-asteroids/xlists_match.csv
    label: 'Added 2026-12-14: output of k_xlists.py, one row per other list'
  - path: findings/code/roman-ecliptic-stare-asteroids/shuffle_runs.csv
    label: 'Added 2026-12-14: output of k_shufsum.py'
  - path: findings/code/roman-ecliptic-stare-asteroids/prediction_test_42.csv
    label: 'Added 2026-12-14: for each of the 42, exposures without a catalogue detection, the signal there, and whether it got more exposures after the first run'
  - path: findings/code/roman-ecliptic-stare-asteroids/verify.py
    label: 'Added 2026-12-14: checks the numbers on this page against the attached files (standard library only)'
  repo: null
  data_inputs: 'Public Roman data at s3://stpubdata/roman/public/1083/ (anonymous): L4 *_cat.parquet for all 2,160 detector-exposures of the three visits (7.8 GB) and 409 L2 *_cal.asdf images (about 82 GB; the exposure and detector of each is in README.md); JPL SB Identification, JPL Horizons and IMCCE SkyBoT web services; the MPC Isolated Tracklet File (itf.txt.gz, downloaded 2026-12-10) and MPChecker; for the comparison with other lists, Zenodo records 25075226, 25105944, 25090987 and 25047554 and the attachments of five Skydex entries (named in xlists_match.csv).'
credit:
  observed_by: NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1083 (CAR-916, PI Hedges)
  measured_by: Roman Science Operations Center pipeline at STScI (L2 images, L4 source catalogues); linking, known-object matching and difference-image photometry by Claude (Anthropic)
  found_by: 'The 42: Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel. The 91: first released by rpinho1 (Hugging Face rpinho1/roman-1083-ecl-moving-objects, 2026-12-09; Zenodo 10.5281/zenodo.25075226), found here independently'
data:
  survey: Roman WFI commissioning, program 1083, STScI dataset K (ecliptic field)
  release: Public release of 2026-12-08 on the STScI/AWS open-data bucket (L2 and L4 products as served on 2026-12-09)
  usage_rules: Public, no proprietary period. STScI describes these as commissioning data taken before final focus, with catalogue parameters not tuned for flight data.
known_check:
  date: '2026-12-14'
  sources:
  - JPL Small-Body Identification API, two-pass, observer placed at Roman's heliocentric position (JPL Horizons, spacecraft -211), three epochs (2026-09-30 16:23, 23:14 and 2026-10-01 06:08 UTC), box +/-0.8 x 0.6 deg, no magnitude limit (queried 2026-12-09/10)
  - IMCCE SkyBoT cone search, 1 deg radius, geocentric, same three epochs, each position shifted by the Earth-to-Roman parallax (SkyBoT does not accept Roman as an observer) (queried 2026-12-09/10)
  - Velocity-led search of the same JPL lists (as queried 2026-12-09/10) for known objects up to 20 arcmin from their predicted place
  - 'MPC Isolated Tracklet File (downloaded 2026-12-10), every observation within about 4 deg of the field from 2026-09-15 to 10-15, compared with every track for Roman-observatory distances 0.2-8 au (from the geocentre; the observing site''s position was added for the K0087 match): 4 tracklets, all Pan-STARRS (F52) on 2026-10-01. Re-checked 2026-12-14 with the MPC observation-status service: all four, including P22qzt7 (= K0087), are still unlinked'
  - 'MPC MPChecker (queried 2026-12-10), 50 arcmin radius, 2026-09-30.97 UT, code 289 (MPChecker returns geocentric positions for it, so each object was projected into Roman''s view for distances 1.2-5 au): of the objects not in the JPL list, three can fall on the footprint; one is 2021 QS12 (already matched, via SkyBoT) and two are lost objects with 3- and 4-day arcs (2018 BM128, 2014 HM323), each similar in motion to several unmatched tracks'
  - 'Other lists of movers in this stare, compared position by position on 2026-12-14 (xlists_match.csv): rpinho1 (Hugging Face 2026-12-09 19:45 UTC; Zenodo 10.5281/zenodo.25075226) holds 91 of the 133 unmatched tracks; Meneguzzo (Zenodo 10.5281/zenodo.25025693, version 1, created 2026-12-09 23:02 UTC, after rpinho1''s release and before this entry''s first posting on 2026-12-10 07:48 UTC; compared using the text of version 2, 10.5281/zenodo.25047554) holds one of those 91, K0006; Mathur (10.5281/zenodo.25105944), Prakash (10.5281/zenodo.25090987) and the Skydex entries roman-1083-12-unlisted-movers, roman-1083-deep-stack-tno-candidates, roman-1083-13-ultrafaint-tnos, roman-1083-tnos-mpc-2026-12-10 and roman-1083-orion-capricornus-tracklets hold none'
  - 'MPC published observations of 15 of the known objects, queried 2026-12-14: no line from Roman (code 289)'
  - 'NOT checked: no search of other telescopes'' archives for the same objects. Lost objects with short arcs cannot be excluded by position, so the two above are examples, not a complete list'
  result: 50 tracks match a known asteroid within 5 arcsec and 1 arcsec/h (median separation 0.07 arcsec); 3 match a known short-arc asteroid in motion but 19-46 arcsec from its predicted place; 1 is a possible match; 133 have no known object within 60 arcsec moving at a similar rate. Of those 133, 91 were released first by rpinho1 and 42 are in no other list found. One of the 91, K0087, is the unlinked Pan-STARRS tracklet P22qzt7 in the MPC Isolated Tracklet File (an independent detection, not a known orbit).
reported_to: not yet
---

## Summary

Roman stared at one ecliptic field for 13.8 hours on 2026-09-30. A search of the pipeline's source catalogues finds 187 moving objects, each confirmed in difference images: 54 known asteroids and 133 that match no known object.

- **91 of the 133 were released first by rpinho1** (Hugging Face, 2026-12-09 19:45 UTC; Zenodo 10.5281/zenodo.25075226), before this entry (2026-12-10 07:48 UTC). They are independent recoveries here, not discoveries.
- **42 are in no other public list** found (9 compared on 2026-12-14). They are the fainter, shorter tracks: 29 were seen in one filter block only (median arc 1.9 h), 9 in two and 4 in three.

All are single-night arcs with no orbits and no designations.

## Evidence

- **Search.** Stationary sources were removed from the catalogues (417,330 detections left). The rest were linked into tracklets inside each filter block, then joined across blocks. Acceptance rule, set from the first shuffled-time runs before any candidate was viewed: fit scatter at most 0.20″ and at least 8 detections filling half the arc (10 and 70% below 3″/h).
- **Control: shuffled time.** The same search with exposure times shuffled inside each block was run with 11 seeds and gives 0, 1, 1, 0, 3, 7, 1, 8, 2, 3, 1 tracks. 14 of those 27 are slow objects (about 0.8″/h) that survive the shuffle; all 14 are in rpinho1's list. The other 13 are chance: 1.2 per run, each with 8-9 detections in one block. The real data give 188.
- **Control: direction.** All 187 confirmed tracks move toward position angles 9°-134°. None moves west, though the search had no preferred direction.
- **Known asteroids recovered blind.** Of 46 known asteroids predicted on a detector and moving slower than 30″/h, 45 were found, down to V = 24.1 (median offset 0.07″).
- **Pixels.** Each track was measured on difference images at the predicted position. 187 of 188 pass the rule (stacked signal at least 5σ, at least two epochs above 2σ). The one failure, K0182, is a diffraction spike. The same measurement on empty sky passes for 2 of 1,498 control tracks. After the first run the rule's cosmic-ray clip was revised twice and 13 marginal tracks were given more exposures (`README.md`); 7 of the 13 are among the 42 (K0001, K0023, K0115, K0132, K0147, K0176, K0181).
- **Prediction test.** In exposures where the catalogue did not detect the object, the track alone says where to look. All 124 unmatched objects with two or more such exposures show flux there above 3σ, including 38 of the 42 (`prediction_test_42.csv`).
- **Independent release.** rpinho1's list of 176 objects, made from the same catalogues, matches 141 of the 187 tracks: 50 known and 91 unmatched (`crossmatch_hf.csv`). It labels two of our known matches, K0058 (2021 RB235) and K0101 (2021 QS12), as uncatalogued.
- **Other lists.** K0006, one of the 91, is also the "fast find" of Meneguzzo (Zenodo 10.5281/zenodo.25025693, version 1, created 2026-12-09 23:02 UTC: after rpinho1's release, before this entry), who reports sending positions to the Minor Planet Center on 2026-12-09. We compared the text of version 2 (10.5281/zenodo.25047554), which has the same abstract. No object of 9 lists sits on any of the 42; the nearest position is 9″ away. Extrapolating each track over the whole stare to list objects with the same motion (183 pairs) gives none closer than 82″ (`xlists_match.csv`).

## Measured

- **The 42:** 8-99 detections (median 19), arcs 0.8-13.8 h (median 2.0), motion 4.8-23.0″/h, AB 23.6-26.2 (median 25.4). Listed in `only_here.csv`.
- **The 91:** median 71 detections, median arc 13.4 h, AB 22.3-26.4 (median 24.7).
- **Fit scatter:** median 0.09″ for polynomial fits of degree 1 to 3, by arc length. A straight line gives 0.23″, because long arcs curve. K0049 has the largest scatter (0.30″) and one detection 2.0″ off its track.
- **Catalogue fluxes of movers are too low.** Difference-image flux over catalogue flux is 1.2 for trails under 5 px and 6.5 above 20 px.

## Inferred

- **Predicted V** of the 133 unmatched objects: 22.4-26.6 (median 25.2; the 42 alone: median 25.6), from V - AB of the matched asteroids (scatter about 0.2 mag).
- **Size (assumption).** At the median distance of the matched objects (2.63 au from the Sun), V = 25.2 means H = 20.5, about 272 m across for albedo 0.15. A 14-hour arc gives no distance.
- **Sky density.** 187 movers in 0.281 deg² is about 670 per deg², at solar elongation 113°. Completeness was not measured.

## Confidence

- **That the tracks are real movers:** high for tracks with many detections. The shuffled runs predict about one chance track of 8-9 detections among the 188. 4 of the 42 (K0001, K0004, K0115, K0148) have 9 or fewer detections and rest on the pixel check. 13 unmatched tracks have 13 or fewer detections in a single block, and all are among the 42.
- **Weakest track:** K0004 (9 detections over 0.77 h, pixel signal 5.8σ in 3 epochs). It is one of 4 of the 42 not covered by the prediction test (one such exposure, 3.9σ); the others are K0007, K0052, K0056.
- **"In no other list" is not "new".** Lost objects with arcs of a few days cannot be excluded by position; two (2018 BM128, 2014 HM323) could be on the field.

## Left out

- **Fast movers.** Above about 30″/h the search mostly fails: 1 of 6 known asteroids at 30-45″/h was linked. It also missed two movers in rpinho1's list, ROMAN-1083E-097 (22.4″/h) and -098 (23.3″/h); our pixel check shows -097 but not, by our rule, -098 (`hf_fast_pixcheck.csv`).
- **Movers refused by the acceptance rule.** 26 of 287 sampled refused tracklets pass the pixel rule, so roughly 100 real tracklets are not in the catalogue.
- **Slow movers.** Anything slower than about 1″/h is removed with the stationary sources.
- No report to the Minor Planet Center has been made.

## Reproduce

`verify.py` checks the numbers on this page against the attached files. `README.md` gives the pipeline order. Rotation periods for some of these tracks are in skydex.org/roman-ecliptic-stare-rotation.

## Corrections

- 2026-12-10 (twice): added the MPC Isolated Tracklet File and MPChecker checks and K0087's Pan-STARRS detection; fixed a placeholder and two statements.
- 2026-12-12: acknowledged rpinho1's earlier release and added a pixel check of its two fast movers.
- 2026-12-14: after an audit with an independent reviewer, the headline, claim and count now say 42 candidates in no other list plus 91 independent recoveries, in place of "133 candidates". Also corrected: the shuffled-time control was too optimistic (three runs gave 0, 1, 1 tracks; 11 runs give 1.2 chance tracks per run); the fit scatter is for curved fits; solar elongation is 113°, not 114°; the direction range no longer includes the rejected K0182; the sky density uses 0.281 deg² (about 670 per deg², was 665). Added: the comparison with 9 other lists, Meneguzzo's report of K0006 (after rpinho1's release, before this entry), K0049's stray detection, the weakest track and `verify.py`. Text shortened.
