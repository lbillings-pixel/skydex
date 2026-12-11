---
id: euclid-roman-edfn-white-dwarf-candidates
name: "12 faint white-dwarf candidates from Euclid DR1 deep-field and Roman astrometry (EDF-N)"
batch_count: 12
short_description: "Twelve faint blue stars with measured motions near the north ecliptic pole: white-dwarf candidates ~500 pc away"
claim: "In two Euclid Deep Field North tiles (0.31 deg2), Euclid DR1's 26 epochs plus Roman commissioning images give proper motions for 163 point sources (85 without a Gaia DR3 or DR4 proper motion); 12 blue movers at VIS 21.6-25.0 are white-dwarf candidates: no Gaia counterpart, motion confirmed for 8 of them by Legacy Surveys positions from about 2018 (6.7 years before Euclid), and a stacked parallax of +1.9 +- 0.6 mas."
claim_type: new discovery
kind: white-dwarf-candidates-proper-motion
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-10'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 30
  survey: auto
  blink_surveys: []
  scale_label: '30" across; centred on candidate 2, the fastest (RA 268.81022, Dec +64.67833), position at the Euclid epoch ~2024.6'
coords:
  ra_deg: 268.810215
  dec_deg: 64.678330
  epoch_mjd: 60544.1
identifiers:
  - "Euclid DR1 MER tiles 102158272 and 102158273 (Euclid Deep Field North)"
  - "Roman WFI commissioning program 1042"
summary_rows:
  - label: movers
    value: "163 (73 with Gaia DR3 PM, 85 with no Gaia PM)"
    dim: "point sources, |PM|/sigma >= 5, motion also seen in Euclid alone"
  - label: WD candidates
    value: "12 (VIS 21.6-25.0)"
    dim: "VIS-J < 0.5; tiers: 2 strict, 7 probable, 3 blue only"
  - label: earlier epoch
    value: "8/12 confirmed"
    dim: "Legacy Surveys DR9 (~2018) offset along -PM > 3 sigma; offset / predicted 0.89 (red validation 1.01)"
  - label: stacked parallax
    value: "+1.88 +- 0.64 mas"
    dim: "12 candidates; matched controls -0.21 (sd 0.40); Euclid alone +1.92"
  - label: Gaia check
    value: "73/73 agree within 3 sigma (DR3)"
    dim: "DR4: 5 more agree; ours - DR3: median -0.9, +0.4 mas/yr; max |diff| 9.2"
  - label: false positives
    value: "11/20641 galaxies, 0/30 AGN"
    dim: "zero-motion controls, same rule (0/1653 galaxies at VIS < 23); Gaia stars made stationary: 0/1607"
  - label: fast movers
    value: "none found > 0.2\"/yr"
    dim: "0.225 deg2; in-area recall at >= 0.3\"/yr 0.66 / 0.39 (two tiles)"
viewer_data:
  export_pill: "Euclid DR1 + Roman · EDF-N · 12 faint white-dwarf candidates · stacked parallax +1.9 +- 0.6 mas"
  plot:
    mode: scatter
    x_label: "Euclid VIS - J_E colour (AB mag)"
    y_label: "Reduced proper motion H_VIS = VIS + 5 log10(PM / 1\"/yr) + 5"
    invert_y: true
    legend_pos: bottom-left
    annotations:
      - x: -0.225
        y: 20.12
        text: "candidate 2 (cutout)"
        align: left
        color: '#b91c1c'
    series:
      - label: "Normal Gaia stars (parallax/error > 5, M_G < 10; unsaturated, VIS-J consistent with BP-RP)"
        color: '#9ca3af'
        style: points
        points:
          - [1.136, 14.21]
          - [0.98, 10.59]
          - [0.923, 12.45]
          - [1.134, 11.26]
          - [1.363, 14.17]
          - [0.94, 12.55]
          - [0.684, 14.3]
          - [1.258, 11.04]
          - [1.369, 11.85]
          - [1.788, 16.29]
          - [1.089, 14.42]
          - [1.519, 14.57]
          - [1.433, 10.91]
          - [1.152, 12.77]
          - [1.319, 12.82]
          - [1.122, 12.14]
          - [1.116, 14.51]
          - [1.034, 15.37]
          - [1.637, 13.34]
          - [1.368, 15.3]
          - [1.189, 15.07]
          - [1.425, 16.07]
          - [1.179, 11.95]
          - [1.03, 12.64]
          - [1.626, 13.23]
          - [0.913, 13.44]
          - [1.378, 11.17]
          - [1.226, 15.2]
          - [1.511, 15.64]
          - [1.397, 12.15]
          - [0.932, 13.54]
          - [1.224, 12.71]
          - [1.484, 12.26]
          - [1.391, 12.27]
          - [1.485, 14.89]
          - [0.994, 12.87]
          - [0.656, 12.69]
          - [1.331, 14.87]
          - [1.348, 11.92]
          - [1.104, 13.91]
          - [1.015, 13.36]
          - [0.423, 11.55]
          - [1.166, 14.46]
          - [1.488, 12.83]
          - [1.306, 13.44]
          - [1.577, 8.45]
          - [1.671, 14.56]
          - [1.196, 15.16]
      - label: "Our movers matching Gaia DR3 (our PM)"
        color: '#2563eb'
        style: points
        points:
          - [1.647, 19.07, 0.11]
          - [1.724, 18.81, 0.13]
          - [1.327, 17.34, 0.24]
          - [2.135, 18.41, 0.17]
          - [1.612, 16.39, 0.18]
          - [1.776, 18.66, 0.17]
          - [0.787, 17.25, 0.17]
          - [1.368, 18.37, 0.18]
          - [1.433, 16.3, 0.24]
          - [1.669, 16.58, 0.23]
          - [1.046, 17.85, 0.21]
          - [1.686, 17.49, 0.21]
          - [1.011, 15.78, 0.24]
          - [1.517, 16.6, 0.22]
          - [1.577, 17.07, 0.23]
          - [1.472, 16.42, 0.23]
          - [1.913, 16.75, 0.24]
          - [1.275, 15.74, 0.3]
          - [1.482, 15.85, 0.26]
          - [1.382, 16.57, 0.26]
          - [1.478, 15.96, 0.34]
          - [1.223, 15.57, 0.26]
          - [1.481, 15.48, 0.26]
          - [1.536, 16.57, 0.26]
          - [0.348, 17.01, 0.32]
          - [1.528, 16.17, 0.31]
          - [1.733, 16.23, 0.34]
          - [1.604, 17.0, 0.27]
          - [1.883, 16.97, 0.33]
          - [1.774, 17.27, 0.29]
          - [1.542, 16.35, 0.42]
          - [1.574, 16.71, 0.39]
          - [2.191, 18.42, 0.12]
          - [1.55, 18.97, 0.17]
          - [2.109, 17.52, 0.19]
          - [1.466, 18.05, 0.21]
          - [1.52, 16.45, 0.24]
          - [0.978, 17.49, 0.23]
          - [1.546, 17.16, 0.22]
          - [0.83, 15.9, 0.24]
          - [1.386, 15.51, 0.25]
          - [1.821, 16.95, 0.27]
          - [1.635, 16.74, 0.27]
          - [1.748, 16.23, 0.33]
          - [1.795, 17.46, 0.35]
          - [1.466, 15.21, 0.32]
          - [1.592, 15.7, 0.34]
          - [1.496, 17.03, 0.37]
          - [1.19, 14.99, 0.34]
          - [1.513, 16.0, 0.4]
          - [0.766, 16.43, 0.39]
          - [1.269, 16.66, 0.36]
          - [1.375, 15.89, 0.38]
          - [1.369, 16.02, 0.38]
          - [2.021, 17.14, 0.38]
          - [1.531, 16.11, 0.38]
          - [1.802, 16.81, 0.39]
          - [1.04, 15.09, 0.43]
      - label: "Our movers without Gaia DR3 PM (not among the 12)"
        color: '#0f766e'
        style: points
        points:
          - [1.287, 20.86, 0.1]
          - [0.94, 19.92, 0.11]
          - [2.066, 19.74, 0.17]
          - [1.576, 19.19, 0.19]
          - [1.162, 20.5, 0.23]
          - [1.802, 20.52, 0.27]
          - [2.474, 19.72, 0.25]
          - [1.751, 19.22, 0.26]
          - [1.455, 19.32, 0.22]
          - [1.296, 20.52, 0.22]
          - [1.948, 19.64, 0.31]
          - [1.707, 18.75, 0.25]
          - [1.08, 19.61, 0.24]
          - [1.091, 20.0, 0.25]
          - [2.754, 20.54, 0.34]
          - [1.317, 21.05, 0.3]
          - [0.907, 18.69, 0.26]
          - [1.788, 17.99, 0.27]
          - [0.993, 17.95, 0.27]
          - [1.199, 21.23, 0.3]
          - [1.107, 18.6, 0.27]
          - [2.224, 18.98, 0.28]
          - [1.608, 17.83, 0.28]
          - [1.758, 21.18, 0.38]
          - [2.738, 18.71, 0.35]
          - [1.012, 18.0, 0.3]
          - [2.319, 21.29, 0.37]
          - [1.42, 19.17, 0.31]
          - [1.789, 18.26, 0.32]
          - [1.019, 20.68, 0.35]
          - [0.839, 18.52, 0.38]
          - [1.212, 19.78, 0.35]
          - [1.913, 18.43, 0.41]
          - [1.508, 18.21, 0.37]
          - [1.004, 17.68, 0.41]
          - [1.645, 18.19, 0.36]
          - [1.013, 18.9, 0.43]
          - [1.287, 18.43, 0.36]
          - [1.888, 17.75, 0.37]
          - [2.047, 19.09, 0.4]
          - [2.056, 19.38, 0.39]
          - [1.649, 18.13, 0.43]
          - [1.323, 17.79, 0.39]
          - [0.958, 17.44, 0.41]
          - [1.066, 17.79, 0.41]
          - [1.323, 17.87, 0.43]
          - [1.627, 17.53, 0.43]
          - [1.104, 19.28, 0.19]
          - [2.717, 22.35, 0.18]
          - [0.954, 19.64, 0.21]
          - [2.174, 18.69, 0.19]
          - [2.136, 20.0, 0.21]
          - [1.782, 18.62, 0.21]
          - [1.88, 18.28, 0.23]
          - [1.848, 22.17, 0.31]
          - [1.872, 19.86, 0.26]
          - [1.49, 19.72, 0.27]
          - [0.87, 18.27, 0.31]
          - [2.186, 21.47, 0.29]
          - [1.06, 18.79, 0.31]
          - [0.967, 18.99, 0.27]
          - [1.64, 18.98, 0.3]
          - [1.823, 19.31, 0.35]
          - [1.497, 18.89, 0.3]
          - [1.956, 17.99, 0.32]
          - [1.298, 17.75, 0.34]
          - [0.735, 17.83, 0.36]
          - [1.409, 18.06, 0.34]
          - [1.437, 17.37, 0.34]
          - [1.684, 18.36, 0.37]
          - [1.041, 20.34, 0.37]
          - [0.814, 18.7, 0.35]
          - [1.871, 20.58, 0.37]
          - [1.707, 19.11, 0.39]
          - [2.003, 18.24, 0.41]
          - [1.206, 18.17, 0.38]
          - [1.28, 17.71, 0.4]
          - [1.466, 18.04, 0.41]
      - label: "12 white-dwarf candidates (VIS 21.6-25.0, no Gaia source)"
        color: '#b91c1c'
        style: points
        points:
          - [-0.555, 19.01, 0.3]
          - [-0.225, 20.12, 0.15]
          - [-0.185, 19.07, 0.29]
          - [0.223, 20.37, 0.21]
          - [0.188, 20.9, 0.15]
          - [-0.315, 19.25, 0.34]
          - [0.239, 20.72, 0.18]
          - [-0.265, 19.87, 0.3]
          - [-0.596, 21.0, 0.18]
          - [0.325, 20.34, 0.32]
          - [0.307, 22.01, 0.26]
          - [0.025, 21.99, 0.32]
reproduce:
  command: "sh tools/run_pilot.sh <ecat_dir> <caldir> <ra0> <dec0>; python -I tools/eu_std2.py <caldir>; sh tools/eu_entry_outputs.sh; python -I tools/eu_entry.py <repo_root>   # from a folder holding tools/ (these scripts) and eu/ (inputs); see data_inputs"
  files:
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/catalog.csv
      label: "All 163 selected movers: positions, proper motions (full and Euclid-only), photometry, Gaia/CatWISE matches, WD flags"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/PLAN.md
      label: "Pre-registered plan and dated amendments (which rules came after inspection is stated)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_tiles.py
      label: "Euclid tiles near a position and their per-stack catalogues with epochs"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_ecat.py
      label: "Download Euclid per-stack catalogues, keep 38 columns"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_rcat.py
      label: "Roman L4 catalogue columns by HTTP range"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_cal.py
      label: "Galaxy-defined frame: Euclid stack and Roman frame registration"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_pm.py
      label: "Clustering, error model, pairing, linear fits"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_plx.py
      label: "Five-parameter fits (position, PM, parallax), full and Euclid-only"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_gaia.py
      label: "Gaia DR3 comparison"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_hpm.py
      label: "High-motion branch: velocity-space vote"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_select.py
      label: "High-motion selection rule"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_inject.py
      label: "Synthetic movers from real point sources"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_recall.py
      label: "High-motion recall (overall and in-area)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_recall_std.py
      label: "Standard-branch recall"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_std2.py
      label: "Standard-branch rule, controls"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_char.py
      label: "Gaia/CatWISE matches, colours, RPM"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_wd.py
      label: "White-dwarf tests: blue control, bound test"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_agn.py
      label: "WISE-AGN zero-motion control"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_area.py
      label: "Effective areas"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_flagtest.py
      label: "Roman pixel-flag astrometry test"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_checks.py
      label: "Parallax zero-point vs colour, RPM envelope, Euclid-only counts"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_plxtests.py
      label: "Parallax stack robustness and matched null"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_plxscale.py
      label: "Parallax scale against nearby Gaia stars"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_gaianull.py
      label: "Stellar false-positive test (Gaia PM subtracted)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_wdctl.py
      label: "Gaia white dwarfs in the area (positive-control attempt)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_brightout.py
      label: "PM outlier rate vs Gaia by magnitude"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_gaia4.py
      label: "Gaia DR4 check of all movers"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_nbr.py
      label: "Close-neighbour check"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_split.py
      label: "Split-cluster test for a Roman neighbour"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_ls.py
      label: "Independent earlier epoch: Legacy Surveys DR9 positions"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_envelope.py
      label: "Normal-star RPM envelope with colour-consistency cut"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_plxsub.py
      label: "Parallax stack of LS-confirmed candidates"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_spec.py
      label: "DESI DR1 and SDSS spectra at the 12 candidates"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_hdr.py
      label: "Euclid stack headers (dates, inputs)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_overlap.py
      label: "Roman fields inside Euclid tiles"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_floordiag.py
      label: "Blind-test miss diagnostic"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_ned.py
      label: "NED cone searches (coordinates only)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_dedupe.py
      label: "Tile overlap check"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_blue.py
      label: "The 12 candidates' list"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_cds.py
      label: "SIMBAD and VizieR all-catalogue cones (CfA mirrors, coordinates only)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_cds2.py
      label: "Targeted VizieR cones: white-dwarf and ultracool-dwarf catalogues"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_cds_tables.py
      label: "Per-candidate rows of the catalogues that bear on the claim (Cosmic DAWN, Euclid SED fits, PS1, LS DR8)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/pf_ucd.py
      label: "Targeted VizieR cones with a positive control per object table (the 2026-12-11 rerun; same script as in the PFAC T-dwarf entry)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_kepler21_full.py
      label: "Kepler et al. 2021 matched whole (its VizieR positions come from rounded l, b)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/run_pilot.sh
      label: "Per-tile driver"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_entry_outputs.sh
      label: "Re-runs every quoted check"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_entry.py
      label: "Builds this page"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/area_cal.txt
      label: "Output: area_cal.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/area_cal273.txt
      label: "Output: area_cal273.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/blue.txt
      label: "Output: blue.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/brightout.txt
      label: "Output: brightout.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/cds_check.txt
      label: "Output: cds_check.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/cds_tables.txt
      label: "Output: cds_tables.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/cds_targeted.txt
      label: "Output: cds_targeted.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/cds_targeted_v2.txt
      label: "Output: cds_targeted_v2.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/checks.txt
      label: "Output: checks.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/dedupe.txt
      label: "Output: dedupe.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/envelope.txt
      label: "Output: envelope.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/floordiag.txt
      label: "Output: floordiag.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/gaia4.txt
      label: "Output: gaia4.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/gaianull.txt
      label: "Output: gaianull.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/hpm_recall_cal.txt
      label: "Output: hpm_recall_cal.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/hpm_recall_cal273.txt
      label: "Output: hpm_recall_cal273.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/hpm_recall_dropout_cal.txt
      label: "Output: hpm_recall_dropout_cal.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/hpm_select_cal.txt
      label: "Output: hpm_select_cal.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/hpm_select_cal273.txt
      label: "Output: hpm_select_cal273.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/kepler21_full.txt
      label: "Output: kepler21_full.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/ls.txt
      label: "Output: ls.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/nbr.txt
      label: "Output: nbr.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/ned.txt
      label: "Output: ned.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/plxscale.txt
      label: "Output: plxscale.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/plxsub.txt
      label: "Output: plxsub.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/plxtests.txt
      label: "Output: plxtests.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/spec.txt
      label: "Output: spec.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/split_c7.txt
      label: "Output: split_c7.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/std2_cal.txt
      label: "Output: std2_cal.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/std2_cal273.txt
      label: "Output: std2_cal273.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/std_recall_cal.txt
      label: "Output: std_recall_cal.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/wd_cal.txt
      label: "Output: wd_cal.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/wd_cal273.txt
      label: "Output: wd_cal273.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/wdctl.txt
      label: "Output: wdctl.txt"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/calib_cal_log.txt
      label: "Output: calib_cal.log"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/chain_cal_log.txt
      label: "Output: chain_cal.log"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/chain_cal273_log.txt
      label: "Output: chain_cal273.log"
  repo: null
  data_inputs: "Euclid DR1 MER per-stack FINAL-CAT catalogues and product XMLs (epochs) for tiles 102158272 and 102158273 from the IRSA open-data bucket (https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/catalogs/MER_FINAL_CATALOG/); Roman WFI program 1042 L4 per-exposure catalogues from the STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1042/L4/), 29 columns read by HTTP range; Gaia DR3 (ESA archive TAP, 0.75 deg cone); CatWISE2020 (IRSA TAP). About 1.5 GB of catalogue columns, not kept in the repo."
credit:
  observed_by: "ESA Euclid (VIS and NISP, DR1 deep-field stacks, 2023-09 to 2025-05); NASA Nancy Grace Roman Space Telescope WFI, commissioning program 1042 (2026-10-24 to 2026-12-06)"
  measured_by: "Euclid MER and Roman SOC pipelines (catalogues); cross-epoch astrometric calibration, proper motions, parallaxes, controls, injections and selection by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Euclid DR1 (Euclid Deep Field North) + Roman WFI commissioning program 1042"
  release: "Euclid DR1 as served by IRSA on 2026-12-10; Roman public files as served on 2026-12-10"
  usage_rules: "Both public with no proprietary period. Roman commissioning catalogues are not tuned for flight data (STScI)."
known_check:
  date: "2026-12-10"
  sources:
    - "Gaia DR3 (all sources, any astrometric solution): no source within 1\" of any of the 12 candidates; 73 of the 163 movers have Gaia proper motions and all agree with ours"
    - "Gaia DR4 (ESA archive, gaia_source, cones of 0.45 deg; our positions moved to the DR4 epoch with our proper motions): none of the 12 candidates within 1\"; 79 movers have a DR4 proper motion and 78 agree; the exception is a VIS 22.5 mover whose DR4 match is a G 19.5 neighbour 0.92\" away (flagged); 5 movers without a DR3 proper motion have their own in DR4, all agreeing (largest difference 5.3 mas/yr; DR4 marks their astrometry unreliable)"
    - "Spectroscopy, DESI DR1 (NOIRLab Data Lab) and SDSS DR18 (SkyServer): 3868 DESI spectra in the field (GALAXY 2392, STAR 1325, QSO 151) and 0 SDSS spectra; 0 within 2\" of the 12 candidates"
    - "NED TAP (IPAC; service checked: 11694 objects in the 0.4 deg field): 0 objects within 3\" of the 12 candidates"
    - "CatWISE2020 (IRSA): 1 of the 12 candidates has a CatWISE source within 2\""
    - "Euclid DR1 photo-z / spectroscopy (PHZ, SPE products): none exist for these tiles"
    - "Legacy Surveys DR9 north (NOIRLab Data Lab TAP): used as an independent earlier epoch (Evidence), not as a list of known objects"
    - "Literature (web search, 2026-12-10; ADS not queried): no paper found on proper motions or parallaxes from Euclid deep-field multi-epoch catalogues or from Euclid + Roman. Nearest: Euclid Q1 ultracool dwarfs in the deep fields (Euclid + AllWISE proper motions; arXiv:2503.22559), the Euclid DR1 search for companions to Gaia-selected white dwarfs (arXiv:2611.36036), a proposal for a second Euclid epoch (arXiv:2510.23694)"
    - "SIMBAD (CfA mirror, TAP; checked 2026-12-10, after publication, because the CDS hosts were down): no object within 5\" of any of the 12 candidates"
    - "VizieR, all-catalogue cone of 2\" (CfA mirror): photometric catalogues (Euclid DR1 MER and EDF-N source lists, Legacy Surveys DR8, BASS DR3, SDSS, Pan-STARRS DR2) and three listings that bear on the claim (cds_check.txt, cds_tables.txt): (a) 8 of the 12 (#1, #3, #4, #5, #6, #7, #8, #10) are in the galaxy sample of the Cosmic DAWN stellar-mass-function paper (A&A 708, A104; J/A+A/708/A104), which keeps a source only if galaxy templates fit it better than its stellar templates (Pickles main-sequence stars, the four hot DA standards of Bohlin et al. 1995, brown dwarfs); the other 4 are in its table but not its sample (the table gives no reason per object); (b) 6 of the 12 have galaxy+AGN template fits in a Euclid SED table (J/A+A/712/A182; not limited to X-ray sources); (c) candidate 1 is a Legacy Surveys blue-horizontal-branch candidate in Amarante et al. 2024 (J/A+A/690/A166, 0.20\", P_BHB 0.23), which would put it at ~150 kpc, impossible with its 30 mas/yr motion. No spectral class or spectroscopic redshift for any of the 12"
    - "VizieR, targeted 5\" cones (the all-catalogue cone has missed tables before), rerun on 2026-12-11 with a positive control for each object table (the same cone at the table's own first row must return that row) and with every reply required to echo its query position (cds_targeted_v2.txt; the first run, cds_targeted.txt, had no controls and saved no raw replies): Gentile Fusillo et al. 2019 and 2021 Gaia white dwarfs, Kepler et al. 2016 SDSS white dwarfs, Kleinman et al. 2013 SDSS DR7 white dwarfs, Best et al. 2018 PS1 ultracool dwarfs, Skrzypek et al. 2016 UKIDSS brown dwarfs, Carnero Rosell et al. 2019 DES ultracool dwarfs: no row; the BHB list above returns its row. The 12 move at most 53 mas/yr (Measured), less than 1.5\" since SDSS began imaging in 1998. Kepler et al. 2021 SDSS white dwarfs: VizieR derives this table's positions from Galactic l, b rounded to 0.1 deg, so a 5\" cone cannot test it; matched whole instead (2410 rows, positions parsed from their SDSS names): no row within 24.6 deg of any candidate (kepler21_full.txt)"
  result: "No catalogue identifies any of the 12 as a known star or white dwarf, and none has a spectrum. One SED-based classification pulls against the claim: the Cosmic DAWN fit prefers galaxy templates for 8 of the 12 (see Confidence). Candidate 1's BHB-candidate listing is ruled out by its proper motion"
reported_to: "not yet"
---

## Evidence

**Data and method.** Euclid DR1 gives 26 independent catalogue stacks of tile 102158272 and 26 of tile 102158273 (16 single-visit and 10 deep stacks each; no observation is shared between stacks), spread over 2023-09 to 2025-05. Roman program 1042 imaged the same sky in F062/F146/F184 between 2026-10-24 and 2026-12-06. Every Euclid stack and every Roman exposure x detector is re-registered onto one frame defined by compact galaxies (polynomial fits; median galaxy residual 11-12 mas per Euclid stack, 17.2-17.4 mas per Roman frame (median)), so proper motions are relative to galaxies, i.e. absolute. Each object gets a five-parameter fit (position, proper motion, parallax; the field is 2 deg from the ecliptic pole, so parallax traces a near-circle) to all Euclid epochs plus the mean Roman position, and a separate fit to Euclid alone.

**Selection rule** (written before the second tile was processed; see PLAN.md): Euclid point-like (point_like_prob > 0.5), detected in VIS in >= 80% of epochs, compact in Roman, no Roman neighbour within 1"; |PM| >= 5 sigma_eff with sigma_eff = sqrt((k sigma)^2 + (3 mas/yr)^2) and k = 1.31/1.32 from Gaia stars; |PM| >= 3x the galaxy PM scatter at that magnitude; >= 2 Roman nights; the Euclid-only fit must show the motion at >= 3 sigma and agree within 3 sigma; reduced chi2 < 3.

**Known-object test.** Gaia DR3 stars at G 18-21 (1377 matches over the two tiles): our proper motions agree with Gaia's to 2.0-3.1 mas/yr per axis, with median offsets of -1.4 to +0.4 mas/yr per axis and magnitude bin (on tile 102158272 the same offset appears for WISE-selected AGN, so it is a point-source systematic in our frame, not Gaia's). 73 of the 73 selected movers that have Gaia DR3 proper motions agree within 3 sigma per axis (sigma_eff and Gaia's errors; largest 2.2 sigma): median ours - Gaia -0.9, +0.4 mas/yr, scatter 2.4, 2.5, largest difference 9.2 mas/yr. Gaia DR4 adds 5 movers that had no DR3 proper motion (G ~21); all agree with ours (largest difference 5.3 mas/yr; gaia4.txt). There is no faint white dwarf with a Gaia proper motion to test on: the only Gaia white dwarf in the area (Gaia DR3 1440758225532172032, G 17.34, BP-RP -0.04) is in Euclid VIS's saturation regime (VIS 17.80); its fit is poor (reduced chi2 53; our PM 14.1 against Gaia's 10.1 mas/yr) and the rule rejects it (wdctl.txt). More generally, up to 3.9% of Gaia stars per magnitude bin at VIS 17-21 lie more than 4 sigma_eff from Gaia (brightout.txt); the next test asks whether such outliers can pass the rule.

**Independent earlier epoch (Legacy Surveys DR9 north).** BASS/MzLS images give positions at a mean epoch of about 2017.9 (catalogue mjd_min-mjd_max midpoints; median span 1.0 yr), 6.7 years before our Euclid reference epoch; for these faint, non-Gaia sources they are fitted independently of Gaia. After removing the median offset of 2280 slow, non-selected, non-Gaia point sources (+11, +6 mas), their scatter per axis is 21-41 mas at VIS 21-23 and 64-66 at VIS 23-24 (ls.txt). Each mover's offset is projected onto its own motion: a real mover sits behind by |PM| x (years between the epochs). Validation on the 69 matched red movers without Gaia: 62 are displaced along -PM by more than 3 sigma, none sideways by more than 3 sigma, and the measured offset is 1.01 (robust scatter 0.16) of the predicted one, so the amplitude of our proper motions is right. The 12 candidates: 8 at more than 3 sigma (offsets 153-296 mas; 0.76-1.20 of the predicted offset), 1 more in the right direction at 2.9 sigma; 3 cannot be tested (#6: blended in LS (EXP source, r 21.60, 0.64" away); #11: not detected in LS; #12: LS match is another source 1.06" away). Over the 9 measurable candidates the measured offset is 0.89 (robust scatter 0.11) of the predicted one, about 2 sigma below the red movers' value; we do not know why (band-dependent LS epochs, or our blue-star proper motions about 10% high, which would raise M_min by about 0.2 mag). This test was added after the rule was frozen; it has no tuned parameters (1.5" match radius, compact LS types).

**Stellar false-positive test.** Subtracting each Gaia star's proper motion from ours turns 1607 Gaia-matched targets (VIS 16-24, mostly 17-21) into stationary point sources carrying our real point-source errors. 25 of them exceed 5 sigma_eff on the raw residual; 0 pass the full rule (95% upper limit 0.19%; gaianull.txt). The chi2 and Euclid-only cuts remove the tail.

**Close neighbours.** The rule excludes targets with a Roman neighbour within 1". Among faint targets (VIS 21-25.5), those with a brighter Roman neighbour 1.0-1.5" away are selected at 2/38 against 76/4349 without one within 2" (nbr.txt): too few to call, so the 2 selected movers with such a neighbour are flagged in catalog.csv, not removed. One of them is candidate 12 below.

**Zero-motion controls through the identical rule.** Galaxies: 11 of 20641 selected (0 of 1653 at VIS < 23). WISE-colour AGN matched to point-like objects: 0 of 30 (too few for a rate). Non-selected blue point sources (mostly quasars): their PM/sigma_eff core width (MAD) is 0.32-1.22 per axis and VIS bin (wd_*.txt), so sigma_eff is conservative for faint blue sources.

**Recall (injections through the whole pipeline).** Real stationary point sources were given synthetic motions and re-clustered, re-paired and re-fitted. Standard branch, tiles 102158272 / 102158273: 0.90 / 0.84 at 30-50 mas/yr, 0.93 / 0.89 at 50-80, 0.88 / 0.86 at 120-200; lower at the edges: 0.52 / 0.64 at 20-30 and 0.44 / 0.33 at 200-300 (Roman-Euclid pairing radius), 0 above 300 (the high-motion branch covers those).

**Blind test.** Tile 102158272 was analysed first and its rule was tuned after inspection; the rule was then frozen with predicted counts and run once on tile 102158273 (no objects in common: 0 within 2"). Outcome: high-motion survivors 0 (predicted 0); selected 67 against ~42 predicted (PLAN.md; a miss, outside 2 sigma; the galaxy PM floor at VIS < 21 rests on fewer than 30 bright galaxies per tile, and with tile 102158272's floor the count is 48; all 33 of its selections with Gaia PMs agree with Gaia, so the excess is real movers); blue movers 5 against ~4.4; strict white-dwarf tier 0 against ~0.8; parallax excess positive, as required.

**Why the 12 blue movers are white-dwarf candidates.**
1. Colour and motion: VIS-J < 0.5 corresponds to Gaia BP-RP below about 1.1 (unsaturated Gaia stars measured in our photometry; envelope.txt). At the 3-sigma lower limit of each proper motion, a star brighter than M_VIS 8 would need more than 600 km/s across the sky for 9 of the 12 (column M_min; reduced proper motions H_VIS 19.0-22.0). Main-sequence stars and subdwarfs this blue are brighter than that (judgment: roughly M_VIS 4-7); the other 3 rest on test 2. We could not build an empirical normal-star envelope in our own photometry at these colours: 262 of the 263 blue Gaia reference stars are saturated in VIS, and their colours are unreliable.
2. Parallax: individual parallaxes are too noisy (+-1.8 to 3.3 mas), but the stack is not. Our parallax zero-point depends on colour (Gaia stars, ours - Gaia: -1.0 to +0.5: -1.39 mas (n 235); +0.5 to +0.8: -0.94 mas (n 112); +0.8 to +1.0: +0.03 mas (n 102); +1.0 to +1.5: +1.47 mas (n 397); +1.5 to +2.0: +3.06 mas (n 177); +2.0 to +4.0: +3.63 mas (n 23)), probably a chromatic centroid shift in the broad VIS band that turns with the spacecraft roll over the year. With the zero-point from blue Gaia stars, the 12 stack to +1.88 +- 0.64 mas (+1.84 with a piecewise zero-point; +2.63 with a linear one that over-corrects the bluest controls, so not used). 20,000 random 12-object subsets of the non-selected blue point sources, matched in VIS, give -0.21 +- 0.40 and none reaches the candidates' value. Euclid alone gives +1.92 +- 0.63 for the candidates and -0.26 +- 0.12 for the controls. Per tile: +1.84 +- 0.73 (102158272, n 9) and +2.02 +- 1.33 (102158273, blind, n 3). The 8 candidates whose motion the Legacy Surveys confirm stack to +2.32 +- 0.79 mas on their own (plxsub.txt). Injected movers show no parallax gain from being selected (+0.59 +- 0.17 selected vs +0.82 +- 0.22 not selected). The parallax scale is right where it can be checked: for 54 unsaturated Gaia stars at 1.0-5.9 mas, ours (colour-corrected) = 1.15 +- 0.20 x Gaia -0.50 +- 0.49 mas (plxscale.txt); those stars are all red (VIS-J +0.8..+2.2), so the scale for blue stars is assumed, not tested.
3. Real motion, independently: 8 of the 12 sit in the Legacy Surveys where their measured motion predicts (next paragraph); quasars and galaxies would not move.
4. Not quasars or galaxies: all are point-like in Euclid and compact in Roman; no NED object within 3" (NED lists 11694 objects in the field); no Gaia DR3 or DR4 source.

## Measured

The 12 candidates (positions at the Euclid epoch ~2024.6; proper motions are tangent-plane components in mas/yr, close to (pmra*, pmdec) within 0.5 deg of the tile centre; sigma_eff per axis; Euclid-only = |PM| from Euclid epochs alone):

| # | RA | Dec | tile | VIS | J_E | H_E | VIS-J | PM_x | PM_y | sigma_eff | Euclid-only | H_VIS | M_min | tier | Legacy Surveys offset along -PM | note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 267.799439 | +64.355347 | 102158272 | 21.60 | 22.15 | 22.54 | -0.55 | -19.5 | +23.3 | 4.2 | 30.6 | 19.0 | 7.4 | blue | +198 mas (7.1 sigma), 0.97 x predicted |  |
| 2 | 268.810215 | +64.678330 | 102158273 (blind) | 21.62 | 21.85 | 22.11 | -0.22 | +17.6 | +46.8 | 3.5 | 51.8 | 20.1 | 9.1 | probable | +296 mas (10.6 sigma), 0.88 x predicted |  |
| 3 | 269.499170 | +64.593402 | 102158273 (blind) | 21.69 | 21.87 | 22.16 | -0.18 | -11.8 | +27.5 | 4.1 | 25.3 | 19.1 | 7.4 | blue | +153 mas (5.5 sigma), 0.76 x predicted |  |
| 4 | 267.889386 | +64.365188 | 102158272 | 22.10 | 21.87 | 22.05 | +0.22 | -37.8 | +24.6 | 4.4 | 42.5 | 20.4 | 9.1 | probable | +294 mas (9.1 sigma), 0.97 x predicted |  |
| 5 | 268.268292 | +64.741826 | 102158272 | 22.44 | 22.25 | 22.46 | +0.19 | -0.7 | -49.2 | 3.5 | 53.0 | 20.9 | 9.9 | probable | +296 mas (8.0 sigma), 0.89 x predicted |  |
| 6 | 267.550799 | +64.721939 | 102158272 | 22.51 | 22.82 | 23.10 | -0.32 | +1.7 | +22.2 | 3.5 | 22.2 | 19.2 | 7.3 | blue | blended in LS (EXP source, r 21.60, 0.64" away) |  |
| 7 | 268.110524 | +64.695515 | 102158272 | 22.61 | 22.37 | 22.58 | +0.24 | +6.9 | -41.2 | 3.5 | 44.6 | 20.7 | 9.6 | probable | +270 mas (6.8 sigma), 0.96 x predicted |  |
| 8 | 268.494986 | +64.705865 | 102158272 | 22.82 | 23.09 | 23.39 | -0.27 | -24.0 | -9.0 | 3.6 | 27.1 | 19.9 | 8.2 | probable | +126 mas (2.9 sigma), 0.73 x predicted |  |
| 9 | 268.777804 | +64.652105 | 102158273 (blind) | 22.83 | 23.43 | 23.80 | -0.60 | -17.6 | +39.1 | 3.6 | 43.7 | 21.0 | 9.8 | probable | +253 mas (5.7 sigma), 0.87 x predicted |  |
| 10 | 267.888592 | +64.615941 | 102158272 | 23.44 | 23.12 | 23.43 | +0.32 | -6.6 | -23.0 | 3.5 | 24.0 | 20.3 | 8.6 | probable | +193 mas (3.2 sigma), 1.20 x predicted |  |
| 11 | 268.246416 | +64.589631 | 102158272 | 24.60 | 24.29 | 24.62 | +0.31 | -23.8 | +18.9 | 3.7 | 23.8 | 22.0 | 10.5 | strict | not detected in LS |  |
| 12 | 267.751285 | +64.566390 | 102158272 | 24.97 | 24.94 | 25.15 | +0.03 | -11.4 | -22.6 | 3.8 | 23.8 | 22.0 | 10.2 | strict | LS match is another source 1.06" away | brighter Roman neighbour 1.14" (0.9 mag brighter) |

All 163 movers are in catalog.csv. Of the 90 without a Gaia DR3 proper motion (VIS 20.5-25.0, PM 17-93 mas/yr; 5 of them have one in DR4) 78 are redder than VIS-J 0.5 (VIS-J 0.7-2.8; colours of K and M dwarfs); the rest are the 12 candidates. The red ones are listed, not classified. 114 of the 163 reach 5 sigma on Euclid alone, so this is mainly a Euclid multi-epoch measurement, with Roman supplying the last epoch.

No object moving faster than 0.2"/yr was found in the high-motion search area (0.225 deg2; velocity-space vote linking each Roman point source to Euclid detections; 0 survivors in the data, 1 in 8 chance-alignment controls with Roman positions shifted by 30"). In-area recall at >= 0.3"/yr: 0.66 (tile 102158272) and 0.39 (102158273, fewer Roman detections per object); for VIS-undetected sources, 0.65 (102158272).

## Inferred

At the stacked parallax (1.9 mas, i.e. about 532 pc, 397-806 pc at 1 sigma), a candidate at VIS 22.75 has M_VIS ~ 14.1 (range 13.0-16.3 over the 12): white-dwarf luminosities, far below main-sequence stars or subdwarfs of this colour. At that distance their tangential speeds would be 56-126 km/s, typical of the disk to thick disk. Assumption: one common distance; individual distances are not measured. There is no white dwarf of known distance in our own photometry to compare with: the one Gaia white dwarf in the area is saturated in VIS.

## Confidence

Computed: the selection, the controls, recall, the Gaia comparison, the Legacy Surveys check and the parallax stack with its matched-subset null. Judgment: that the 12 are white dwarfs (the alternatives considered - quasars, compact galaxies, halo main-sequence stars - fail the motion, parallax or boundedness tests, but no spectrum exists). Weakest single candidate: #6 (blue tier, M_min 7.3): the Legacy Surveys see an extended source 0.9 mag brighter (r vs VIS) 0.64" away, so it may be a blend; it stays in the list because the rule is frozen. Weakest points overall: the parallax zero-point at the blue end rests on 235 Gaia stars bluer than VIS-J 0.5, only 33 of them bluer than 0, where half the candidates sit; no faint white dwarf with known motion was available as a positive control (the Legacy Surveys confirm the motions of 8 candidates, but not the two strict-tier ones, which are too faint for the Legacy Surveys); the strict tier (2 objects) comes from the post-inspection tile and the faintest magnitudes, where controls are thinnest; the blind tile alone gives the parallax at 1.5 sigma; candidate 12 (strict tier) has a brighter Roman neighbour at 1.14".

**A published SED classification disagrees (added after publication).** 8 of the 12 (#1, #3, #4, #5, #6, #7, #8, #10) are in the galaxy sample of the Cosmic DAWN stellar-mass-function paper (Euclid Collaboration 2026, A&A 708, A104), which keeps a source only if its best galaxy template fits HSC + IRAC photometry better than its best stellar template. Five of those eight (#1, #3, #4, #5, #7) are displaced in the Legacy Surveys along their measured motion at 5.5-9.1 sigma, which no galaxy can be. A likely reason, not tested: that stellar set (COSMOS2020's: Pickles 1998, brown-dwarf models, and the four hot DA standards of Bohlin et al. 1995) has no cool white dwarf, and these candidates are much redder than hot DA stars (VIS-J -0.60 to +0.32); 2" IRAC photometry may also take in neighbours. For #6, #8 and #10 the motion check is blended or below 3.3 sigma, so for them the DAWN classification stands as an unresolved alternative. Fitting the DAWN photometry with cool white-dwarf models would settle it.

## Left out

- **VIS-undetected sources** (candidate cold brown dwarfs): their NIR-only positions scatter by 14-19 mas/yr per axis (PLAN.md, amendment 3), and Roman-extended sources (galaxies) "move" as often as compact ones, so no VIS dropout is listed from the standard branch. They are covered only by the high-motion search.
- **Individual parallaxes**: not published; the colour term (5.0 mas from blue to red) is larger than the errors.
- **Bright stars** (VIS < 18-19): saturated in Euclid VIS or flagged; Gaia covers them.
- **Tile 102158584 and Roman program 1096** (one more night, 2026-11-28/29) also cover this field and were not used; EDF-S tiles span only 0.5 yr in DR1 and would need a different rule.
- **Earlier versions**: the first pass kept only Roman detections with image_flags == 0, which discarded 30-60% of them for benign pixel flags; all numbers here use the corrected filter (DO_NOT_USE only).

## Open questions

- Spectra (Balmer lines or a featureless DC continuum) would confirm or refute each candidate; none exists in DESI DR1 or SDSS.
- Euclid Q1/DR1 white-dwarf and ultracool-dwarf lists not yet in VizieR (the VizieR and SIMBAD checks are in Known check).
- A faint white dwarf of known motion in a Euclid deep field would give the positive control this search lacks.
- Deeper earlier imaging (e.g. HSC or the Legacy Surveys' successors) could test the motions of the faintest candidates, including both strict-tier ones.
- Euclid DR2 epochs and later Roman visits would give individual parallaxes at the 1-mas level.
- The same method on the remaining Euclid deep-field tiles with Roman coverage.

## Reproduce

Scripts are under `findings/code/euclid-roman-edfn-white-dwarf-candidates/`. From a working folder with `tools/` (these scripts) and `eu/` (inputs): `eu_tiles.py` and `eu_ecat.py` (Euclid stacks and epochs), `eu_rcat.py` (Roman columns), then `run_pilot.sh <ecat_dir> <caldir> <ra0> <dec0>` per tile (calibration, fits, Gaia test, high-motion search and controls, AGN control, area, injections), `eu_std2.py` (selection), `eu_char.py`, `eu_wd.py`, `eu_checks.py`, `eu_plxtests.py`, `eu_plxscale.py`, `eu_gaianull.py`, `eu_nbr.py`, `eu_split.py`, `eu_gaia4.py`, `eu_ls.py`, `eu_envelope.py`, `eu_plxsub.py`, `eu_spec.py`, and finally `eu_entry_outputs.sh` and `eu_entry.py` (this page). Printed outputs of every check are attached as .txt files. Known-object checks added after publication: `eu_cds.py`, `eu_cds2.py` and `eu_cds_tables.py` (usage in each), then `pf_ucd.py` and `eu_kepler21_full.py` (commands at the end of `eu_entry_outputs.sh`).

## Corrections

- 2026-12-10, after publication: SIMBAD and VizieR, which were unreachable when the entry was first published, were checked through the CfA mirrors (eu_cds.py, eu_cds2.py, eu_cds_tables.py; cds_check.txt, cds_targeted.txt, cds_tables.txt). No known-object identification. New: 8 of the 12 are in the Cosmic DAWN galaxy sample, an SED-based classification that pulls against the white-dwarf reading; added to Known check and Confidence. Candidate 1 is listed as a Legacy Surveys BHB candidate (P 0.23), which its proper motion rules out; the galaxy next to candidate 6 (already noted) is DESI J175012.18+644318.3 at z 0.26 in REGALADE (J/A+A/706/A284).
- 2026-12-11: The targeted VizieR cones (eu_cds2.py, cds_targeted.txt, run at 00:37 UTC) had no positive controls and kept no raw replies, so that run cannot show that each empty reply came from a query the mirror actually ran; during a VizieR outage later that night, the CfA mirror sent empty replies to queries it never ran. Rerun with a positive control for each object table and every reply required to echo its query position (pf_ucd.py; cds_targeted_v2.txt): same result; its 134 raw replies and downloads are kept locally, not attached. Kepler et al. 2021 had been listed as checked by a 5" cone, but VizieR derives that table's positions from Galactic l, b rounded to 0.1 deg, so the cone could not test it; it is now matched whole (eu_kepler21_full.py; kepler21_full.txt): no row within 24.6 deg of any candidate. Known check updated; conclusions unchanged.
