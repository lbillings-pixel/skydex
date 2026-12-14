---
id: euclid-roman-edfn-white-dwarf-candidates
name: "12 faint white-dwarf candidates from Euclid DR1 deep-field and Roman astrometry (EDF-N)"
batch_count: 12
short_description: "Twelve faint blue point sources with measured motions near the north ecliptic pole: unconfirmed white-dwarf candidates"
claim: "In two Euclid Deep Field North tiles (0.31 deg2), Euclid DR1's 26 epochs plus Roman commissioning images give proper motions for 163 point sources. 12 blue movers at VIS 21.6-25.0 with no Gaia counterpart are white-dwarf candidates, from catalogue data alone. For: Legacy Surveys positions from about 2018 show the motion of 7 of them at more than 5 sigma (one more is marginal at 3.2 sigma), and their stacked parallax exceeds that of unselected blue sources by +2.17 +- 0.65 mas (the raw stack is +0.48 +- 0.64 mas). Against: a published catalogue (Cosmic DAWN) has 8 of the 12 in its galaxy sample, by our reading of its flag tot. 5 of those 8 have their motion measured twice independently and are stars; the other 3 (#6, #8, #10) rest on one measurement and may be galaxies. There are no spectra, no white dwarf of known motion was recovered as a positive control, and no images were inspected."
claim_type: new discovery (candidates)
status: candidate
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
    value: "7/12 above 5 sigma, 1 marginal (3.2)"
    dim: "Legacy Surveys DR9 (~2018) offset along -PM; offset / predicted 0.89 (red validation 1.01)"
  - label: stacked parallax
    value: "+2.17 +- 0.65 mas above unselected blue sources"
    dim: "raw stack +0.48 +- 0.64; with a Gaia zero-point +1.88 +- 0.64 (matched controls on that zero-point -0.21, sd 0.40)"
  - label: against
    value: "8/12 in a published galaxy sample; 5 of them move twice"
    dim: "Cosmic DAWN, by our reading of its flag tot; #6, #8, #10 may be galaxies; no spectra; no white-dwarf positive control; no images inspected"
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
  export_pill: "Euclid DR1 + Roman · EDF-N · 12 faint white-dwarf candidates · parallax +2.17 +- 0.65 mas above unselected blue sources (raw +0.48 +- 0.64)"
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
  command: "sh tools/run_pilot.sh <ecat_dir> <caldir> <ra0> <dec0>; python -I tools/eu_std2.py <caldir>; sh tools/eu_entry_outputs.sh; python -I tools/eu_entry.py <repo_root>; python -I tools/eu_entry_correct.py <repo_root>   # from a folder holding tools/ (these scripts) and eu/ (inputs); see data_inputs"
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
      label: "Builds the first posting of this page (superseded by eu_entry_correct.py)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/verify.py
      label: "Check: the numbers on the page against catalog.csv and the printed outputs (standard library only)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/recheck_2026-12-14.txt
      label: "SIMBAD and VizieR re-check of 2026-12-14, with positive controls"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/dawn_totsamp.txt
      label: "Cosmic DAWN table totsamp: VizieR's description and the rows of the 12 candidates"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_dawnrows.py
      label: "Script: writes dawn_totsamp.txt from the saved VizieR replies"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/gaia_ids.csv
      label: "Gaia DR3 / DR4 rows behind the source IDs in catalog.csv, and the white dwarfs named on the page"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_entry_correct.py
      label: "Script: the correction of 2026-12-14 (exact Gaia IDs, shorter page)"
    - path: findings/code/euclid-roman-edfn-white-dwarf-candidates/eu_ids.py
      label: "Script: exact Gaia source IDs"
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
  date: "2026-12-14"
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
    - "VizieR, all-catalogue cone of 2\" (CfA mirror): photometric catalogues (Euclid DR1 MER and EDF-N source lists, Legacy Surveys DR8, BASS DR3, SDSS, Pan-STARRS DR2) and three listings that bear on the claim (cds_check.txt, cds_tables.txt): (a) 8 of the 12 (#1, #3, #4, #5, #6, #7, #8, #10) are in the galaxy sample of the Cosmic DAWN stellar-mass-function paper (A&A 708, A104; arXiv:2504.17867; J/A+A/708/A104), by our reading of its flag tot; that sample keeps a source only if a galaxy template fits it better than the stellar templates of COSMOS2020 (Weaver et al. 2022), which the paper does not list (whether they include white dwarfs was not established); the other 4 are in its table without the flag, which does not class them as stars (the sample has other cuts, e.g. S/N >= 3 in IRAC); (b) 6 of the 12 have galaxy+AGN template fits in a Euclid SED table (J/A+A/712/A182; not limited to X-ray sources); (c) candidate 1 is a Legacy Surveys blue-horizontal-branch candidate in Amarante et al. 2024 (J/A+A/690/A166, 0.20\", P_BHB 0.23), which would put it at ~150 kpc, impossible with its 30 mas/yr motion. No spectral class or spectroscopic redshift for any of the 12"
    - "VizieR, targeted 5\" cones (the all-catalogue cone has missed tables before), rerun on 2026-12-11 with a positive control for each object table (the same cone at the table's own first row must return that row) and with every reply required to echo its query position (cds_targeted_v2.txt; the first run, cds_targeted.txt, had no controls and saved no raw replies): Gentile Fusillo et al. 2019 and 2021 Gaia white dwarfs, Kepler et al. 2016 SDSS white dwarfs, Kleinman et al. 2013 SDSS DR7 white dwarfs, Best et al. 2018 PS1 ultracool dwarfs, Skrzypek et al. 2016 UKIDSS brown dwarfs, Carnero Rosell et al. 2019 DES ultracool dwarfs: no row; the BHB list above returns its row. The 12 move at most 50 mas/yr (Measured), less than 1.5\" since SDSS began imaging in 1998. Kepler et al. 2021 SDSS white dwarfs: VizieR derives this table's positions from Galactic l, b rounded to 0.1 deg, so a 5\" cone cannot test it; matched whole instead (2410 rows, positions parsed from their SDSS names): no row within 24.6 deg of any candidate (kepler21_full.txt)"
    - "Re-checked 2026-12-14 (CfA mirrors, positive controls; recheck_2026-12-14.txt): SIMBAD, no object within 5\" of any of the 12; VizieR, no row within 5\" in 19 tables of 9 catalogues"
  result: "No catalogue identifies any of the 12 as a known star or white dwarf, and none has a spectrum. One SED-based classification pulls against the claim: the Cosmic DAWN catalogue has 8 of the 12 in its galaxy sample, by our reading of its flag tot; 5 of those move in two independent measurements, the other 3 (#6, #8, #10) may be galaxies (see Confidence). Candidate 1's BHB-candidate listing is ruled out by its proper motion"
reported_to: "not yet"
---

## Evidence

- **Method.** 26 Euclid DR1 catalogue epochs per tile (2023-09 to 2025-05) and Roman program 1042 (2026-10 to 12) are
  registered on compact galaxies; each point source gets a five-parameter fit. The selection rule (`PLAN.md`) was tuned
  on tile 102158272 and run once, frozen, on tile 102158273. The 12 candidates move at 22–50 mas/yr.
- **Gaia check.** All 73 selected movers with a Gaia DR3 proper motion agree within 3σ. Of 1,607 Gaia stars made
  stationary by subtracting Gaia's motion, 0 pass the rule.
- **Earlier epoch.** Legacy Surveys DR9 positions (about 2017.9) put 8 of the 12 behind along their motion by more
  than 3σ. 7 of those exceed 5σ. The other one, #10, is marginal at 3.2σ. #8 is at 2.9σ; #6,
  #11 and #12 cannot be tested. This check was added after the rule was frozen.
- **Parallax.** The raw stack of the 12 is +0.48 ± 0.64 mas, not significant on its own. The 447 blue point sources that were not selected
  stack to -1.69 ± 0.12 mas raw, so the frame has a negative zero-point at these colours. Movers minus
  those sources, both tiles pooled, gives **+2.17 ± 0.65 mas**. The test was registered for the blind tile
  only (`PLAN.md`, Amendment 5; criterion: above zero), where 3 objects give +2.49 ± 1.35 mas; the tuned tile gives
  +2.04 ± 0.74 mas. The figure first posted, +1.88 ± 0.64 mas, instead
  adds a zero-point of +1.40 mas from 235 blue Gaia stars, so 74% of it is that correction.
  With that zero-point, 20,000 matched subsets of unselected sources give -0.21 ± 0.40 mas and none reaches +1.88.
- **Luminosity bound.** At the 3σ lower limit of its motion, a source brighter than M_VIS 8 would need more than
  600 km/s for 9 of the 12 (column M_min).

## Measured

| # | RA | Dec | tile | VIS | VIS−J | PM (mas/yr) | M_min | tier | Legacy Surveys, along −PM | DAWN galaxy sample: our reading |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 267.799439 | +64.355347 | tuned | 21.60 | -0.56 | 30.4 ± 4.2 | 7.4 | blue | +198 mas, 7.1σ | star |
| 2 | 268.810215 | +64.678330 | blind | 21.62 | -0.23 | 50.0 ± 3.5 | 9.1 | probable | +296 mas, 10.6σ |  |
| 3 | 269.499170 | +64.593402 | blind | 21.69 | -0.18 | 29.9 ± 4.1 | 7.4 | blue | +153 mas, 5.5σ | star |
| 4 | 267.889386 | +64.365188 | tuned | 22.10 | +0.22 | 45.1 ± 4.3 | 9.1 | probable | +294 mas, 9.1σ | star |
| 5 | 268.268292 | +64.741826 | tuned | 22.44 | +0.19 | 49.2 ± 3.5 | 9.9 | probable | +296 mas, 8.0σ | star |
| 6 | 267.550799 | +64.721939 | tuned | 22.51 | -0.32 | 22.3 ± 3.5 | 7.3 | blue | blended | possible galaxy |
| 7 | 268.110524 | +64.695515 | tuned | 22.61 | +0.24 | 41.8 ± 3.5 | 9.6 | probable | +270 mas, 6.8σ | star |
| 8 | 268.494986 | +64.705865 | tuned | 22.82 | -0.27 | 25.6 ± 3.6 | 8.2 | probable | +126 mas, 2.9σ | possible galaxy |
| 9 | 268.777804 | +64.652105 | blind | 22.83 | -0.60 | 42.9 ± 3.6 | 9.8 | probable | +253 mas, 5.7σ |  |
| 10 | 267.888592 | +64.615941 | tuned | 23.44 | +0.33 | 24.0 ± 3.5 | 8.6 | probable | +193 mas, 3.2σ | possible galaxy |
| 11 | 268.246416 | +64.589631 | tuned | 24.60 | +0.31 | 30.4 ± 3.7 | 10.5 | strict | not detected |  |
| 12 | 267.751285 | +64.566390 | tuned | 24.97 | +0.03 | 25.4 ± 3.8 | 10.2 | strict | other source |  |

Positions are at the Euclid epoch (about 2024.6). The last column is filled for the 8 flagged in the Cosmic DAWN
table (see Confidence). All 163 movers are in `catalog.csv`. No object moving faster than 0.2″/yr was found.

## Inferred

If the 12 share one distance, the parallax excess puts them near 461 pc (355–658 pc at 1σ) with
M_VIS 13.3–16.6, the luminosity of white dwarfs. This assumes the unselected sources have zero
parallax; the parallax scale for blue sources is untested. Individual distances are not measured.

## Confidence

- **No spectra** exist for any of the 12 (DESI DR1, SDSS DR18).
- **A published classification disagrees for eight.** All 12 are in table `totsamp` of the Cosmic DAWN catalogue
  (A&A 708, A104; arXiv:2504.17867; VizieR: "selection of reliable objects"). 8 (#1, #3, #4, #5, #6, #7, #8, #10) have its flag
  `tot` ("Category boolean for the total sample") set (`dawn_totsamp.txt`). Reading that as membership of the paper's
  galaxy sample is ours. That sample keeps a source only if a galaxy template fits it better than the stellar
  templates of COSMOS2020 (Weaver et al. 2022), which the paper does not list (arXiv v1, read through Sect. 6.2; not attached); we did not establish whether they
  include white dwarfs. The star-forming and quiescent flags are both set for all eight, though the paper puts a
  galaxy in one or the other: unexplained, and a reason for caution about the flags. The 4 without `tot` are not
  thereby classed as stars: the sample has other cuts (e.g. S/N ≥ 3 in IRAC) that faint blue sources can fail.
  - *Five are stars* (#1, #3, #4, #5, #7). Their motion is measured twice independently: here at 7.3–14.1σ, and in
    the Legacy Surveys at 5.5–9.1σ, in the same direction (at most 22 mas across it)
    and at 0.76–0.97 of the predicted size. A galaxy does not move.
  - *Three may be galaxies* (#6, #8, #10). Their motion rests on our measurement alone (6.3–7.2σ): in the
    Legacy Surveys #6 is blended, #8 is at 2.9σ and #10 at 3.2σ with 122 mas across the motion. The same
    rule passed 11 of 20,641 galaxies, so we defer to the published class.
  - Motion shows a star, not its type: all twelve remain candidates as white dwarfs.
- **No positive control.** No white dwarf of known motion was recovered. The one tested, Gaia DR3 1440758225532172032, is
  saturated in VIS and fails the rule. Three fainter Gaia white-dwarf candidates in the two tiles were not used:
  DR3 1440735749967761280 (G 20.68, 13.5 mas/yr); DR3 1440755712975894400 (G 20.46, 10.1 mas/yr); DR3 1440769937907573376 (G 19.16, 3.4 mas/yr). They move too slowly to be selected but would test the motions and the parallax zero-point. A
  fourth, DR3 1441022207106047616 (70 mas/yr), is in tile 102158584, which was not processed.
- **No images were inspected.** Everything comes from catalogue positions and fluxes.
- **Few faint point-source controls:** only 29 stationary point sources at VIS ≥ 21 went through the rule
  (11 Gaia stars, 18 AGN; 0 selected), against 20,641 galaxies (11 selected).
- **The blind count missed.** The frozen rule selected 67 movers on the blind tile against about 42 predicted, a
  miss of 3.3σ with the counting error of the prediction included. All 33 of them with Gaia motions agree with Gaia.
- **Blue proper motions may be about 10% high.** The Legacy Surveys offsets of the candidates are 0.89 of those
  predicted (red movers: 1.01). If so, M_min falls by 0.3–0.5 mag, #8 drops from probable to blue and
  #12 from strict to probable.
- **Weakest:** #6, #8 and #10 (above) and #12 (brighter Roman neighbour at 1.14″).

## Left out

VIS-undetected sources, individual parallaxes, stars brighter than VIS 18–19, tile 102158584.

## Open questions

- A spectrum of any candidate would settle it; #1 to #5 are the brightest.
- Cool white-dwarf models fitted to the DAWN photometry would test the galaxy class of #6, #8 and #10.

## Reproduce

Scripts and printed outputs are in the code folder; `PLAN.md` gives the order. The per-tile tables were deleted after
publication, so the 2026-12-14 correction was not a rebuild: `eu_entry_correct.py` rewrote the published page and
`catalog.csv` from the attachments, and the edited `eu_entry.py` has not been rerun. `verify.py` checks this page
against `catalog.csv` and the printed outputs.

## Corrections

- 2026-12-10: SIMBAD and VizieR, unreachable at publication, were checked through the CfA mirrors (`cds_check.txt`,
  `cds_tables.txt`). New: 8 of the 12 are in the Cosmic DAWN galaxy sample. #1 is a Legacy Surveys BHB candidate
  (P 0.23), which its motion rules out.
- 2026-12-11: the targeted VizieR cones were rerun with a positive control per table (`cds_targeted_v2.txt`), same
  result. Kepler et al. 2021 was checked from the full table (`kepler21_full.txt`).
- 2026-12-14, after an audit:
  - The claim now states the DAWN listing and the lack of spectra, positive control and image inspection. The claim
    type is "new discovery (candidates)"; the short description no longer says stars at about 500 pc.
  - DAWN: of the eight, five have motion measured twice (stars) and three once (possible galaxies); the table's
    rows and VizieR's description are attached (`dawn_totsamp.txt`). The known check's list of DAWN's stellar
    templates had no source and is withdrawn; the paper cites those of COSMOS2020 without listing them.
  - Parallax: the raw stack (+0.48 ± 0.64 mas) and the pooled movers-minus-control difference
    (+2.17 ± 0.65 mas) are now given; +1.88 ± 0.64 mas was mostly a zero-point correction.
  - Inferred: 532 pc (397–806), M_VIS 13.0–16.3 became 461 pc (355–658),
    13.3–16.6, with its assumption stated.
  - "Motion confirmed for 8" now reads 7 above 5σ and one marginal. The blind-count miss, described as
    "outside 2 sigma", is 3.3σ.
  - Known check: "at most 53 mas/yr" now reads 50 (53 was a Euclid-only value); SIMBAD and VizieR were
    queried again with positive controls (`recheck_2026-12-14.txt`), nothing within 5″.
  - The text said blue proper motions 10% too high would raise M_min by 0.2 mag. It lowers it.
  - "The only Gaia white dwarf in the area" was wrong: three more lie in the two tiles.
  - `catalog.csv`: 41 of 80 Gaia DR3 IDs and 43 of 83 DR4 IDs were off by 128 (float rounding) and are now
    exact (`gaia_ids.csv`). No other value changed.
  - The text was shortened; the first posting is in the page history.
