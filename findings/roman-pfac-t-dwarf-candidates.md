---
id: roman-pfac-t-dwarf-candidates
name: "26 T-dwarf candidates in the Roman PFAC deep field"
batch_count: 26
short_description: "26 methane brown-dwarf candidates in Roman's PFAC deep field; the 9 brightest lie ~213-861 pc away"
claim: "In 0.40 deg2 of the Roman PFAC deep field (program 1084, romancal 1.2.0 cells), a colour selection frozen before any candidate was viewed finds 26 photometric T-dwarf candidates, 24 of them with data in all five bands (F129 22.04-26.05). The 9 with F158 < 25 have the half-light radii of point sources and fit T-dwarf templates better than every physically plausible galaxy model tried (chi2 worse by >= 18) and every quasar model (>= 109), giving photometric types T4-T6 at about 213-861 pc. Grism and prism exposures covering all 9 exist (program 1088) but have not been extracted."
claim_type: new discovery
kind: brown-dwarf-candidates
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-11'
viewer: data-plot
images:
  cutouts:
  - src: findings/assets/roman-pfac-t-dwarf-candidates/f087.webp
    label: "Roman F087 (0.87 um) · 2026-10-14 · 479 nJy (S/N 30)"
  - src: findings/assets/roman-pfac-t-dwarf-candidates/f106.webp
    label: "Roman F106 (1.06 um) · 2026-10-10 · 3614 nJy (S/N 32)"
  - src: findings/assets/roman-pfac-t-dwarf-candidates/f129.webp
    label: "Roman F129 (1.29 um) · 2026-10-07 · 5639 nJy (S/N 55)"
  - src: findings/assets/roman-pfac-t-dwarf-candidates/f158.webp
    label: "Roman F158 (1.58 um) · 2026-10-07 · 3630 nJy (S/N 58)"
  - src: findings/assets/roman-pfac-t-dwarf-candidates/f184.webp
    label: "Roman F184 (1.84 um) · 2026-10-10 · 1894 nJy (S/N 68)"
  fov_arcsec: 5.6
  scale_label: '5.6" across, centred on 261p72x41y66_311 (RA 263.19005, Dec +73.07906); deepest single visit per band, all five frames on one brightness scale; north up, east left (skycell grid, within ~2 deg)'
coords:
  ra_deg: 263.190054
  dec_deg: 73.079062
identifiers:
  - "Roman WFI program 1084 (PFAC deep field): romancal 1.2.0 L4 per-visit skycell catalogues and L3 per-visit skycell coadds"
  - "Candidate names are <skycell>_<catalogue source id>, e.g. 261p72x41y66_311"
summary_rows:
  - label: candidates
    value: "26 (9 + 15 + 2)"
    dim: "tier A: F158 < 25, stellar sizes · B: fainter, all five bands · C: no F087 data"
  - label: lead candidate
    value: "41y66_311: T6 at ~213 pc"
    dim: "F129 22.04 · range 126-344 pc · on 45 grism exposures"
  - label: galaxies / quasars
    value: "tier A: chi2 worse by >= 18 / >= 109"
    dim: "1,040,400 plausible galaxy and 9,000 quasar models vs T templates; tier C not separable without F087"
  - label: size
    value: "21/26 in the stellar r50 window"
    dim: "7.6 expected for compact sources of the same F158 (exact P 2.0e-9); window chosen after inspection"
  - label: expected count
    value: "43 at stage 1 vs 34.7"
    dim: "T4-T9 expected (range 7.5-81.8); 26 after stage 2"
  - label: known objects
    value: "none listed"
    dim: "SIMBAD, Gaia DR3, CatWISE2020, 5 ultracool-dwarf catalogues (positive controls pass); VizieR all-catalogue 26/26 answered"
  - label: spectra
    value: "exist, not extracted"
    dim: "program 1088 grism covers 25/26 candidates, 9/9 of tier A"
viewer_data:
  export_pill: "Roman PFAC deep field · 26 T-dwarf candidates · 41y66_311: T6 at ~213 pc"
  plot:
    mode: scatter
    x_label: "F087 - F129 (AB mag): steepness of the red optical slope"
    y_label: "F158 - F184 (AB mag): methane absorption makes T dwarfs negative"
    x_min: -0.5
    x_max: 4.0
    y_min: -1.4
    y_max: 0.8
    x_ref: 1.9156
    y_ref: -0.2695
    legend_pos: bottom-left
    annotations:
      - x: 2.663
        y: -0.651
        text: "41y66_311 (cutout)"
        align: left
        color: '#b91c1c'
    series:
      - label: "Roman point sources in the field (r50 0.10-0.15\", F158 < 24, S/N >= 10 in all five bands; random 400)"
        color: '#9ca3af'
        style: points
        points:
          - [0.142, -0.005]
          - [-0.103, -0.157]
          - [0.504, -0.048]
          - [0.588, -0.085]
          - [0.404, -0.033]
          - [0.55, -0.102]
          - [0.441, -0.184]
          - [0.595, -0.067]
          - [-0.093, -0.361]
          - [0.024, -0.467]
          - [0.397, 0.096]
          - [0.384, -0.017]
          - [0.843, -0.177]
          - [0.706, -0.059]
          - [0.174, -0.058]
          - [0.233, -0.047]
          - [0.737, -0.033]
          - [0.556, -0.104]
          - [0.099, -0.295]
          - [0.347, -0.025]
          - [0.607, -0.079]
          - [0.268, -0.062]
          - [0.699, -0.04]
          - [0.124, -0.044]
          - [-0.098, -0.199]
          - [0.387, -0.084]
          - [0.418, -0.078]
          - [0.492, -0.085]
          - [0.517, -0.068]
          - [0.831, -0.094]
          - [0.303, 0.006]
          - [0.544, -0.095]
          - [0.286, -0.047]
          - [0.484, -0.37]
          - [0.381, 0.03]
          - [0.76, -0.047]
          - [0.325, -0.075]
          - [0.637, -0.09]
          - [0.377, -0.07]
          - [0.814, -0.038]
          - [0.398, -0.065]
          - [0.793, 0.006]
          - [0.066, -0.147]
          - [0.521, -0.058]
          - [0.537, -0.085]
          - [0.404, -0.042]
          - [0.402, -0.048]
          - [-0.031, -0.181]
          - [0.751, -0.046]
          - [0.69, -0.048]
          - [-0.08, -0.153]
          - [0.004, -0.105]
          - [0.512, -0.057]
          - [0.002, -0.203]
          - [0.667, 0.091]
          - [0.73, -0.061]
          - [0.595, -0.053]
          - [0.341, -0.096]
          - [0.138, -0.201]
          - [0.497, -0.077]
          - [0.484, -0.062]
          - [0.319, -0.067]
          - [0.705, -0.061]
          - [1.106, -0.041]
          - [0.555, 0.038]
          - [-0.027, -0.131]
          - [0.512, -0.045]
          - [0.52, -0.063]
          - [0.322, -0.075]
          - [0.397, -0.034]
          - [0.602, -0.1]
          - [0.571, -0.036]
          - [0.833, -0.04]
          - [0.351, -0.029]
          - [0.483, -0.096]
          - [0.356, -0.09]
          - [0.433, -0.062]
          - [0.672, -0.063]
          - [-0.03, -0.299]
          - [1.277, 0.017]
          - [0.353, -0.072]
          - [0.653, -0.083]
          - [-0.064, -0.163]
          - [0.807, -0.077]
          - [0.614, -0.06]
          - [0.531, -0.075]
          - [0.418, 0.221]
          - [-0.176, -0.161]
          - [0.554, -0.054]
          - [0.374, -0.051]
          - [0.578, -0.054]
          - [0.521, 0.049]
          - [0.397, -0.031]
          - [0.403, -0.09]
          - [1.261, 0.001]
          - [0.688, -0.024]
          - [0.601, -0.054]
          - [0.368, -0.052]
          - [0.345, -0.08]
          - [0.608, 0.01]
          - [0.573, -0.048]
          - [0.519, -0.06]
          - [0.465, -0.032]
          - [0.538, -0.167]
          - [-0.055, -0.131]
          - [0.817, -0.069]
          - [0.582, -0.077]
          - [0.656, -0.268]
          - [0.485, -0.059]
          - [0.307, -0.005]
          - [1.13, -0.408]
          - [0.241, -0.047]
          - [0.525, -0.006]
          - [0.313, -0.053]
          - [0.465, -0.071]
          - [0.283, -0.063]
          - [0.71, -0.028]
          - [-0.003, -0.116]
          - [0.458, -0.123]
          - [0.502, -0.036]
          - [0.758, -0.047]
          - [0.118, -0.336]
          - [0.11, 0.066]
          - [0.255, -0.174]
          - [0.636, -0.041]
          - [0.628, -0.061]
          - [0.033, -0.14]
          - [0.697, -0.062]
          - [0.448, -0.346]
          - [0.563, -0.038]
          - [0.306, 0.028]
          - [0.412, -0.061]
          - [0.52, -0.094]
          - [0.179, -0.076]
          - [0.307, 0.05]
          - [0.379, -0.063]
          - [-0.051, -0.109]
          - [0.162, -0.096]
          - [0.305, -0.081]
          - [0.319, -0.039]
          - [0.457, -0.051]
          - [0.653, -0.034]
          - [0.542, -0.059]
          - [0.549, -0.093]
          - [0.509, -0.077]
          - [0.035, -0.198]
          - [0.316, -0.092]
          - [0.47, -0.038]
          - [0.389, 0.011]
          - [0.312, -0.096]
          - [0.593, -0.062]
          - [-0.099, -0.319]
          - [0.336, -0.033]
          - [0.628, -0.061]
          - [0.079, -0.163]
          - [0.18, -0.072]
          - [0.366, -0.599]
          - [0.18, -0.184]
          - [0.095, -0.085]
          - [-0.464, -0.213]
          - [0.345, -0.076]
          - [-0.149, -0.133]
          - [0.521, -0.055]
          - [0.553, -0.017]
          - [0.753, -0.055]
          - [0.23, -0.012]
          - [0.544, -0.087]
          - [0.54, -0.061]
          - [0.412, -0.068]
          - [0.325, -0.023]
          - [0.082, -0.139]
          - [0.496, -0.043]
          - [0.574, -0.086]
          - [0.406, -0.04]
          - [0.458, 0.024]
          - [0.601, -0.084]
          - [0.658, -0.062]
          - [0.341, -0.073]
          - [0.62, 0.053]
          - [0.984, -0.034]
          - [0.582, -0.038]
          - [0.715, -0.052]
          - [0.632, -0.043]
          - [0.72, -0.066]
          - [0.771, -0.038]
          - [0.457, -0.044]
          - [0.505, -0.022]
          - [-0.021, -0.244]
          - [-0.06, -0.147]
          - [0.495, -0.002]
          - [0.521, -0.069]
          - [-0.105, -0.164]
          - [0.178, -0.038]
          - [0.398, -0.052]
          - [0.627, -0.048]
          - [0.667, -0.048]
          - [0.756, -0.114]
          - [0.309, -0.031]
          - [0.295, 0.146]
          - [-0.001, -0.115]
          - [0.324, -0.044]
          - [0.411, 0.023]
          - [1.047, -0.057]
          - [0.372, -0.02]
          - [1.07, 0.024]
          - [0.314, 0.003]
          - [-0.024, -0.242]
          - [0.55, -0.065]
          - [0.055, -0.163]
          - [0.484, -0.347]
          - [0.306, -0.06]
          - [0.709, -0.033]
          - [0.575, -0.065]
          - [0.603, -0.089]
          - [0.844, -0.051]
          - [0.485, -0.059]
          - [0.375, -0.215]
          - [0.449, -0.058]
          - [0.722, 0.126]
          - [0.291, -0.068]
          - [0.682, -0.071]
          - [0.25, -0.032]
          - [0.99, -0.007]
          - [0.686, -0.051]
          - [1.432, -0.151]
          - [0.454, -0.049]
          - [0.502, -0.107]
          - [0.947, 0.067]
          - [0.656, -0.033]
          - [0.027, -0.061]
          - [0.611, -0.063]
          - [0.62, -0.056]
          - [0.812, -0.032]
          - [0.367, 0.01]
          - [-0.028, -0.158]
          - [1.026, -0.03]
          - [0.482, -0.024]
          - [0.523, -0.044]
          - [0.478, 0.051]
          - [0.631, -0.08]
          - [0.507, 0.041]
          - [0.631, -0.024]
          - [0.287, -0.07]
          - [0.553, -0.068]
          - [0.327, -0.038]
          - [0.568, -0.076]
          - [0.949, -0.032]
          - [0.623, -0.075]
          - [0.786, -0.048]
          - [0.68, -0.057]
          - [0.779, -0.042]
          - [0.746, 0.047]
          - [0.662, -0.063]
          - [0.545, -0.058]
          - [0.729, -0.058]
          - [0.446, -0.066]
          - [0.548, -0.285]
          - [0.425, -0.078]
          - [-0.064, -0.131]
          - [0.43, -0.07]
          - [0.124, -0.12]
          - [0.503, -0.065]
          - [0.353, -0.045]
          - [0.482, 0.017]
          - [0.605, -0.062]
          - [0.772, -0.042]
          - [0.509, -0.084]
          - [0.56, -0.073]
          - [0.575, -0.063]
          - [0.348, -0.021]
          - [-0.609, 0.909]
          - [0.618, 0.13]
          - [0.617, -0.01]
          - [0.417, -0.055]
          - [0.352, -0.028]
          - [0.615, -0.071]
          - [0.339, -0.021]
          - [-0.944, -0.208]
          - [0.695, -0.048]
          - [0.588, -0.057]
          - [0.398, 0.015]
          - [0.381, -0.052]
          - [0.425, -0.059]
          - [0.421, -0.153]
          - [0.767, -0.081]
          - [0.738, -0.055]
          - [0.378, -0.097]
          - [0.561, -0.084]
          - [0.162, -0.062]
          - [0.716, 0.021]
          - [-0.155, 0.028]
          - [1.459, 0.009]
          - [0.712, -0.082]
          - [0.891, -0.037]
          - [0.01, -0.076]
          - [0.449, -0.043]
          - [0.5, -0.06]
          - [0.577, -0.042]
          - [0.447, 0.137]
          - [0.085, 0.056]
          - [0.202, -0.038]
          - [-0.072, -0.142]
          - [0.882, -0.038]
          - [0.341, -0.043]
          - [0.31, -0.059]
          - [0.359, -0.079]
          - [0.299, -0.094]
          - [0.233, -0.04]
          - [0.363, -0.051]
          - [-0.03, -0.164]
          - [1.768, 0.357]
          - [0.351, -0.091]
          - [0.431, -0.058]
          - [0.615, -0.05]
          - [0.43, -0.06]
          - [0.391, 0.028]
          - [0.516, 0.003]
          - [0.579, -0.038]
          - [0.796, 0.027]
          - [0.483, -0.061]
          - [0.448, -0.08]
          - [0.424, -0.053]
          - [0.831, -0.065]
          - [0.071, -0.257]
          - [0.272, -0.02]
          - [0.575, 0.049]
          - [0.577, -0.048]
          - [0.972, -0.068]
          - [0.3, 0.024]
          - [0.451, -0.093]
          - [0.386, 0.124]
          - [0.64, -0.043]
          - [0.66, -0.051]
          - [0.705, -0.049]
          - [0.162, -0.079]
          - [0.503, -0.056]
          - [0.567, -0.081]
          - [0.535, -0.038]
          - [0.724, -0.032]
          - [0.497, -0.129]
          - [0.473, 0.01]
          - [0.526, -0.062]
          - [0.608, -0.036]
          - [0.576, -0.039]
          - [0.688, -0.068]
          - [-0.147, -0.047]
          - [0.09, -0.745]
          - [0.556, 0.904]
          - [0.574, -0.055]
          - [0.97, -0.972]
          - [0.485, -0.081]
          - [0.153, -0.123]
          - [0.518, -0.134]
          - [0.375, -0.058]
          - [0.341, -0.069]
          - [0.678, -0.036]
          - [0.09, -0.08]
          - [0.601, -0.087]
          - [0.647, -0.067]
          - [0.357, -0.092]
          - [0.302, 0.024]
          - [0.622, -0.058]
          - [0.387, -0.236]
          - [0.418, -0.088]
          - [0.343, -0.057]
          - [1.718, -0.004]
          - [0.496, -0.038]
          - [0.452, 0.01]
          - [0.356, -0.035]
          - [0.326, -0.019]
          - [1.29, -0.027]
          - [0.815, -0.042]
          - [-0.015, -0.132]
          - [0.105, -0.122]
          - [0.9, -0.0]
          - [0.406, -0.041]
          - [0.128, -0.068]
          - [0.372, -0.058]
          - [0.531, -0.062]
          - [0.473, -0.065]
          - [0.362, -0.354]
          - [0.568, 0.06]
          - [0.24, 0.108]
          - [-0.001, 0.034]
          - [0.665, -0.014]
          - [0.469, -0.057]
          - [0.196, -0.064]
          - [0.204, -0.018]
          - [0.534, -0.06]
          - [0.775, -0.057]
          - [-0.033, -0.142]
          - [0.317, -0.044]
          - [0.406, -0.024]
          - [0.338, -0.067]
          - [0.095, -0.116]
          - [0.488, -0.036]
          - [0.599, -0.082]
          - [0.493, -0.082]
          - [0.726, -0.065]
          - [-0.408, -0.249]
      - label: "Resolved galaxies (r50 > 0.25\", same S/N; random 400)"
        color: '#93c5fd'
        style: points
        points:
          - [0.981, 0.343]
          - [0.911, 0.319]
          - [0.35, 0.407]
          - [0.582, 0.029]
          - [0.643, 0.372]
          - [0.455, 0.065]
          - [0.424, 0.305]
          - [1.065, 0.4]
          - [1.273, 0.36]
          - [0.332, 0.137]
          - [0.482, 0.304]
          - [0.435, 0.194]
          - [0.273, 0.139]
          - [0.533, 0.13]
          - [1.197, 0.289]
          - [0.896, 0.316]
          - [0.77, 0.344]
          - [1.726, 0.49]
          - [0.562, 0.195]
          - [0.655, 0.039]
          - [0.199, 0.06]
          - [0.36, 0.173]
          - [0.451, 0.191]
          - [0.283, 0.167]
          - [0.449, 0.156]
          - [0.15, -0.225]
          - [0.864, 0.135]
          - [0.866, 0.076]
          - [1.688, 0.476]
          - [0.405, 0.18]
          - [-0.455, 0.011]
          - [1.291, 0.345]
          - [0.768, 0.297]
          - [0.233, 0.133]
          - [0.207, 0.495]
          - [-0.405, 0.277]
          - [0.92, 0.109]
          - [0.394, 0.116]
          - [0.299, 0.177]
          - [0.355, 0.332]
          - [0.468, 0.187]
          - [2.09, 0.228]
          - [0.763, 0.391]
          - [0.886, 0.355]
          - [0.453, 0.286]
          - [0.488, 0.019]
          - [0.276, 0.128]
          - [0.395, 0.16]
          - [0.699, 0.315]
          - [0.153, 0.138]
          - [0.365, 0.195]
          - [0.426, 0.03]
          - [1.273, 0.304]
          - [0.229, 0.466]
          - [0.777, 0.164]
          - [0.365, 0.171]
          - [0.434, 0.15]
          - [0.293, 0.12]
          - [0.597, 0.218]
          - [0.184, 0.124]
          - [1.666, 0.321]
          - [0.55, 0.201]
          - [0.325, -0.276]
          - [0.264, -0.463]
          - [0.743, 0.045]
          - [1.207, 0.431]
          - [0.743, 0.36]
          - [0.243, 0.088]
          - [-0.084, -0.124]
          - [1.041, 0.374]
          - [0.624, -0.089]
          - [0.059, 0.314]
          - [0.74, 0.255]
          - [0.282, 0.115]
          - [0.241, 0.161]
          - [-0.058, 0.419]
          - [0.964, 0.289]
          - [0.161, 0.204]
          - [-0.083, -0.041]
          - [0.231, 0.117]
          - [0.56, 0.098]
          - [0.037, 0.248]
          - [0.289, 0.106]
          - [-0.135, 0.055]
          - [0.838, -0.016]
          - [2.591, 0.443]
          - [0.488, 0.279]
          - [0.035, 0.401]
          - [0.757, -0.021]
          - [0.224, 0.136]
          - [0.703, 0.213]
          - [0.456, 0.507]
          - [1.029, 0.254]
          - [0.214, 0.127]
          - [0.269, -0.003]
          - [0.556, 0.229]
          - [0.911, 0.266]
          - [0.782, 0.273]
          - [0.382, 0.124]
          - [0.445, 0.206]
          - [1.807, 0.435]
          - [0.772, 0.217]
          - [0.195, 0.101]
          - [1.132, 0.54]
          - [0.542, 0.019]
          - [0.316, 0.162]
          - [0.596, 0.281]
          - [0.81, 0.289]
          - [0.293, 0.158]
          - [0.312, 0.061]
          - [0.659, 0.222]
          - [1.443, 0.422]
          - [0.602, 0.199]
          - [0.508, 0.08]
          - [0.155, 0.119]
          - [0.258, 0.146]
          - [0.636, 0.027]
          - [0.354, 0.121]
          - [-0.049, 0.115]
          - [0.35, 0.174]
          - [0.412, 0.195]
          - [0.771, 0.333]
          - [0.231, 0.222]
          - [0.41, -0.316]
          - [0.662, 0.242]
          - [0.936, 0.216]
          - [0.245, 0.14]
          - [0.687, 0.01]
          - [0.969, 0.135]
          - [0.954, 0.131]
          - [0.209, 0.129]
          - [0.605, 0.155]
          - [0.178, 0.082]
          - [0.288, 0.198]
          - [0.921, -0.13]
          - [0.784, 0.214]
          - [0.519, 0.008]
          - [0.492, 0.435]
          - [0.934, 0.26]
          - [0.332, 0.097]
          - [1.005, 0.343]
          - [1.316, 0.313]
          - [0.277, 0.095]
          - [0.74, 0.193]
          - [0.354, 0.203]
          - [0.573, 0.06]
          - [0.242, 0.119]
          - [0.859, 0.196]
          - [0.646, 0.187]
          - [0.164, 0.083]
          - [1.605, 0.295]
          - [0.126, 0.201]
          - [-0.164, 0.18]
          - [1.481, 0.569]
          - [0.675, 0.218]
          - [0.133, 0.073]
          - [0.226, 0.272]
          - [0.524, 0.159]
          - [0.395, 0.15]
          - [0.007, 0.306]
          - [0.043, -0.099]
          - [1.775, 0.408]
          - [0.353, 0.174]
          - [-0.213, 0.111]
          - [0.847, 0.124]
          - [-0.006, 0.185]
          - [1.411, 0.444]
          - [1.611, 0.48]
          - [0.352, 0.179]
          - [0.717, 0.098]
          - [0.656, 0.087]
          - [0.837, 0.106]
          - [1.428, 0.803]
          - [0.896, 0.232]
          - [0.505, 0.206]
          - [0.917, 0.088]
          - [0.675, 0.11]
          - [0.285, 0.382]
          - [0.322, 0.196]
          - [1.194, 0.522]
          - [0.679, 0.12]
          - [0.331, 0.172]
          - [1.247, 0.215]
          - [0.397, -0.002]
          - [0.294, 0.135]
          - [1.688, 0.181]
          - [0.108, 0.183]
          - [0.448, 0.107]
          - [0.383, 0.146]
          - [0.35, 0.165]
          - [1.02, 0.435]
          - [0.814, 0.298]
          - [1.266, 0.402]
          - [-0.022, 0.078]
          - [0.629, 0.256]
          - [0.54, 0.165]
          - [0.206, 0.129]
          - [1.113, 0.267]
          - [0.808, 0.183]
          - [0.59, 0.292]
          - [1.477, 0.411]
          - [0.348, 0.174]
          - [1.206, 0.329]
          - [-0.528, -0.05]
          - [0.276, 0.097]
          - [0.197, 0.134]
          - [0.485, -0.077]
          - [0.243, 0.161]
          - [0.346, 0.249]
          - [1.27, 0.227]
          - [0.592, 0.221]
          - [0.957, 0.411]
          - [0.565, 0.092]
          - [0.304, 0.243]
          - [0.136, 0.102]
          - [0.111, 0.371]
          - [0.906, 0.163]
          - [0.713, 0.212]
          - [0.646, -0.05]
          - [0.343, 0.153]
          - [0.658, 0.098]
          - [1.438, 0.267]
          - [0.038, 0.129]
          - [0.296, 0.218]
          - [0.273, 0.079]
          - [0.28, 0.135]
          - [0.168, 0.11]
          - [0.739, 0.247]
          - [0.75, 0.242]
          - [0.342, 0.118]
          - [0.51, 0.258]
          - [1.063, 0.4]
          - [0.137, 0.133]
          - [0.379, 0.104]
          - [-0.015, 0.473]
          - [-0.028, -0.01]
          - [0.396, 0.382]
          - [0.242, -0.15]
          - [0.312, 0.155]
          - [0.33, 0.042]
          - [0.292, 0.325]
          - [0.442, 0.627]
          - [0.796, 0.125]
          - [0.899, 0.159]
          - [0.487, 0.245]
          - [0.75, 0.28]
          - [0.582, 0.054]
          - [1.138, 0.347]
          - [0.718, 0.102]
          - [0.442, 0.185]
          - [0.682, 0.105]
          - [0.39, 0.027]
          - [0.124, 0.124]
          - [1.157, 0.417]
          - [0.261, 0.123]
          - [1.127, 0.23]
          - [0.06, 0.367]
          - [0.69, 0.103]
          - [0.041, 0.134]
          - [1.137, 0.241]
          - [0.259, 0.316]
          - [0.903, 0.188]
          - [0.365, 0.191]
          - [0.219, 0.132]
          - [0.41, 0.172]
          - [0.545, 0.047]
          - [0.836, 0.17]
          - [0.528, 0.144]
          - [0.67, 0.241]
          - [0.323, 0.292]
          - [1.021, 0.341]
          - [0.376, 0.111]
          - [0.313, 0.096]
          - [0.342, 0.236]
          - [0.516, 0.15]
          - [1.335, 0.61]
          - [0.704, 0.262]
          - [0.232, 0.132]
          - [0.531, 0.196]
          - [0.818, 0.182]
          - [0.578, 0.196]
          - [0.02, 0.468]
          - [0.606, 0.169]
          - [0.224, 0.536]
          - [0.699, 0.238]
          - [0.529, 0.161]
          - [0.727, 0.09]
          - [0.396, 0.144]
          - [0.345, 0.179]
          - [0.416, 0.087]
          - [0.234, 0.132]
          - [0.655, 0.225]
          - [-0.054, 0.305]
          - [-0.01, 0.112]
          - [0.283, 0.182]
          - [0.509, 0.317]
          - [0.651, 0.293]
          - [0.46, 0.184]
          - [0.795, 0.199]
          - [0.279, 0.17]
          - [0.694, 0.259]
          - [0.192, 0.098]
          - [1.396, -0.011]
          - [0.414, 0.14]
          - [0.094, 0.078]
          - [1.135, 0.433]
          - [0.24, 0.472]
          - [0.318, 0.159]
          - [0.607, 0.151]
          - [0.244, 0.093]
          - [1.207, 0.167]
          - [0.696, 0.072]
          - [1.272, 0.488]
          - [0.425, 0.224]
          - [1.309, 0.172]
          - [0.392, 0.18]
          - [0.688, 0.19]
          - [1.727, 0.533]
          - [0.214, 0.122]
          - [0.385, 0.459]
          - [0.198, 0.433]
          - [0.323, 0.1]
          - [-0.151, 0.354]
          - [0.771, 0.081]
          - [1.265, 0.466]
          - [0.268, 0.277]
          - [0.155, 0.118]
          - [0.338, 0.111]
          - [0.421, 0.34]
          - [0.302, 0.156]
          - [0.752, 0.226]
          - [-0.003, 0.086]
          - [0.235, 0.253]
          - [0.446, 0.1]
          - [0.368, 0.373]
          - [0.714, 0.253]
          - [0.46, -0.129]
          - [0.367, 0.154]
          - [0.098, 0.272]
          - [1.262, 0.463]
          - [0.684, -0.074]
          - [0.351, 0.168]
          - [0.928, 0.268]
          - [0.61, 0.033]
          - [0.662, 0.239]
          - [0.095, 0.191]
          - [0.522, 0.185]
          - [0.67, 0.241]
          - [0.572, 0.044]
          - [0.32, 0.283]
          - [0.981, 0.349]
          - [0.384, 0.142]
          - [0.346, 0.115]
          - [0.472, 0.187]
          - [0.912, 0.326]
          - [0.017, 0.0]
          - [0.737, 0.233]
          - [0.376, 0.173]
          - [2.356, 0.472]
          - [0.687, 0.204]
          - [0.113, 0.28]
          - [0.016, 0.029]
          - [1.59, 0.401]
          - [0.044, 0.132]
          - [-0.297, 0.144]
          - [0.028, 0.123]
          - [-0.18, 0.16]
          - [0.486, 0.203]
          - [0.838, 0.255]
          - [0.485, 0.583]
          - [0.876, 0.337]
          - [0.787, 0.142]
          - [0.862, 0.211]
          - [0.644, 0.238]
          - [0.781, 0.245]
          - [0.967, 0.2]
          - [0.408, -0.167]
          - [0.439, 0.162]
          - [0.385, 0.156]
          - [0.754, 0.295]
          - [0.213, 0.177]
          - [0.566, -0.127]
          - [0.561, 0.237]
          - [1.01, 0.155]
          - [0.27, 0.2]
          - [0.214, 0.152]
          - [0.843, 0.279]
          - [0.746, 0.174]
          - [0.336, 0.26]
          - [0.234, 0.13]
          - [1.095, 0.231]
          - [0.22, 0.111]
          - [0.143, 0.088]
          - [0.798, 0.234]
          - [0.199, 0.208]
          - [0.449, 0.151]
          - [0.827, 0.11]
          - [0.351, 0.152]
          - [0.14, -0.03]
          - [0.591, 0.463]
      - label: "SpeX field T4-T9 spectra through the Roman filters, with the A4 offsets (53)"
        color: '#16a34a'
        style: points
        points:
          - [2.55, -0.651]
          - [2.369, -0.508]
          - [2.497, -0.584]
          - [2.77, -0.886]
          - [2.713, -0.395]
          - [2.965, -1.036]
          - [2.559, -0.329]
          - [2.533, -0.378]
          - [3.218, -0.824]
          - [2.537, -0.503]
          - [2.578, -0.425]
          - [2.763, -0.925]
          - [2.85, -0.589]
          - [2.702, -0.617]
          - [2.748, -0.466]
          - [2.516, -0.459]
          - [2.415, -0.406]
          - [2.419, -0.527]
          - [2.529, -0.414]
          - [2.444, -0.036]
          - [2.769, -0.279]
          - [3.025, -0.621]
          - [2.594, -0.349]
          - [2.627, -0.584]
          - [2.648, -0.558]
          - [2.714, -0.816]
          - [2.796, -0.927]
          - [2.622, -0.599]
          - [2.809, -0.385]
          - [2.975, -0.358]
          - [2.757, -0.546]
          - [2.614, -0.451]
          - [2.497, -0.574]
          - [2.407, -0.559]
          - [2.544, -0.552]
          - [2.688, -0.774]
          - [2.616, -0.639]
          - [3.025, -0.782]
          - [2.602, -0.531]
          - [2.336, -0.465]
          - [2.442, -0.432]
          - [2.334, -0.56]
          - [2.378, -0.337]
          - [2.416, -0.356]
          - [2.536, -0.582]
          - [2.243, -0.606]
          - [2.072, -0.451]
          - [2.485, -0.654]
          - [2.588, -0.534]
          - [2.652, -0.391]
          - [2.816, -0.367]
          - [2.935, -0.656]
          - [2.557, -0.448]
      - label: "Tier B, F087 measured (F158 >= 25)"
        color: '#f59e0b'
        style: points
        points:
          - [2.828, -0.67, 0.027]
          - [3.247, -1.142, 0.046]
          - [2.36, -0.965, 0.032]
          - [3.482, -0.662, 0.024]
          - [2.503, -0.625, 0.029]
          - [2.474, -0.625, 0.034]
          - [2.795, -0.748, 0.044]
          - [2.93, -0.854, 0.039]
          - [2.605, -0.757, 0.073]
          - [2.182, -0.704, 0.073]
          - [2.854, -0.945, 0.068]
          - [2.275, -0.887, 0.096]
      - label: "Tier B, F087 a 2-sigma limit (x is a lower limit)"
        color: '#fcd34d'
        style: points
        points:
          - [2.15, -0.586, 0.043]
          - [2.171, -0.507, 0.043]
          - [2.518, -0.476, 0.091]
      - label: "Tier A (F158 < 25); tier C has no F087 and is not shown"
        color: '#b91c1c'
        style: points
        points:
          - [2.663, -0.651, 0.009]
          - [2.656, -0.757, 0.011]
          - [2.818, -0.782, 0.011]
          - [2.911, -0.698, 0.016]
          - [2.611, -0.448, 0.015]
          - [2.781, -0.858, 0.039]
          - [2.612, -0.468, 0.016]
          - [2.648, -0.603, 0.023]
          - [2.59, -0.519, 0.02]
reproduce:
  command: "python -I tools/pf_entry.py <repo_root>   # last step; the full order is under Reproduce, run from a folder holding tools/ (these scripts) and pf/ (inputs)"
  files:
    - path: findings/code/roman-pfac-t-dwarf-candidates/catalog.csv
      label: "The 26 candidates: positions, forced photometry and colours with errors, size, photometric types, distances, galaxy/quasar fits, grism coverage"
    - path: findings/code/roman-pfac-t-dwarf-candidates/left_out.csv
      label: "Everything left out, with the reason (stage-2 failures, post-inspection removals, Q5-only failures, the romancal 1.0.x cells)"
    - path: findings/code/roman-pfac-t-dwarf-candidates/PLAN.md
      label: "Pre-registered plan with dated amendments and notes (what came after inspection is marked)"
    - path: findings/code/roman-pfac-t-dwarf-candidates/STEELMAN.md
      label: "The strongest case against the claim, tested point by point"
    - path: findings/code/roman-pfac-t-dwarf-candidates/exposures_extract.csv
      label: "Program-1084 exposures after the last catalogue (2026-12-06/07) and the program-1088 grism/prism exposures, from the exposure list"
    - path: findings/code/roman-pfac-t-dwarf-candidates/inventory.py
      label: "Script: inventory.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/exposures.py
      label: "Script: exposures.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_footers.py
      label: "Script: pf_footers.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_fetch.py
      label: "Script: pf_fetch.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_merge.py
      label: "Script: pf_merge.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_calib.py
      label: "Script: pf_calib.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_vercross.py
      label: "Script: pf_vercross.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_vercross2.py
      label: "Script: pf_vercross2.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_templates.py
      label: "Script: pf_templates.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_library.py
      label: "Script: pf_library.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_locus.py
      label: "Script: pf_locus.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_select.py
      label: "Script: pf_select.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_recall.py
      label: "Script: pf_recall.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_contam.py
      label: "Script: pf_contam.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_stamps.py
      label: "Script: pf_stamps.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_forced.py
      label: "Script: pf_forced.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_stage2.py
      label: "Script: pf_stage2.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_nbr_any.py
      label: "Script: pf_nbr_any.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_type.py
      label: "Script: pf_type.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_size.py
      label: "Script: pf_size.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_final.py
      label: "Script: pf_final.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_dwide.py
      label: "Script: pf_dwide.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_r50.py
      label: "Script: pf_r50.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_size_null.py
      label: "Script: pf_size_null.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_leftout.py
      label: "Script: pf_leftout.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_splithalf.py
      label: "Script: pf_splithalf.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_margins.py
      label: "Script: pf_margins.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_contam_sed.py
      label: "Script: pf_contam_sed.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_contam_sed_prior.py
      label: "Script: pf_contam_sed_prior.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_contam_lines.py
      label: "Script: pf_contam_lines.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_f087rate.py
      label: "Script: pf_f087rate.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_pm.py
      label: "Script: pf_pm.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_pm_parallax.py
      label: "Script: pf_pm_parallax.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_known.py
      label: "Script: pf_known.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_known_hits.py
      label: "Script: pf_known_hits.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_known_complete.py
      label: "Script: pf_known_complete.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_ucd.py
      label: "Script: pf_ucd.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_g1088.py
      label: "Script: pf_g1088.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_sheet.py
      label: "Script: pf_sheet.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_montage.py
      label: "Script: pf_montage.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_cutout.py
      label: "Script: pf_cutout.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_entry.py
      label: "Script: pf_entry.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/stage1_edgefix.csv
      label: "Output: stage1_edgefix.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pfac_transients.csv
      label: "Output: pfac_transients.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/size.txt
      label: "Output: size.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/contam_lines.txt
      label: "Output: contam_lines.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/select.txt
      label: "Output: select.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/recall_folded.txt
      label: "Output: recall_folded.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/contam.txt
      label: "Output: contam.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/locus_primary.txt
      label: "Output: locus_primary.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/vercross.txt
      label: "Output: vercross.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/vercross2.txt
      label: "Output: vercross2.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/size_null.txt
      label: "Output: size_null.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/r50_cand.csv
      label: "Output: r50_cand.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/splithalf.txt
      label: "Output: splithalf.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/margins.txt
      label: "Output: margins.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/contam_sed.txt
      label: "Output: contam_sed.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/contam_sed_fit.csv
      label: "Output: contam_sed_fit.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/contam_sed_prior.txt
      label: "Output: contam_sed_prior.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/f087rate.txt
      label: "Output: f087rate.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known_fast.txt
      label: "Output: known_fast.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known_ctl.txt
      label: "Output: known_ctl.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known.txt
      label: "Output: known.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known2.txt
      label: "Output: known2.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known3.txt
      label: "Output: known3.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known4.txt
      label: "Output: known4.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known_hits.txt
      label: "Output: known_hits.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/known_complete.txt
      label: "Output: known_complete.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/g1088_coverage.txt
      label: "Output: g1088_coverage.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pm.txt
      label: "Output: pm.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pm_parallax.txt
      label: "Output: pm_parallax.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/nbr_any.txt
      label: "Output: nbr_any.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/leftout_q5.txt
      label: "Output: leftout_q5.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/stage2.csv
      label: "Output: stage2.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/stage2_visual.csv
      label: "Output: stage2_visual.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/forced4_bands.csv
      label: "Output: forced4_bands.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/cutout_311.txt
      label: "Output: cutout_311.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/ucd.txt
      label: "Output: ucd.txt"
  repo: null
  data_inputs: "Roman WFI program 1084 L4 per-visit skycell catalogues (columns read by HTTP range) and L3 per-visit skycell coadds (101 x 101 px stamps read by HTTP range) from the STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1084/); L2 WCS headers of programs 1084 and 1088 (exposure list and grism coverage only); SPLAT (github.com/aburgasser/splat) Roman WFI filter curves and SpeX prism spectra; SIMBAD and VizieR (CfA mirrors), Gaia DR3 (ESA TAP), CatWISE2020 (IRSA TAP). About 4.5 GB of catalogue columns, not kept in the repo."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument: program 1084 (PFAC deep field, 2026-10-01 to 2026-12-01 in the catalogues used); program 1088 (grism and prism, 2026-10-17)"
  measured_by: "Roman SOC pipeline (romancal 1.2.0 catalogues and coadds); forced photometry, selection, typing and every control by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Roman WFI program 1084 (PFAC deep field)"
  release: "romancal 1.2.0 products as listed in the STScI open-data bucket on 2026-12-10 UTC"
  usage_rules: "Public files in the STScI open-data bucket"
known_check:
  date: "2026-12-11"
  sources:
    - "SIMBAD (CfA mirror TAP, 3\"): none for 26 of 26. Gaia DR3 (ESA TAP, 2\"): none for 26 of 26. CatWISE2020 (IRSA TAP, 3\"): none for 26 of 26. Positive control on the same code path: TYC 4436-111-1 and Gaia DR3 1652370022960486016 (G 20.5) in the field were returned by SIMBAD (2/2), Gaia (2/2) and CatWISE (2/2)"
    - "VizieR all-catalogue cone of 2\" (CfA mirror): answered for all 26 (19 in the first and 7 in the fourth of four runs started 01:25, 02:35, 02:57 and 03:50 UTC on 2026-12-11, during a VizieR outage; each status is re-derived from the raw replies, so an outage reply counts as a failure, not as 'none'), with no sign of a cut-off reply (known_complete.txt). Rows within 2\": VI/42 (a constellation look-up table) at every answered position; at 37y67_2686, I/350/comscanl 1.614\" away, a record of where Gaia was pointing (scanning law), not a source; at 35y70_1472, APM-North EO0756-0060503 1.948\" away, a blue-plate detection (B 21.28; red plate at its limit) with no Roman source within 4\" brighter than F087 24.33, so not this object, whose B - F129 would be -3.4"
    - "Targeted 5\" VizieR cones (CfA mirror) on 5 ultracool-dwarf catalogues (Best+ 2018 Pan-STARRS1 ultracool dwarfs (J/ApJS/234/1); Skrzypek+ 2016 UKIDSS LAS L/T dwarfs (J/A+A/589/A49); Carnero Rosell+ 2019 DES ultracool dwarfs (J/MNRAS/489/5301); Kirkpatrick+ 2021 20 pc L/T/Y census (J/ApJS/253/7); Best+ 2021 volume-limited ultracool dwarfs (J/AJ/161/42)), with a positive control for each of their 11 object tables: the same cone at the table's own first row must return that row. Every control passed and all 26 queries were processed for every catalogue: no row within 5\" of any candidate. A reply that did not echo the query position was treated as a failure and repeated, because during the outage the mirror also sent empty replies for queries it never ran (ucd.txt)"
    - "Legacy Surveys DR9: the field is covered (a g, r, z cutout has data everywhere), but the candidates are far below its depth, so its catalogue is not used as evidence (the Data Lab catalogue service was also failing with pool timeouts)"
    - "Literature and Skydex (arXiv abstract searches and a Skydex search, 2026-12-10/11): no search for T dwarfs in Roman data found. arXiv:2612.08216 gives synthetic Roman colours of brown dwarfs; arXiv:2611.31352 simulates quasar selection with the Roman grism, including separation from M/L/T dwarfs, and names no PFAC object. Skydex has no T dwarf from Roman data"
  result: "No catalogue checked lists any of the 26. None of them reaches these magnitudes, so this is expected and is not evidence of novelty."
reported_to: "not yet"
---

## Evidence

**Data.**
- Roman WFI program 1084 imaged the PFAC deep field (Galactic latitude +31 deg) in F087, F106, F129, F158 and F184. The catalogues used span 2026-10-01 to 2026-12-01.
- Visits per band:

  | Band | Visits | Dates |
  |---|---|---|
  | F087 | 1 | 1 |
  | F106 | 5 | 2 |
  | F129 | 7 | 4 |
  | F158 | 49 | 9 |
  | F184 | 12 | 8 |

- Later exposures are not used: 8 F087 (2026-12-06), 16 F158 (2026-12-07) and 16 prism (2026-12-06). When the data were listed (2026-12-10 UTC) they had L2 images and, for F087 and F158, 432 per-exposure catalogues, but no skycell catalogues or coadds.
- The search used the public per-visit skycell catalogues (L4) and coadds (L3) of the 111 skycells processed with romancal 1.2.0: 0.4034 deg2 with detections in all five bands, holding 1,605,560 sources.
- The other 80 skycells, processed with romancal 1.0.x (0.28 deg2), measure the same compact sources 0.11-0.25 mag differently per band. They were set aside before any selection was run.

**Rule, frozen before any candidate was viewed** (PLAN.md; every amendment is dated there).

*Stage 1* works on the catalogues. A source must satisfy all of the following:
- detected in F158 in >= 2 visits on >= 2 dates, and in F129 and F184;
- S/N >= 10 in F129, F158 and F184;
- median F158 half-light radius 0.08-0.17" (the upper bound applies only at F158 < 24);
- constant flux across visits (chi2 p >= 0.001 in F129, F158 and F184);
- F129 - F158 <= 0 and F158 - F184 <= -0.2695 (methane absorption);
- F106 - F129 >= 0.1656 and F087 - F129 >= 1.9156 where F106 or F087 is detected (S/N >= 5). This very red optical slope separates T dwarfs from emission-line galaxies at z ~ 1-2. A missing F087 or F106 detection is settled in stage 2.

The thresholds were set from SpeX T4-T9 library spectra passed through the Roman filter curves, and from published T-subdwarf colours (for F106 - F129). Offsets between these data and the templates were then measured on 4,152 M dwarfs. Those above the pre-declared 0.03 mag were applied (F106 - F129 -0.0844, F158 - F184 +0.0305).

*Stage 2* re-measures every stage-1 source with forced 0.2" aperture photometry. It uses the L3 stamps of the covering visits: all visits in F087, F106, F129 and F184, and the 6 deepest in F158.
- The colour cuts are applied again. F087 and F106 enter as measured values (S/N >= 3) or as 2-sigma limits.
- The F129 visits must agree with each other.
- Without its highest-S/N visit, a source must still have S/N >= 5 in F158 and in F184.
- Five listed vetoes are checked on the stamps: diffraction spikes or bright stars, blends, knots of galaxies, edges or masks, and published PFAC transients.

*Count trail:*
- 1,605,560 five-band sources -> 43 pass stage 1 -> 28 pass the automatic stage 2 -> 26 after the visual veto of 37y68_1154 (a knot of a galaxy) and the blend veto of 42y63_5271.
- Two changes were made after the first stage-2 pass, and both only removed sources:
  - the forced photometry now accepts a visit when the pixels inside the aperture are good. It had rejected 44y68_1184's only F087 visit for masked pixels further out; with F087 measured, 1184 fails the F087 rule;
  - the blend veto, first coded on F158 only, is applied in every band. It caught 5271's F087-only neighbour.

**Expected number.**
- Method: a recall simulation of SpeX T dwarfs through the stage-1 rule, with the measured pass rates of the size and constancy cuts folded in, times the Kirkpatrick et al. 2021 space densities in the Aganze et al. 2022 disk model.
- Expected: 34.7 T4-T9 dwarfs at stage 1. Over scale heights of 119-324 pc and thick-disk fractions of 0-12% the range is 8.0-67.3; with the +-0.25 mag flux-scale uncertainty it is 7.5-81.8.
- Observed: 43, which passes the pre-declared gate (not above 3x the upper end, nor far below the lower end). This says the count is plausible, not that any object is a T dwarf.

**Galaxies and quasars, the main alternative, tested in reverse.** Rather than showing that typical templates miss the box, we searched for any model that gets in.

The model grids (every model gets the same data-minus-template offsets as the T templates):
- 1,713,600 galaxy models: redshift 0.05-10, UV slope -3 to +1, 4000 A break 1-3, A_V 0-5, nebular lines up to EW([OIII]) 3000 A rest.
- 9,000 quasar models: power laws with broad lines and IGM absorption.

What gets into the box:
- **Quasars:** 0 pass all four colour cuts.
- **Galaxies:** 1,138 pass, all at z 1.10-1.85 and all with EW([OIII]) >= 1000 A. At 1000 A they also need a 4000 A break of 3.0. Strong nebular lines do it, in filters that depend on redshift: at z 1.10-1.15 (155 models) [OIII] falls in F106 and Halpha in F129; at z 1.40-1.55 (684 models) [OIII] falls in F129 and Halpha in F158; at z 1.75-1.80 (215 models) [OIII] falls in F129 and Halpha in F184; at z 1.85 (84 models) [OIII] falls in F158 and Halpha in F184.
- **Without the F087 cut**, another 1,907 galaxies would pass (z 1.10-1.90).

Next, each candidate's own four colours were fitted with the same errors, the same 0.05 mag allowance and the same treatment of limits as the T-template fit. The table gives the chi2 difference, galaxy or quasar minus T:

| | Quasars | Any galaxy | Plausible galaxies only |
|---|---|---|---|
| Tier A | smallest +109.5 | median +18.8, smallest +6.4 | median +44.4, smallest +18.0 |
| Tier B | smallest +7.9 | 2 fit a galaxy at least as well (43y66_2466 and 39y70_2413); 3 more within 4 (39y67_3769, 43y66_2740 and 36y67_4773) | median +12.5, smallest +4.4 |
| Tier C | | fit as well as T templates | fit as well as T templates |

- "Plausible" excludes galaxies that combine EW([OIII]) >= 1000 A with a 4000 A break > 1.5 or A_V > 1 (1,040,400 models remain). This restriction is a judgment.
- Every best-fitting galaxy for tier A needs a 4000 A break of 3.0 (the grid edge) with EW([OIII]) 2000-3000 A.
- For tier A the best quasars sit at z 6.85-7.05, the classic T-dwarf mimic, and still fail.

**Galaxies do reach the methane colours, and F087 removes them.**
- Of 31 stage-1 sources that pass every other automatic stage-2 test and have F087 pixels, the F087 rule alone removed 5 (16%; 95% interval 5%-34%).
- 2 of those are resolved galaxies that pass the methane cuts: 41y68_1775 (r50 0.21", F087-F129 1.80 at S/N 6.4); 40y70_8581 (r50 0.29", F087-F129 0.73 at S/N 10.5).
- At that rate the two tier-C candidates, which have no F087 pixels, carry about 0.3 expected interlopers between them.

**Noise and calibration.**
- Bright sources degraded to stage-1 depth predict that noise alone scatters about 0.8 compact and 1.0 extended sources into the stage-1 box. Stage 2 then re-measured every colour independently.
- Tier-A colours sit inside every cut by at least 0.16 mag:

  | Cut | Smallest tier-A margin |
  |---|---|
  | C1 (F129 - F158) | 0.19 mag (12.5 sigma) |
  | C2 (F158 - F184) | 0.18 mag (11.9 sigma) |
  | C3 (F106 - F129) | 0.16 mag (4.2 sigma) |
  | C4 (F087 - F129) | 0.67 mag (5.0 sigma) |

  The two romancal versions differ by up to 0.14 mag in a colour (F106-F129), only 0.02 mag less than the smallest tier-A margin, which is in that same colour. Within romancal 1.2.0, overlapping skycells agree to 0.003-0.013 mag per band (vercross2.txt), far below every tier-A margin.
- Tier B is tighter: 39y70_2413 and 36y67_4773 pass the F087 rule by only 1.0 sigma each.

**Size.**
- 21 of the 26 have a median F158 half-light radius inside the stellar window (0.115-0.135"). The window was chosen after the size histograms were seen.
- Stage 2 left only compact sources (it removed every stage-1 source with r50 > 0.17"), so the fair comparison is with compact sources (r50 <= 0.17") that pass the same quality cuts at the same F158. P is the exact chance of at least that many in the window, given each candidate's own magnitude bin:

  | Sample | In the window | Expected | P |
  |---|---|---|---|
  | All 26 | 21 | 7.6 | 2.0e-9 |
  | Tier A (F158 < 25) | 9 of 9 | 5.0 | 3.5e-3 |
  | F158 >= 25 | 12 of 17 | 2.6 | 3.4e-7 |

  Against all quality-passing sources, without the r50 restriction, 3.0 would be expected in the window (P 1.1e-23).
- For tier A the test is weaker but still significant: 60.5-85.0% of compact sources sit in the window below F158 = 24.5, but only 38.4% at 24.5-25, where 4 of the 9 lie.
- The faint candidates are far more concentrated in the window than faint compact sources in general. Individually, though, a compact galaxy can still fall in the window at those magnitudes.

**Repeatability and artefacts.**
- Recomputing F129 - F158 and F158 - F184 from the earlier and the later half of each candidate's visits keeps 26 of 26 inside both cuts. No early-late difference exceeds 3 sigma in either colour, and the chi2 of the differences is 35.3 and 33.7 for 26 dof.
- Every candidate is detected on >= 2 dates in F158 and survives removal of its best visit.
- No candidate lies within 1" of a published PFAC transient.

## Measured

Forced 0.2" aperture photometry (AB; F129 and the colours are forced, F158 is the catalogue mean used for the tiers). Errors are 1 sigma. r50 is the median F158 half-light radius over 12-44 visits, with its standard error. The last column is the number of program-1088 grism exposures covering the position.

| tier | name | RA | Dec | F129 | F158 | F129-F158 | F158-F184 | F106-F129 | F087-F129 | r50 (") | grism exp. |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A | 41y66_311 | 263.19005 | +73.07906 | 22.04 | 22.53 | -0.47 +- 0.01 | -0.65 +- 0.01 | 0.44 +- 0.03 | 2.66 +- 0.04 | 0.131 +- 0.001 | 45 |
| A | 39y69_515 | 263.87150 | +73.29238 | 23.08 | 23.57 | -0.47 +- 0.01 | -0.76 +- 0.01 | 0.49 +- 0.03 | 2.66 +- 0.05 | 0.125 +- 0.001 | 30 |
| A | 42y67_764 | 262.92659 | +73.16300 | 23.09 | 23.58 | -0.49 +- 0.01 | -0.78 +- 0.01 | 0.50 +- 0.03 | 2.82 +- 0.05 | 0.128 +- 0.001 | 30 |
| A | 40y69_845 | 263.48116 | +73.34150 | 23.54 | 24.00 | -0.48 +- 0.01 | -0.70 +- 0.02 | 0.56 +- 0.03 | 2.91 +- 0.08 | 0.125 +- 0.002 | 20 |
| A | 38y67_1298 | 264.09259 | +73.15676 | 24.28 | 24.46 | -0.19 +- 0.01 | -0.45 +- 0.01 | 0.42 +- 0.03 | 2.61 +- 0.12 | 0.122 +- 0.001 | 30 |
| A | 42y64_5994 | 262.90002 | +72.94576 | 24.48 | 24.90 | -0.41 +- 0.02 | -0.86 +- 0.04 | 0.32 +- 0.04 | 2.78 +- 0.12 | 0.121 +- 0.003 | 30 |
| A | 35y66_1274 | 264.80448 | +73.05609 | 24.49 | 24.75 | -0.26 +- 0.01 | -0.47 +- 0.02 | 0.50 +- 0.03 | 2.61 +- 0.09 | 0.123 +- 0.001 | 30 |
| A | 32y66_1495 | 265.48355 | +73.06806 | 24.52 | 24.88 | -0.36 +- 0.02 | -0.60 +- 0.02 | 0.39 +- 0.03 | 2.65 +- 0.15 | 0.126 +- 0.003 | 15 |
| A | 35y66_1238 | 264.68078 | +73.04257 | 24.70 | 24.99 | -0.28 +- 0.02 | -0.52 +- 0.02 | 0.48 +- 0.03 | 2.59 +- 0.11 | 0.124 +- 0.001 | 40 |
| B | 35y69_1720 | 264.89660 | +73.30423 | 24.63 | 25.04 | -0.45 +- 0.02 | -0.67 +- 0.03 | 0.41 +- 0.04 | 2.83 +- 0.13 | 0.124 +- 0.001 | 25 |
| B | 35y70_1472 | 264.91068 | +73.35890 | 24.66 | 25.16 | -0.50 +- 0.02 | -1.14 +- 0.05 | 0.46 +- 0.05 | 3.25 +- 0.25 | 0.115 +- 0.002 | 10 |
| B | 37y65_2125 | 264.36650 | +72.98283 | 24.72 | 25.17 | -0.45 +- 0.02 | -0.96 +- 0.03 | 0.45 +- 0.03 | 2.36 +- 0.12 | 0.120 +- 0.003 | 20 |
| B | 34y68_1578 | 265.11443 | +73.19025 | 24.75 | 25.17 | -0.42 +- 0.02 | -0.66 +- 0.02 | 0.48 +- 0.04 | 3.48 +- 0.27 | 0.118 +- 0.002 | 45 |
| B | 43y68_1098 | 262.82726 | +73.23228 | 24.82 | 25.22 | -0.40 +- 0.02 | -0.62 +- 0.03 | 0.38 +- 0.05 | 2.50 +- 0.15 | 0.123 +- 0.002 | 20 |
| B | 40y66_2312 | 263.61001 | +73.07103 | 25.12 | 25.45 | -0.36 +- 0.02 | -0.59 +- 0.04 | 0.45 +- 0.04 | > 2.15 (2 sigma) | 0.129 +- 0.003 | 25 |
| B | 40y68_2682 | 263.42681 | +73.26194 | 25.19 | 25.58 | -0.38 +- 0.02 | -0.63 +- 0.03 | 0.50 +- 0.05 | 2.47 +- 0.14 | 0.121 +- 0.001 | 45 |
| B | 36y65_2596 | 264.48623 | +72.99546 | 25.20 | 25.63 | -0.41 +- 0.02 | -0.75 +- 0.04 | 0.42 +- 0.04 | 2.80 +- 0.34 | 0.119 +- 0.003 | 30 |
| B | 37y67_2686 | 264.40592 | +73.12157 | 25.21 | 25.65 | -0.49 +- 0.02 | -0.85 +- 0.04 | 0.47 +- 0.04 | 2.93 +- 0.29 | 0.112 +- 0.003 | 45 |
| B | 35y71_768 | 264.84532 | +73.40156 | 25.34 | 25.85 | -0.48 +- 0.03 | -0.76 +- 0.07 | 0.51 +- 0.08 | 2.60 +- 0.29 | 0.104 +- 0.002 | 10 |
| B | 39y70_2413 | 263.72372 | +73.40833 | 25.37 | 25.84 | -0.46 +- 0.04 | -0.70 +- 0.07 | 0.51 +- 0.08 | 2.18 +- 0.27 | 0.131 +- 0.005 | 10 |
| B | 39y67_3769 | 263.73137 | +73.16078 | 25.44 | 25.92 | -0.54 +- 0.03 | -0.94 +- 0.07 | 0.58 +- 0.05 | 2.85 +- 0.34 | 0.139 +- 0.005 | 35 |
| B | 43y66_2466 | 262.77548 | +73.09650 | 25.48 | 25.76 | -0.28 +- 0.02 | -0.51 +- 0.04 | 0.57 +- 0.09 | > 2.17 (2 sigma) | 0.127 +- 0.005 | 30 |
| B | 36y67_4773 | 264.44117 | +73.14644 | 26.02 | 26.41 | -0.44 +- 0.04 | -0.89 +- 0.10 | 0.51 +- 0.06 | 2.28 +- 0.35 | 0.131 +- 0.005 | 40 |
| B | 43y66_2740 | 262.81871 | +73.13241 | 26.05 | 26.20 | -0.17 +- 0.05 | -0.48 +- 0.09 | 0.41 +- 0.15 | > 2.52 (2 sigma) | 0.124 +- 0.005 | 30 |
| C | 32y68_2136 | 265.63555 | +73.17596 | 25.32 | 25.81 | -0.45 +- 0.06 | -0.55 +- 0.09 | 0.60 +- 0.07 | no data | 0.155 +- 0.007 | 0 |
| C | 34y64_3321 | 264.89554 | +72.95207 | 25.90 | 26.32 | -0.32 +- 0.03 | -0.48 +- 0.07 | 0.61 +- 0.08 | no data | 0.116 +- 0.004 | 25 |

The cutout shows 41y66_311 in the deepest single visit of each band, all five frames on one brightness scale (forced fluxes F087 479, F106 3614, F129 5639, F158 3630, F184 1894 nJy). It is faint in F087, brightest in F129 and fainter again in F184: the T-dwarf pattern.

## Inferred

Photometric types and distances, assuming single field T dwarfs:
- **Type:** the best of 219 SpeX library spectra (214 field, 5 subdwarf; those with all four colours), fitted over the four colours with a 0.05 mag allowance. The range covers spectra within delta-chi2 2.3.
- **Distance:** from the Dupuy & Liu 2012 MKO J absolute magnitudes (rms 0.39 mag), converted to F129 with synthetic F129 - J colours. The range adds the photometric error and the +-0.25 mag flux-scale uncertainty, as an envelope over the fitted type range.
- **Widened ranges:** where <= 3 library spectra set the type range, the distance range is widened by +-1 subtype.
- **Height above the plane:** Z = d sin b + 27 pc.

The table also gives the chi2 excess of the best plausible galaxy, the best galaxy of any kind and the best quasar over the T-template fit. P(point) is quoted for tier A only; its model was chosen after inspection.

| tier | name | type (range) | chi2 (4 colours) | d (pc) | d range (pc) | Z (pc) | P(point) | galaxy, plausible | galaxy, any | quasar | flags |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A | 41y66_311 | T6 (T5-T6) | 1.6 | 213 | 126-344 (widened) | 138 | 0.94 | +44.4 | +6.4 | +247.5 |  |
| A | 39y69_515 | T6 (T6-T6) | 0.3 | 344 | 203-505 (widened) | 206 | 0.95 | +60.5 | +21.6 | +311.5 |  |
| A | 42y67_764 | T6 (T6-T6) | 3.5 | 346 | 204-508 (widened) | 206 | 0.95 | +91.0 | +31.0 | +333.7 |  |
| A | 40y69_845 | T6 (T6-T7) | 4.3 | 427 | 157-627 (widened) | 248 | 0.91 | +58.4 | +18.8 | +286.7 |  |
| A | 38y67_1298 | T4 (T4-T5) | 1.9 | 780 | 573-966 | 431 | 0.91 | +37.9 | +22.8 | +109.5 |  |
| A | 42y64_5994 | T6 (T6-T6) | 3.5 | 658 | 388-966 (widened) | 368 | 0.76 | +51.1 | +27.3 | +214.6 |  |
| A | 35y66_1274 | T5 (T5-T5) | 0.9 | 781 | 532-1063 (widened) | 432 | 0.76 | +22.5 | +14.8 | +144.3 |  |
| A | 32y66_1495 | T5 (T5-T6) | 1.6 | 793 | 540-981 | 438 | 0.44 | +18.0 | +9.2 | +161.1 |  |
| A | 35y66_1238 | T5 (T5-T6) | 1.3 | 861 | 587-1065 | 473 | 0.76 | +20.5 | +13.4 | +150.9 |  |
| B | 35y69_1720 | T8: (T8-T8) | 0.7 | 321 | 135-636 (widened) | 193 |  | +28.4 | +10.6 | +196.9 |  |
| B | 35y70_1472 | T8 (T8-T8) | 8.2 | 326 | 137-646 (widened) | 196 |  | +55.2 | +30.7 | +279.4 | flag: poor template fit (chi2 8.2 over 4 colours) |
| B | 37y65_2125 | T6 (T6-T7) | 12.4 | 735 | 433-910 | 408 |  | +37.3 | +10.2 | +294.8 | flag: poor template fit (chi2 12.4 over 4 colours) |
| B | 34y68_1578 | T8: (T8-T8) | 4.9 | 339 | 142-671 (widened) | 202 |  | +28.5 | +13.7 | +131.6 |  |
| B | 43y68_1098 | T5 (T5-T6) | 0.8 | 913 | 622-1131 | 500 |  | +12.5 | +6.8 | +136.2 |  |
| B | 40y66_2312 | T5 (T5-T6) | 0.5 | 1046 | 713-1295 | 569 |  | +8.8 | +7.7 | +46.6 | bright point source F158 19.7 at 5.3 arcsec at the stamp edge; not within 3 arcsec (veto a does not apply) |
| B | 40y68_2682 | T6 (T5-T6) | 1.0 | 913 | 738-1340 | 500 |  | +13.2 | +6.4 | +159.3 |  |
| B | 36y65_2596 | T6 (T6-T8) | 2.1 | 916 | 337-1134 | 502 |  | +15.5 | +10.1 | +133.7 |  |
| B | 37y67_2686 | T7 (T6-T7) | 1.1 | 669 | 540-1136 | 374 |  | +27.7 | +15.4 | +199.9 | flag: faint neighbours at 0.27 (0.17x F129 flux), 0.66 and 0.74 arcsec (0.4x F158); the latter two fall in the 0.6-0.9 arcsec background annulus; edge source measured in the overlapping cell |
| B | 35y71_768 | T6 (T6-T7) | 0.3 | 977 | 575-1210 | 533 |  | +10.9 | +5.6 | +111.0 |  |
| B | 39y70_2413 | T6 (T5-T6) | 2.1 | 990 | 799-1452 | 540 |  | +4.4 | -0.2 | +87.9 |  |
| B | 39y67_3769 | T7 (T6-T8) | 5.2 | 744 | 375-1263 | 413 |  | +10.2 | +0.5 | +173.9 |  |
| B | 43y66_2466 | T5 (T5-T7) | 2.3 | 1235 | 614-1529 | 667 |  | +11.1 | -1.3 | +29.1 |  |
| B | 36y67_4773 | T6 (T6-T7) | 2.4 | 1338 | 787-1657 | 720 |  | +5.4 | +3.9 | +97.2 |  |
| B | 43y66_2740 | T5 (T4-T5) | 1.3 | 1603 | 1294-2182 | 858 |  | +9.4 | +2.5 | +7.9 |  |
| C | 32y68_2136 | T6 (T5-T7) | 1.3 | 970 | 570-1425 | 530 |  | -0.9 | -0.9 | +18.8 | no F087 pixels (outside the single F087 visit's footprint): four-band candidate |
| C | 34y64_3321 | T7 (T5-T7) | 1.6 | 922 | 745-1857 | 505 |  | -1.0 | -1.0 | +18.4 | no F087 pixels (outside the single F087 visit's footprint): four-band candidate |

- Tier A spans T4-T6, at 213-861 pc (ranges 126-1065) and 138-473 pc above the plane.
- At these heights some could belong to the thick disk. Position alone does not decide this, and no population is claimed.
- Low-metallicity T subdwarfs have different colours and absolute magnitudes. The library holds only 5 subdwarf spectra, and without K-band (F213) data subdwarfs cannot be told apart here. Unresolved equal-mass binaries would be up to sqrt(2) farther.
- Distant T dwarfs have been found in HST parallel fields (Aganze et al. 2022, to ~400-800 pc) and in JWST deep fields. Skydex has one from JWST: cosmos2025-665004 ("Distant ~850 K late-T brown dwarf ~2,740 light-years away in JWST NIRSpec and 15-year motion"). We found no earlier search for T dwarfs in Roman data.

## Confidence

**Computed:**
- the selection and its count trail;
- the expected number;
- noise leakage;
- the galaxy and quasar model search and fits;
- both size nulls;
- the split-half test;
- the colour margins;
- the known-object checks with their positive controls.

**Judgment:** that tier A are T dwarfs. Every alternative we could test fails, but no spectrum has been taken or extracted. The "plausible galaxy" restriction is also a judgment. By tier:
- **Tier A (9):** the strongest.
  - Each has the half-light radius of a point source at magnitudes where the stellar ridge is distinct. P(point) is 0.44-0.95 (lowest 32y66_1495), from a model chosen after inspection.
  - The colours sit well inside the cuts.
  - Quasars and plausible galaxies fit far worse.
- **Tier B (15):** colour selected in all five bands, but size cannot confirm stellarity for any single one.
  - 2 fit an unrestricted galaxy model at least as well, and 3 more nearly as well.
  - 39y70_2413 and 36y67_4773 pass F087 by only 1.0 sigma each.
  - 37y65_2125 and 35y70_1472 fit the T templates poorly (chi2 12.4 and 8.2).
  - 37y67_2686 has faint neighbours.
- **Tier C (2):** four-band candidates with no F087 pixels. These data cannot separate them from extreme emission-line galaxies at z ~ 1-2.
- **Expected false positives:**
  - about 1.8 sources scattered into the stage-1 box by noise, before stage 2 re-measured every colour;
  - about 0.3 galaxy interlopers in tier C.
  - The tier-B galaxy-model ambiguity is not converted into a rate.

## Left out

All of these are listed in left_out.csv.
- **The romancal 1.0.x skycells** (80 cells, 0.28 deg2), because of their calibration offset. They were set aside before selection.
- **17 stage-1 sources that are not in the final list:**
  - 5 failed the F087 rule only. These are the near misses (F087 - F129; cut 1.9156): 33y65_4503 (1.87, a limit; r50 0.10"), 41y68_1775 (1.80; r50 0.21"), 44y68_1184 (1.69; r50 0.11"), 32y66_3214 (1.53, a limit; r50 0.14"), 40y70_8581 (0.73; r50 0.29"). 2 of those are non-constraining 2-sigma limits; 44y68_1184 is the source removed by the forced-photometry change above.
  - 10 failed other stage-2 tests, most of them several at once: colours re-measured outside the box (often F087 - F129 too small), F129 visits that disagree, or a blend (6 of the 10).
  - 37y68_1154 (visual veto: diffuse emission under it in F106/F129) and 42y63_5271 (a neighbour 0.27" away that is bright only in F087).
- **14 sources that pass every stage-1 condition except constancy across visits.** 13 are resolved. 1 is compact: 40y64_229 (F158 23.84, r50 0.128). These were not added.
- **Not used:**
  - K band (no F213 in PFAC);
  - proper motions: positions were tied to a frame of resolved galaxies, yet the galaxies themselves still show a median drift of +42.0 +- 0.2 mas/yr along grid y over the 61-day baseline (+32.8 for galaxies matched to the candidates' S/N). The frame's systematics exceed any signal, so the candidates' median motion (-28.4, +13.0 mas/yr) is not interpreted;
  - injection of fake T dwarfs into the pixels: recall is modelled at catalogue level;
  - a known T dwarf as a positive control: none lies in the field.

## Open questions

- **Spectra exist and would settle it.**
  - Program 1088 took 45 grism and 12 prism exposures (190 s each) at this pointing on 2026-10-17. They cover 25 of the 26 candidates and all 9 of tier A; 41y66_311 falls on 45 grism exposures (8,560 s) and 12 prism exposures.
  - Extracting them needs a dispersion/trace model, which the public WCS files do not carry.
  - Program 1084 itself took 16 prism exposures of 699 s on 2026-12-06, at 8 pointings across the field; their L2 calibrated files are public (288 detector files). Which candidates they cover has not been computed.
  - A methane spectrum, or emission lines, would confirm or refute each bright candidate directly.
- **The 2026-12-06 F087 exposures** are 294 s each, against 874-3074 s per skycell in the 2026-10-14 visit. Scaling the noise of 41y66_311's deepest F087 visit (16 nJy in 2562 s), one exposure reaches F087 ~26.5 (2 sigma). For the tier-C candidates (F129 25.32 and 25.90) that could reveal a galaxy-like F087 - F129 below 1.1 or 0.6, but not confirm the T-dwarf colour (>= 1.9156). Whether they cover the tier-C positions has not been computed.
- **Later Roman visits** could give proper motions, once the frame systematics above are solved.
- **The 80 romancal 1.0.x skycells** could be searched with their own calibration.

## Reproduce

Scripts are under `findings/code/roman-pfac-t-dwarf-candidates/`. Run them from a working folder with `tools/` (these scripts) and `pf/` (inputs), in this order:
1. **Catalogues:** `inventory.py` (bucket key lists), `exposures.py` (exposure list), `pf_footers.py`, `pf_fetch.py`, `pf_merge.py` (with PF_VERSION=1.2), `pf_calib.py`, `pf_vercross.py`, `pf_vercross2.py`.
2. **Templates:** `pf_templates.py`, `pf_library.py`, `pf_locus.py`.
3. **Stage 1 and controls:** `pf_select.py` (stage 1), `pf_recall.py` (expected number), `pf_contam.py` (noise leakage).
4. **Stage 2:** `pf_stamps.py`, `pf_forced.py`, `pf_stage2.py`, `pf_nbr_any.py`.
5. **Typing and tiers:** `pf_type.py`, `pf_size.py`, `pf_final.py`, `pf_dwide.py`, `pf_r50.py`, `pf_size_null.py`, `pf_leftout.py`.
6. **Checks:** `pf_splithalf.py`, `pf_margins.py`, `pf_contam_sed.py`, `pf_contam_sed_prior.py`, `pf_contam_lines.py`, `pf_f087rate.py`, `pf_pm.py`, `pf_pm_parallax.py`, `pf_known.py`, `pf_known_hits.py`, `pf_known_complete.py`, `pf_ucd.py`, `pf_g1088.py`.
7. **Figures and this page:** `pf_sheet.py`, `pf_montage.py`, `pf_cutout.py`, `pf_entry.py`.

The printed outputs of every check are attached. Inputs not produced by these scripts: `pfac_transients.csv` (positions from three Skydex PFAC transient entries), `stage1_edgefix.csv` (one edge source mapped to its overlapping skycell; PLAN.md), the program-1088 L2 `*_wcs.asdf` files that `pf_g1088.py` reads (from the same bucket; not attached), and the SPLAT filter curves and spectra.

## Corrections

None yet.
