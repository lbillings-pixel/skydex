---
id: roman-pfac-t-dwarf-candidates
name: "26 T-dwarf candidates in the Roman PFAC deep field"
batch_count: 26
short_description: "26 T-dwarf candidates in Roman's PFAC field: 19 already in M. Horava's list; 2 new prism types, 7 not in his list"
claim: "Independent recovery, with additions: a colour selection frozen before any candidate was viewed gives 26 photometric T-dwarf candidates in the Roman PFAC deep field. M. Horava (Zenodo 10.5281/zenodo.25061490, 2026-12-10) first reported the brightest, 41y66_311, as a T dwarf and first listed 19 of the 26; our prism reduction independently gives T6. New here: prism types T5 and T7 for 39y69_515 and 42y67_764 (one reduction each); 7 candidates not in his list (2 tier A, 3 B, 2 C; photometry only)."
claim_type: independent recovery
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
  figure: findings/assets/roman-pfac-t-dwarf-candidates/spec311.webp
  figure_caption: 'Roman WFI prism spectrum of 41y66_311 from two visits (program 1088, 2026-10-17, 2 x 190 s; program 1084, 2026-12-06, 6 x 699 s), with the best T standard (SpeX T6) and the best non-T template (SpeX M7), each scaled by least squares over the shaded fit range. Error bars: scatter of blank apertures beside the trace.'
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
  - label: brightest
    value: "41y66_311: T6 prism type, ~139 pc; first reported by M. Horava"
    dim: "F129 22.04 · distance from its photometric type T6, range 82-223 pc"
  - label: galaxies / quasars
    value: "tier A: chi2 worse by >= 18 / >= 109"
    dim: "1,040,400 plausible galaxy and 9,000 quasar models vs T templates; tier C not separable without F087"
  - label: size
    value: "21/26 in the stellar r50 window"
    dim: "7.6 expected for compact sources of the same F158 (exact P 2.0e-9); window chosen after inspection"
  - label: expected count
    value: "43 at stage 1 vs 16.7 expected"
    dim: "T4-T9, range 5.0-37.2: above the range (T9 not modelled); 17 of the 43 were removed at stage 2, and the 26 kept lie inside it"
  - label: known objects
    value: "none listed"
    dim: "SIMBAD, Gaia DR3, CatWISE2020, 5 ultracool-dwarf catalogues (positive controls pass); VizieR all-catalogue 26/26 answered"
  - label: spectra
    value: "41y66_311 T6, 39y69_515 T5, 42y67_764 T7 (+- 1)"
    dim: "Roman prism, 2 visits each, one reduction; a T standard best in each visit, delta-chi2 >= 303 vs every non-T template; 6 more tier A attempted, no decision; 17 not attempted"
  - label: other records
    value: "19 of 26 in M. Horava's list (2026-12-10)"
    dim: "Zenodo 10.5281/zenodo.25061490, earlier than this entry; 17 of 26 in @pmcao's later stage-A list (2026-12-12), none in its final catalogue; 7 not in Horava's list (4 in no list)"
viewer_data:
  export_pill: "Roman PFAC deep field · 26 T-dwarf candidates · 19 also in an earlier list · prism types T6, T5, T7"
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
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_cov.py
      label: "Script (spectrum): pf_spec_cov.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/fetch_cal.py
      label: "Script (spectrum): fetch_cal.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_geom.py
      label: "Script (spectrum): pf_spec_geom.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_wave.py
      label: "Script (spectrum): pf_spec_wave.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_edges.py
      label: "Script (spectrum): pf_spec_edges.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_mdwarf.py
      label: "Script (spectrum): pf_spec_mdwarf.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_snr.py
      label: "Script (spectrum): pf_spec_snr.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_noise.py
      label: "Script (spectrum): pf_spec_noise.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_preflight.py
      label: "Script (spectrum): pf_spec_preflight.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_strip.py
      label: "Script (spectrum): pf_spec_strip.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_field.py
      label: "Script (spectrum): pf_spec_field.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_width.py
      label: "Script (spectrum): pf_spec_width.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_fm.py
      label: "Script (spectrum): pf_spec_fm.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_extract.py
      label: "Script (spectrum): pf_spec_extract.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_classify.py
      label: "Script (spectrum): pf_spec_classify.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_pseudo.py
      label: "Script (spectrum): pf_spec_pseudo.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_controls.py
      label: "Script (spectrum): pf_spec_controls.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_inject.py
      label: "Script (spectrum): pf_spec_inject.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_unblind.py
      label: "Script (spectrum): pf_spec_unblind.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_explist.py
      label: "Script (spectrum): pf_spec_explist.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_prereg.py
      label: "Script (spectrum): pf_spec_prereg.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_s9.py
      label: "Script (spectrum): pf_spec_s9.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_types.py
      label: "Script (spectrum): pf_spec_types.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/pf_spec_plot.py
      label: "Script (spectrum): pf_spec_plot.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_unblind_log.txt
      label: "Output (spectrum): spec311_unblind_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_unblind_dryrun_log.txt
      label: "Output (spectrum): spec311_unblind_dryrun_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_result.json
      label: "Output (spectrum): spec311_result.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_roll1088.csv
      label: "Output (spectrum): spec311_roll1088.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_roll1084.csv
      label: "Output (spectrum): spec311_roll1084.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_snr.txt
      label: "Output (spectrum): spec311_snr.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_explist.txt
      label: "Output (spectrum): spec311_explist.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_prereg.txt
      label: "Output (spectrum): spec311_prereg.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_types.txt
      label: "Output (spectrum): spec311_types.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_s9_limits.txt
      label: "Output (spectrum): spec311_s9_limits.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_ctrl.txt
      label: "Output (spectrum): spec311_ctrl.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_ctrl_synth.csv
      label: "Output (spectrum): spec311_ctrl_synth.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_ctrl_classify.csv
      label: "Output (spectrum): spec311_ctrl_classify.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_ctrl_selfcheck.csv
      label: "Output (spectrum): spec311_ctrl_selfcheck.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_ctrl_ripple.csv
      label: "Output (spectrum): spec311_ctrl_ripple.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_pseudo.csv
      label: "Output (spectrum): spec311_pseudo.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_inject_summary.csv
      label: "Output (spectrum): spec311_inject_summary.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_inject_summary_dim.csv
      label: "Output (spectrum): spec311_inject_summary_dim.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_inject_positions.csv
      label: "Output (spectrum): spec311_inject_positions.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_specs8.txt
      label: "Output (spectrum): spec311_specs8.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_preflight.txt
      label: "Output (spectrum): spec311_preflight.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_strip.txt
      label: "Output (spectrum): spec311_strip.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_SHA256SUMS.txt
      label: "Output (spectrum): spec311_SHA256SUMS.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_cov.csv
      label: "Output (spectrum): spec_cov.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1084w11_field_model.json
      label: "Output (spectrum): spec311_fm_p1084w11_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1084w11_widths.csv
      label: "Output (spectrum): spec311_fm_p1084w11_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1084w14_field_model.json
      label: "Output (spectrum): spec311_fm_p1084w14_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1084w14_widths.csv
      label: "Output (spectrum): spec311_fm_p1084w14_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1084w15_field_model.json
      label: "Output (spectrum): spec311_fm_p1084w15_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1084w15_widths.csv
      label: "Output (spectrum): spec311_fm_p1084w15_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1088w13_field_model.json
      label: "Output (spectrum): spec311_fm_p1088w13_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1088w13_widths.csv
      label: "Output (spectrum): spec311_fm_p1088w13_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1088w14_field_model.json
      label: "Output (spectrum): spec311_fm_p1088w14_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1088w14_widths.csv
      label: "Output (spectrum): spec311_fm_p1088w14_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1088w17_field_model.json
      label: "Output (spectrum): spec311_fm_p1088w17_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec311_fm_p1088w17_widths.csv
      label: "Output (spectrum): spec311_fm_p1088w17_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_controls.py
      label: "Script (S10 spectra): s10_pf_spec_controls.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_field.py
      label: "Script (S10 spectra): s10_pf_spec_field.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_fm.py
      label: "Script (S10 spectra): s10_pf_spec_fm.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_hull.py
      label: "Script (S10 spectra): s10_pf_spec_hull.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_inject.py
      label: "Script (S10 spectra): s10_pf_spec_inject.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_pseudo.py
      label: "Script (S10 spectra): s10_pf_spec_pseudo.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_tb0.py
      label: "Script (S10 spectra): s10_pf_spec_tb0.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_pf_spec_unblind2.py
      label: "Script (S10 spectra): s10_pf_spec_unblind2.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_types2.py
      label: "Script (S10 spectra): s10_types2.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_plot2.py
      label: "Script (S10 spectra): s10_plot2.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_prereg2.py
      label: "Script (S10 spectra): s10_prereg2.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_s9check.py
      label: "Script (S10 spectra): s10_s9check.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s10_explist2.py
      label: "Script (S10 spectra): s10_explist2.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_SHA256SUMS.txt
      label: "Output (S10 spectra): spec_s10_SHA256SUMS.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_prereg.txt
      label: "Output (S10 spectra): spec_s10_prereg.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_regression311.txt
      label: "Output (S10 spectra): spec_s10_regression311.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fluxrule.txt
      label: "Output (S10 spectra): spec_s10_fluxrule.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_tb0.txt
      label: "Output (S10 spectra): spec_s10_tb0.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_masked.txt
      label: "Output (S10 spectra): spec_s10_515_masked.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_explist.txt
      label: "Output (S10 spectra): spec_s10_explist.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_neighbour.txt
      label: "Output (S10 spectra): spec_s10_764_neighbour.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_run_scripts.txt
      label: "Output (S10 spectra): spec_s10_run_scripts.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_unblind_log.txt
      label: "Output (S10 spectra): spec_s10_515_unblind_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_unblind_dryrun_log.txt
      label: "Output (S10 spectra): spec_s10_515_unblind_dryrun_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_unblind_freeze_log.txt
      label: "Output (S10 spectra): spec_s10_515_unblind_freeze_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_unblind_config.json
      label: "Output (S10 spectra): spec_s10_515_unblind_config.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_result.json
      label: "Output (S10 spectra): spec_s10_515_result.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_roll1088.csv
      label: "Output (S10 spectra): spec_s10_515_roll1088.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_roll1084.csv
      label: "Output (S10 spectra): spec_s10_515_roll1084.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_snr.txt
      label: "Output (S10 spectra): spec_s10_515_snr.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_types.txt
      label: "Output (S10 spectra): spec_s10_515_types.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_ctrl.txt
      label: "Output (S10 spectra): spec_s10_515_ctrl.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_ctrl_synth.csv
      label: "Output (S10 spectra): spec_s10_515_ctrl_synth.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_ctrl_classify.csv
      label: "Output (S10 spectra): spec_s10_515_ctrl_classify.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_ctrl_selfcheck.csv
      label: "Output (S10 spectra): spec_s10_515_ctrl_selfcheck.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_pseudo.csv
      label: "Output (S10 spectra): spec_s10_515_pseudo.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_inject_summary.csv
      label: "Output (S10 spectra): spec_s10_515_inject_summary.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_inject_summary_dim.csv
      label: "Output (S10 spectra): spec_s10_515_inject_summary_dim.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_inject_positions.csv
      label: "Output (S10 spectra): spec_s10_515_inject_positions.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_s9check.txt
      label: "Output (S10 spectra): spec_s10_515_s9check.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_target_score.txt
      label: "Output (S10 spectra): spec_s10_515_target_score.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_specs.txt
      label: "Output (S10 spectra): spec_s10_515_specs.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_specs_all.txt
      label: "Output (S10 spectra): spec_s10_515_specs_all.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_hull.txt
      label: "Output (S10 spectra): spec_s10_515_hull.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_preflight.txt
      label: "Output (S10 spectra): spec_s10_515_preflight.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_515_strip.txt
      label: "Output (S10 spectra): spec_s10_515_strip.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_unblind_log.txt
      label: "Output (S10 spectra): spec_s10_764_unblind_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_unblind_dryrun_log.txt
      label: "Output (S10 spectra): spec_s10_764_unblind_dryrun_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_unblind_freeze_log.txt
      label: "Output (S10 spectra): spec_s10_764_unblind_freeze_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_unblind_config.json
      label: "Output (S10 spectra): spec_s10_764_unblind_config.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_result.json
      label: "Output (S10 spectra): spec_s10_764_result.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_roll1088.csv
      label: "Output (S10 spectra): spec_s10_764_roll1088.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_roll1084.csv
      label: "Output (S10 spectra): spec_s10_764_roll1084.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_snr.txt
      label: "Output (S10 spectra): spec_s10_764_snr.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_types.txt
      label: "Output (S10 spectra): spec_s10_764_types.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_ctrl.txt
      label: "Output (S10 spectra): spec_s10_764_ctrl.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_ctrl_synth.csv
      label: "Output (S10 spectra): spec_s10_764_ctrl_synth.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_ctrl_classify.csv
      label: "Output (S10 spectra): spec_s10_764_ctrl_classify.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_ctrl_selfcheck.csv
      label: "Output (S10 spectra): spec_s10_764_ctrl_selfcheck.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_pseudo.csv
      label: "Output (S10 spectra): spec_s10_764_pseudo.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_inject_summary.csv
      label: "Output (S10 spectra): spec_s10_764_inject_summary.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_inject_summary_dim.csv
      label: "Output (S10 spectra): spec_s10_764_inject_summary_dim.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_inject_positions.csv
      label: "Output (S10 spectra): spec_s10_764_inject_positions.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_s9check.txt
      label: "Output (S10 spectra): spec_s10_764_s9check.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_target_score.txt
      label: "Output (S10 spectra): spec_s10_764_target_score.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_specs.txt
      label: "Output (S10 spectra): spec_s10_764_specs.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_specs_all.txt
      label: "Output (S10 spectra): spec_s10_764_specs_all.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_hull.txt
      label: "Output (S10 spectra): spec_s10_764_hull.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_preflight.txt
      label: "Output (S10 spectra): spec_s10_764_preflight.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_764_strip.txt
      label: "Output (S10 spectra): spec_s10_764_strip.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w02_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1084w02_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w02_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1084w02_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w02_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1084w02_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w04_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1084w04_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w04_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1084w04_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w04_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1084w04_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w12t_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1084w12t_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w12t_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1084w12t_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1084w12t_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1084w12t_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w12g07x_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1088w12g07x_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w12g07x_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1088w12g07x_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w12g07x_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1088w12g07x_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w12g10_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1088w12g10_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w12g10_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1088w12g10_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w12g10_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1088w12g10_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w17g02_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1088w17g02_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w17g02_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1088w17g02_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w17g02_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1088w17g02_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w17g04_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1088w17g04_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w17g04_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1088w17g04_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w17g04_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1088w17g04_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w18g10_field_model.json
      label: "Output (S10 spectra): spec_s10_fm_p1088w18g10_field_model.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w18g10_widths.csv
      label: "Output (S10 spectra): spec_s10_fm_p1088w18g10_widths.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s10_fm_p1088w18g10_width.txt
      label: "Output (S10 spectra): spec_s10_fm_p1088w18g10_width.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/ab_fix.py
      label: "Audit 2026-12-14: ab_fix.py, moves the template absolute magnitudes from the Vega zero point of MKO J to AB (+0.938 mag)"
    - path: findings/code/roman-pfac-t-dwarf-candidates/ab_fix.txt
      label: "Audit 2026-12-14: output of ab_fix.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/templates_ab.csv
      label: "Audit 2026-12-14: synthetic colours and absolute F129 of the SpeX standards, old (Vega zero point) and corrected (AB)"
    - path: findings/code/roman-pfac-t-dwarf-candidates/recall_folded_ab.txt
      label: "Audit 2026-12-14: expected number of T dwarfs, pf_recall.py rerun with templates_ab.csv; replaces recall_folded.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/horava_candidates.csv
      label: "Earlier record: data/derived/candidates.csv from M. Horava, Zenodo 10.5281/zenodo.25061490 (v1.0.1), unmodified; not our work, see horava_ATTRIBUTION.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/horava_ATTRIBUTION.txt
      label: "Attribution and licence note for horava_candidates.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/requery_2026-12-14.json
      label: "Audit 2026-12-14: SIMBAD and VizieR re-query of the 26 positions, with controls"
    - path: findings/code/roman-pfac-t-dwarf-candidates/q5_compact.py
      label: "Audit 2026-12-14: q5_compact.py, writes q5_compact.txt (needs the source table, which is not attached)"
    - path: findings/code/roman-pfac-t-dwarf-candidates/q5_compact.txt
      label: "Audit 2026-12-14: fraction of point-like sources removed by the constancy cut, by F158 magnitude (q5_compact.py)"
    - path: findings/code/roman-pfac-t-dwarf-candidates/verify.py
      label: "Check (2026-12-14): verify.py, standard library only; compares the page with the attached files"
    - path: findings/code/roman-pfac-t-dwarf-candidates/prior_match.csv
      label: "Audit 2026-12-14: the 26 candidates against the earlier lists of M. Horava (Zenodo), @pmcao and @Ginandstocks"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s11_plot3.py
      label: "Script (S11 spectra): s11_plot3.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/s11_prereg3.py
      label: "Script (S11 spectra): s11_prereg3.py"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_SHA256SUMS.txt
      label: "Output (S11 spectra): spec_s11_SHA256SUMS.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_prereg.txt
      label: "Output (S11 spectra): spec_s11_prereg.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_scripts.txt
      label: "Output (S11 spectra): spec_s11_scripts.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_field_models.txt
      label: "Output (S11 spectra): spec_s11_field_models.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_geometry.txt
      label: "Output (S11 spectra): spec_s11_geometry.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_step3.txt
      label: "Output (S11 spectra): spec_s11_step3.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_unblind_log.txt
      label: "Output (S11 spectra): spec_s11_845_unblind_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_unblind_dryrun_log.txt
      label: "Output (S11 spectra): spec_s11_845_unblind_dryrun_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_unblind_freeze_log.txt
      label: "Output (S11 spectra): spec_s11_845_unblind_freeze_log.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_unblind_config.json
      label: "Output (S11 spectra): spec_s11_845_unblind_config.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_result.json
      label: "Output (S11 spectra): spec_s11_845_result.json"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_roll1088.csv
      label: "Output (S11 spectra): spec_s11_845_roll1088.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_roll1084.csv
      label: "Output (S11 spectra): spec_s11_845_roll1084.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_ctrl.txt
      label: "Output (S11 spectra): spec_s11_845_ctrl.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_ctrl150.txt
      label: "Output (S11 spectra): spec_s11_845_ctrl150.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_inject_summary.csv
      label: "Output (S11 spectra): spec_s11_845_inject_summary.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_inject_summary_dim.csv
      label: "Output (S11 spectra): spec_s11_845_inject_summary_dim.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_inject_positions.csv
      label: "Output (S11 spectra): spec_s11_845_inject_positions.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_s9check.txt
      label: "Output (S11 spectra): spec_s11_845_s9check.txt"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_pseudo.csv
      label: "Output (S11 spectra): spec_s11_845_pseudo.csv"
    - path: findings/code/roman-pfac-t-dwarf-candidates/spec_s11_845_target_score.txt
      label: "Output (S11 spectra): spec_s11_845_target_score.txt"
  repo: null
  data_inputs: "Roman WFI program 1084 L4 per-visit skycell catalogues (columns read by HTTP range) and L3 per-visit skycell coadds (101 x 101 px stamps read by HTTP range) from the STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1084/); L2 WCS headers of programs 1084 and 1088 (exposure list and grism coverage only); SPLAT (github.com/aburgasser/splat) Roman WFI filter curves and SpeX prism spectra; SIMBAD and VizieR (CfA mirrors), Gaia DR3 (ESA TAP), CatWISE2020 (IRSA TAP). About 4.5 GB of catalogue columns, not kept in the repo."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument: program 1084 (PFAC deep field, 2026-10-01 to 2026-12-01 in the catalogues used); program 1088 (grism and prism, 2026-10-17)"
  measured_by: "Roman SOC pipeline (romancal 1.2.0 catalogues and coadds); forced photometry, selection, typing and every control by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel. 41y66_311 was first reported, and 19 of the 26 first listed, by M. Horava (Zenodo 10.5281/zenodo.25061490)"
data:
  survey: "Roman WFI program 1084 (PFAC deep field)"
  release: "romancal 1.2.0 products as listed in the STScI open-data bucket on 2026-12-10 UTC"
  usage_rules: "Public files in the STScI open-data bucket"
known_check:
  date: "2026-12-14"
  sources:
    - "SIMBAD (CfA mirror TAP, 3\"): none for 26 of 26. Gaia DR3 (ESA TAP, 2\"): none for 26 of 26. CatWISE2020 (IRSA TAP, 3\"): none for 26 of 26. Positive control on the same code path: TYC 4436-111-1 and Gaia DR3 1652370022960486016 (G 20.5) in the field were returned by SIMBAD (2/2), Gaia (2/2) and CatWISE (2/2)"
    - "VizieR all-catalogue cone of 2\" (CfA mirror): answered for all 26 (19 in the first and 7 in the fourth of four runs started 01:25, 02:35, 02:57 and 03:50 UTC on 2026-12-11, during a VizieR outage; each status is re-derived from the raw replies, so an outage reply counts as a failure, not as 'none'), with no sign of a cut-off reply (known_complete.txt). Rows within 2\": VI/42 (a constellation look-up table) at every answered position; at 37y67_2686, I/350/comscanl 1.614\" away, a record of where Gaia was pointing (scanning law), not a source; at 35y70_1472, APM-North EO0756-0060503 1.948\" away, a blue-plate detection (B 21.28; red plate at its limit) with no Roman source within 4\" brighter than F087 24.33, so not this object, whose B - F129 would be -3.4"
    - "Targeted 5\" VizieR cones (CfA mirror) on 5 ultracool-dwarf catalogues (Best+ 2018 Pan-STARRS1 ultracool dwarfs (J/ApJS/234/1); Skrzypek+ 2016 UKIDSS LAS L/T dwarfs (J/A+A/589/A49); Carnero Rosell+ 2019 DES ultracool dwarfs (J/MNRAS/489/5301); Kirkpatrick+ 2021 20 pc L/T/Y census (J/ApJS/253/7); Best+ 2021 volume-limited ultracool dwarfs (J/AJ/161/42)), with a positive control for each of their 11 object tables: the same cone at the table's own first row must return that row. Every control passed and all 26 queries were processed for every catalogue: no row within 5\" of any candidate. A reply that did not echo the query position was treated as a failure and repeated, because during the outage the mirror also sent empty replies for queries it never ran (ucd.txt)"
    - "Legacy Surveys DR9: the field is covered (a g, r, z cutout has data everywhere), but the candidates are far below its depth, so its catalogue is not used as evidence (the Data Lab catalogue service was also failing with pool timeouts)"
    - "Zenodo (searched 2026-12-14; not searched before the first posting): record 10.5281/zenodo.25061490 by M. Horava, created 2026-12-10 16:35 UTC, about 12 h before this entry was merged, reports 41y66_311 as the T dwarf Roman J173245.6+730444 (about T6; prism and grism spectra; proper motion) and lists 23 further candidates. 19 of our 26 are in its 24 rows (prior_match.csv)"
    - "Skydex (2026-12-14): roman-wfi-t-dwarf-candidates (@pmcao, 2026-12-12) has 17 of the 26 in its catalogue-level stage-A list and none in its final catalogue; roman-pfac-diff-transients-hendrik (@Ginandstocks) lists 6 of the 26 under 'P' labels in its cross-match file"
    - "Literature (arXiv abstract searches, 2026-12-10/11): arXiv:2612.08216 gives synthetic Roman colours of brown dwarfs; arXiv:2611.31352 simulates quasar selection with the Roman grism, including separation from M/L/T dwarfs, and names no PFAC object"
  result: "SIMBAD, Gaia, CatWISE and the ultracool-dwarf catalogues list none of the 26 (expected at these magnitudes). SIMBAD (3 arcsec) and 21 VizieR tables (5 arcsec; Gaia DR3 and ultracool-dwarf catalogues, each with a control) were queried again on 2026-12-14: no match (requery_2026-12-14.json); CatWISE was not re-queried. One earlier record does list them: M. Horava's Zenodo record has 19, including the brightest. 7 are not in Horava's list; 3 of those are in @pmcao's later stage-A list; 4 are in no list we found."
reported_to: "not yet"
---

## Summary

A colour selection in Roman's PFAC deep field (program 1084, 0.40 deg2), frozen before any candidate was viewed, gives **26 photometric T-dwarf candidates** (tiers A 9, B 15, C 2).

**This is not the first report.** M. Horava's Zenodo record [10.5281/zenodo.25061490](https://doi.org/10.5281/zenodo.25061490) (2026-12-10 16:35 UTC, about 12 h before this entry was merged) reports the brightest (41y66_311 = Roman J173245.6+730444) as a T dwarf of about T6, with prism and grism spectra and a proper motion. Its list of 24 holds 19 of our 26. We did not search Zenodo before posting.

**What is ours:**
- an independent recovery of those 19, and an independent prism reduction of 41y66_311 that also gives T6;
- prism types for 39y69_515 (T5) and 42y67_764 (T7). Horava's table lists no spectrum for the first and calls the second "partly T-like, contaminated by overlapping traces";
- 7 candidates not in his list (2 tier A, 3 B, 2 C; photometry only): 40y69_845, 38y67_1298, 39y67_3769, 36y67_4773, 43y66_2740, 32y68_2136, 34y64_3321. 3 of them (1298, 3769 and 4773) are in @pmcao's later stage-A list; 4 are in no list we found.

@pmcao's later `roman-wfi-t-dwarf-candidates` (2026-12-12) has 17 of the 26 in its stage-A list and none in its final catalogue (`prior_match.csv`).

## Evidence

- **Selection** (PLAN.md): methane colours and a red optical slope. 1,605,560 five-band sources, 43 pass the catalogue cuts, 28 pass forced photometry, 26 remain after two vetoes.
- **Expected number:** 16.7 T4-T9 dwarfs at stage 1 (range 5.0-37.2; `recall_folded_ab.txt`). 43 sources pass stage 1, above that range. The expectation stops at stage 1 and does not cover the 26 kept.
- **Galaxies and quasars:** against 1,040,400 plausible galaxy and 9,000 quasar models, every tier-A candidate fits a T template better, by chi2 >= 18 and >= 109. "Plausible" is a judgment. 2 of tier B fit some galaxy model at least as well, and tier C (no F087 data) cannot be separated from emission-line galaxies.
- **Size:** 21 of 26 have a half-light radius in the stellar window (0.115-0.135"), against 7.6 expected for compact sources of the same brightness (P 2.0e-9). The window was chosen after inspection.
- **Prism spectra** (rules and code hashed before each spectrum was seen; two visits each):
  - 41y66_311: SpeX T6 fits best in each visit; every non-T template is worse by delta-chi2 >= 1191.
  - 39y69_515 and 42y67_764: best standards T5 and T7; every non-T template worse by >= 303 in each visit.
  - 40y69_845: a T template fits best (delta-chi2 +143.5 and +527), but one visit fails the contamination test, so the rule returns "inconclusive (contaminated)". The other five tier-A attempts fall below the S/N or trace checks.
  - Controls before each of the four unblindings: 6 of 6 injected T5 spectra returned T; no injected M5, L5, flat or empty spectrum did (`*_inject_summary.csv`).

## Measured

Types and distances are photometric (SpeX library fits; Dupuy & Liu 2012 M_J moved to AB by +0.938 mag, `ab_fix.py`). 41y66_311: 139 pc (range 82-223); Horava gives 135 (98-163). Tier A is shown; all 26 are in `catalog.csv`.

| tier | name | F129 | type | d (pc) | Horava grade | @pmcao stage A |
|---|---|---|---|---|---|---|
| A | 41y66_311 | 22.04 | T6 | 139 | A | yes |
| A | 39y69_515 | 23.08 | T6 | 224 | B | yes |
| A | 42y67_764 | 23.09 | T6 | 225 | C | no |
| A | 40y69_845 | 23.54 | T6 | 277 | no | no |
| A | 38y67_1298 | 24.28 | T4 | 507 | no | yes |
| A | 42y64_5994 | 24.48 | T6 | 427 | C | yes |
| A | 35y66_1274 | 24.49 | T5 | 507 | C | yes |
| A | 32y66_1495 | 24.52 | T5 | 515 | C | no |
| A | 35y66_1238 | 24.70 | T5 | 559 | C | yes |

Prism types: 41y66_311 T6, 39y69_515 T5, 42y67_764 T7, each +- 1 subtype.

## Confidence

- **41y66_311 is a T dwarf:** two independent reductions agree, and Horava adds a grism spectrum and a proper motion (125 mas/yr at 13.2 sigma as measured; 87 mas/yr at 9.1 sigma after his parallax correction).
- **39y69_515 and 42y67_764:** each rests on our one reduction of one dataset. Earlier versions of this page called all three "spectroscopically confirmed". Our note on the first result said the object "remains a CANDIDATE until a spectrum with independent data (or proper motion) confirms it"; a later note withdrew that sentence. Both were written after the spectrum was seen (PLAN.md). We now use "confirmed" only for 41y66_311, because of the independent record.
- **The other 6 of tier A** rest on photometry and size; **tier B** on colours only; **tier C** is weak.
- **Our own proper-motion attempt was unusable.** Over 61 days 41y66_311 moves 58 mas/yr in our frames, but 21% of null draws move more, and resolved galaxies drift 33-42 mas/yr (`pm.txt`, `pm_parallax.txt`). We measured no parallax.
- **The 7 not in Horava's list** have no usable spectrum (40y69_845's is inconclusive). For the 3 in tier B the best galaxy model is within chi2 0.5, 2.5 and 3.9 of the T fit; the 2 in tier C have no F087 data.

## Left out and limits

- **The constancy cut removes real point sources:** 16% of point-like sources (half-light radius 0.10-0.15") at F158 23-24, 29% at 22-23 and 42% at 21-22 (`q5_compact.txt`). 40y64_229, which is Horava's Roman J173353.8+725707 (grade B, "prism: tentative T-like (S/N~28)"), fails only that cut and is not in our 26 (`left_out.csv`). 5 of Horava's 24 are not in our list.
- **Latent images** were not tested. Every candidate is detected in F158 on at least 4 dates.
- **Spectral templates** (SpeX via SPLAT; the galaxy and quasar grids) are not attached, so `verify.py` checks the template fits only against the saved logs.
- **Prism of 42y67_764 and 39y69_515:** 42y67_764's program-1088 visit is one 190 s exposure with measured S/N 4.8 at 1250 nm, below the rule's 5 (the rule used the predicted 5.6); its synthetic-to-catalogue flux ratios are 0.78-1.21. 39y69_515's program-1084 fit has reduced chi2 5.52 (3.58 combined; limit 4.0). Best standards per visit: T6/T5 and T6/T7.
- **Prism of 41y66_311:** 10 of 12 program-1088 exposures were not used (1 flagged SUSPECT by the pipeline, 6 outside the stars that calibrate the trace, 3 failing the star-width or star-flux rules). At blank positions that visit's noise is underestimated by up to 3.3x in chi2 (193 over 58 bins).
- 80 skycells processed with romancal 1.0.x (0.28 deg2) were set aside before selection. No K band; no injection of fake T dwarfs into the pixels.
- `roman-pfac-diff-transients-hendrik` (@Ginandstocks) lists 6 of the 26 under "P" labels in its cross-match file. We do not know what the labels mean.

## Reproduce

`pf_entry.py` builds this page from the pipeline tables. Run order: the scripts in the order listed under `reproduce.files`; then `ab_fix.py pf/templates.csv pf/audit12/templates_ab.csv`, `pf_recall.py` again with `templates_ab.csv` in place of `templates.csv` (output `recall_folded_ab.txt`), and `pf_entry.py` last. The pipeline tables are not attached. `verify.py <this folder> <entry .md>` (standard library only) checks the page against the attached files.

## Corrections

- 2026-12-11 (three updates): prism spectrum of 41y66_311; prism spectra of 39y69_515 and 42y67_764; attempts on the other six tier-A candidates.
- 2026-12-14, after an audit with an independent reviewer:
  - **Priority.** M. Horava's Zenodo record predates this entry and is now credited. The claim and claim type change from "new discovery" to an independent recovery with additions.
  - **"Confirmed"** is withdrawn for 39y69_515 and 42y67_764 (see Confidence).
  - **Numbers.** Program-1088 exposures flagged SUSPECT: 0 -> 1. Blank-position noise: "3.4x over 57 bins" -> 3.3x over 58. 40y69_845 program-1088 delta-chi2: +144 -> +143.5.
  - **Clock times in PLAN.md are unreliable.** The commit that published the first spectrum is stamped 2026-12-11 07:46 UTC, but the plan dates that result "~14:10 UTC". PLAN.md is left unchanged because its prefixes are hashed; their order is unaffected.
  - **Distances were too large by a factor 1.54.** The absolute magnitudes were on the Vega zero point of MKO J, the photometry is AB, and the 0.938 mag between them (Hewett et al. 2006) was missing. 41y66_311: 213 -> 139 pc (range 126-344 -> 82-223). Expected T4-T9 at stage 1: 34.7 (7.5-81.8) -> 16.7 (5.0-37.2), so the 43 found are now above the range. Selection and types use colours only and are unchanged. PLAN.md, STEELMAN.md, `pf_templates.py` and `recall_folded.txt` keep the old values.
  - **Added:** the limits above, `verify.py`, the audit files, and Horava's table (`horava_candidates.csv`: his work, see `horava_ATTRIBUTION.txt`). The text was cut from about 8,750 words to about 1,460; the earlier text is in the page history.
