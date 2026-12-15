---
id: roman-1053-plane-cold-brown-dwarfs
name: 'Roman 1053 Galactic plane: no methane T dwarfs found by F129-F184 colour'
short_description: 'Methane-colour T-dwarf search of 1,041 Roman 1053 plane sky cells: null; all 19 selections rejected'
claim: 'Null result: a search of 1,041 Roman program 1053 Galactic-plane sky cells (at most 6.07 deg2; approximate cell centres (median source position) l = 21.4-57.2 deg, b = -2.3 to +0.8 deg; 15,855,888
  sources matched between two visits) for methane T dwarfs by F129-F184 colour finds no credible candidate. All 19 two-visit colour selections were rejected: 8 at sky-cell edges, 1 blend, and 10 flagged
  extended in the F184 catalogue in both visits (catalogue FWHM 2.3-3.7 times field stars, 1.6-3.0 for the 2 bright stars rejected by the 2MASS test); the known T7 dwarf of the program 1062 control is not
  flagged (1.4x). The F184-flag rejection was added after the results (logged). Colour recall for F129-F184 = -0.9 is at least 0.97 at F129 16-22.5 but 0.18-0.56 after crowding losses; for a T4 colour (-0.56)
  colour recall is only 0.59-0.88 (0.15-0.38 with crowding). No image-level injection was run; what was not checked is listed under Caveats.'
claim_type: null-result
status: candidate
kind: brown-dwarf-search-limits
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-14'
viewer: figure
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/roman-1053-plane-cold-brown-dwarfs/rejected_J183635.55-103339.3.webp
    label: R1053 J183635.55-103339.3 (rejected; B4 3.4x/3.0x; F062 smudge (uncatalogued))
  - src: findings/assets/roman-1053-plane-cold-brown-dwarfs/rejected_J183726.92-103641.1.webp
    label: R1053 J183726.92-103641.1 (rejected; B4 3.7x/3.2x; F062 4.28)
  - src: findings/assets/roman-1053-plane-cold-brown-dwarfs/rejected_J183513.85-103429.4.webp
    label: R1053 J183513.85-103429.4 (rejected; B4 3.3x/3.0x)
  crosshair: false
  fov_arcsec: 6.0
  survey: auto
  figure: findings/assets/roman-1053-plane-cold-brown-dwarfs/rejected_J183635.55-103339.3.webp
  figure_caption: 'R1053 J183635.55-103339.3: F062/F129/F184 6 arcsec cutouts in both visits and 30 arcsec context. It passed the image check; rejected because its F184 catalogue entry is flagged extended
    in both visits'
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1053
summary_rows:
- label: Searched
  value: program 1053 sky cells (cells overlap); F129 S/N >= 10 sources in two visits
  dim: public L4 per-visit catalogues; second visit recalibrated per cell to the first, first checked against isolated 2MASS stars
- label: Outcome
  value: Stage A 19 (tiers 7/2/10); image check rejects 9 (8 sky-cell edge, 1 blend); the F184 extended flag rejects the other 10; survivors 0
  dim: F184-flag test added after results (amendment A9)
- label: Positive control (program 1062)
  value: known T7 selected (c = -1.34 / -1.39), kept by the F184 test; 9 of 16 recoverable published candidates selected
  dim: 'tier purity vs published list: tier 1 6/6, tier 2 4/7, tier 3 0/6; the F184 test removes 2 sources not in, and 0 in, the final candidate list of Cao et al.'
- label: Recall (noise resampling)
  value: see claim and Caveats
  dim: no image-level injection; edge losses not included; the F184 test removes a further 3.2-7.1% of point sources (9.1-23.5% in 294p21)
- label: Known objects and prior claims
  value: No match in SIMBAD, Gaia DR3 (none within 0.5 arcsec), AllWISE, VSX, UltracoolSheet, CatWISE2020 or four brown-dwarf catalogues; no prior claim on Skydex (main, open PRs), arXiv, Zenodo or Hugging
    Face (2026-12-14 22:18-22:31 UTC)
  dim: for the 8 sources that passed the image and 2MASS checks
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic), on the public Roman products'
  observed_by: 'Nancy Grace Roman Space Telescope WFI program 1053 (and 1062 as control); data processed and served by the Roman Science Operations Center at STScI. Comparison data: 2MASS PSC, CatWISE2020
    (IRSA), Gaia DR3, SIMBAD, UltracoolSheet v2.1.0 (Zenodo 15802304), Sanghi et al. 2024 synthetic photometry (Zenodo 11199779).'
data:
  survey: Roman Space Telescope WFI public data, program 1053 (and 1062 as control)
  release: Public bucket L4 per-visit catalogues and L3 coadds, as listed on 2026-12-14
reproduce:
  command: See attachments/code (fetch_cats, tmass_tiles, select_a4, recall, b0-b4, stageB_summary, locus_check); verify.py recomputes the headline numbers
  data_inputs: Roman public bucket L4 catalogues (F062, F129, F184) and L3 coadd byte ranges; 2MASS PSC and Gaia DR3 (CfA VizieR); SIMBAD (CfA TAP); CatWISE2020 (IRSA TAP)
---

## Result
No credible methane T dwarf; all 19 two-visit colour selections were rejected (table). A likely mechanism for the
F184-flagged ones, not demonstrated here: a broad F184 entry gets too little PSF flux, so F129-F184 looks methane-blue.

## All Stage A sources and why each was rejected (Roman epoch 2026.75)
Legend: B1 = image check (edge distance in coadd px); B4 = F184 catalogue flags extended in both visits, with catalogue
FWHM / field FWHM in visit 1/2; 2MASS = also failed the 2MASS test; F062 = F062-F129 where F062 is detected.

| R1053 | cell | F129 | F129-F184 visit 1 / 2 | tier | rejected by |
|---|---|---|---|---|---|
| J183442.16-102139.8 | 280m12x70y27 | 16.18 | -1.14 / -1.04 | 1 | B4 3.0x/2.2x; 2MASS: reddened star, F184 flux wrong; F062 4.16 |
| J183450.55-101103.1 | 280m09x32y27 | 17.04 | -1.87 / -1.56 | 1 | B1 blend (pair ~0.5 arcsec, both visits); F062 5.13 |
| J183654.88-105702.6 | 280m12x62y34 | 17.28 | -2.40 / -1.39 | 1 | B1 edge; F062 5.43 |
| J183420.09-095901.6 | 277m09x35y72 | 17.77 | -1.38 / -1.83 | 1 | B1 edge (2 coadd px); F062 6.58 |
| J183601.27-105003.2 | 280m12x64y31 | 18.27 | -1.33 / -2.05 | 1 | B1 edge; F062 4.72 |
| J183747.94-105447.2 | 280m12x63y38 | 19.35 | -1.38 / -1.38 | 1 | B1 near edge (12 coadd px = 6 detector px) |
| J183635.55-103339.3 | 280m12x67y33 | 20.11 | -1.19 / -0.94 | 1 | B4 3.4x/3.0x; F062 smudge (uncatalogued) |
| J183726.92-103641.1 | 280m12x67y36 | 19.94 | -0.87 / -0.62 | 2 | B4 3.7x/3.2x; F062 4.28 |
| J183513.85-103429.4 | 280m12x67y29 | 20.54 | -0.91 / -0.59 | 2 | B4 3.3x/3.0x |
| J193413.49+213544.0 | 294p21x59y58 | 15.04 | -0.48 / -0.80 | 3 | B4 1.7x/1.6x; 2MASS: reddened star, F184 flux wrong; F062 5.38 |
| J183324.33-095850.0 | 277m09x35y69 | 17.47 | -0.42 / -0.72 | 3 | B4 2.4x/2.4x; F062 6.44 |
| J183450.60-100826.5 | 280m09x32y27 | 17.52 | -0.65 / -0.47 | 3 | B1 edge |
| J183634.06-105147.3 | 280m12x63y33 | 17.70 | -0.84 / -0.48 | 3 | B4 2.6x/2.3x; F062 5.08 |
| J185412.27-022327.6 | 284m03x58y46 | 19.04 | -0.50 / -0.69 | 3 | B1 edge (1 coadd px) |
| J183522.43-101344.2 | 280m09x31y29 | 19.26 | -0.71 / -0.49 | 3 | B4 2.9x/2.9x |
| J183544.06-103327.6 | 280m12x67y31 | 19.57 | -0.44 / -0.40 | 3 | B4 2.5x/2.4x |
| J183213.84-101326.9 | 277m09x31y65 | 19.61 | -0.43 / -0.71 | 3 | B4 2.6x/2.9x; F062 4.69 |
| J185303.83-020551.5 | 284m03x58y62 | 19.95 | -0.40 / -0.46 | 3 | B1 edge (about 1 coadd px); F062 4.58 |
| J185424.66-022751.7 | 284m03x57y47 | 20.15 | -0.50 / -0.89 | 3 | B1 edge (1-3 coadd px) |

## Evidence
- Pre-registered selection (RULES.json unchanged): F129 point source, isolated within 0.5 arcsec, F129 S/N >= 10,
  F184 S/N >= 5, F129-F184 < -0.4 and < -0.1 at 2 sigma, no F062 detection brighter than F129 + 4, in each of two visits.
- Program 1062 control, same code: the known T7 dwarf is selected (F184 catalogue FWHM 1.40x/1.37x field, not flagged);
  9 of 16 published candidates with a two-visit match are selected.
- Kill tests: image check on L3 coadds (both visits, three filters); F184 morphology; 2MASS colours; aperture photometry;
  SIMBAD, UltracoolSheet, CatWISE and Gaia DR3 cones; CatWISE motion.

## Caveats
- The F184-flag test (B4) was added after red-team review showed that every survivor shared the signature. It only
  removes sources and keeps the 1062 T7. Without it, 8 colour sources would remain, 3 of them as blue as tier 1-2.
- Recall covers colour noise and crowding only; a real T dwarf blended in F184 would also be rejected. The B4 rule
  (reject if the F184 catalogue entry is flagged extended in either visit) also removes real point sources: of isolated,
  point-like F129 stars with S/N >= 10, it removes 3.2-7.1% per F129 bin (1 mag; 21-22.5 last) over 16-22.5 across all 1,188 cells, including the 147 excluded by calibration
  (5.2% overall), and 9.1-23.5% in the 161 cells of region 294p21 (18.5% overall; b4_loss.py). Recall is lower by about that fraction.
- The two visits are minutes apart at one pointing: not independent against detector-level effects.
- The 66 s F062 veto cannot see 73% of normal stars at F129 19-21 here.
- 5 of the 8 sources that passed the image and 2MASS checks were in region 280m12 (166 of 1041 cells; Poisson p = 0.0099).
- **Not checked:** UKIDSS GPS (mirror failures), hence motion below CatWISE depth; unWISE, VVV (probably no coverage at
  l > 20 deg) and GitHub in the prior-claim check; spectra; image-level injection; F184 dropouts (Y dwarfs); L and early-T
  dwarfs; the 147 cells excluded by calibration and the 3 without two visits; the absolute 2MASS check of the first
  visit in 133 searched cells (too few isolated 2MASS stars). A first run without recalibration was invalid (large
  visit-to-visit zero-point offsets) and is not used.

## Pre-registration and amendments
Pre-registered in commit ac2192962d9e (Code and history link below) before any 1053 colour was formed. Amendments A1-A9
are dated in attachments/code/docs/prereg.md: A4-A5 (recalibration) after the first Stage A counts, A6 and A9 (2MASS,
aperture and F184-flag tests) after the Stage A table, A7-A8 (data sources, Gaia) after Stage B. The outcome label moved
from "candidate detection" to the pre-registered null result.

## Prior work
Independent full prior-claim check, 2026-12-14 22:18-22:31 UTC (query log: attachments/outputs/search_1053/prior_claim_query_log.jsonl): no catalogue entry or claim for any source that passed the image and 2MASS checks; Gaia DR3 at full precision in b2b_gaia.csv (nearest separation per source). No earlier brown-dwarf search of program 1053 was found. Related Roman work elsewhere: roman-wfi-t-dwarf-candidates (programs 1062, 1020, 1012, 1015; Cao et al., Zenodo 10.5281/zenodo.25146623), which uses filters 1053 lacks, and roman-pfac-t-dwarf-candidates; roman-white-dwarf-infrared-excess-search and roman-carina-orion-trapezium-quadruple-search-null say 1053 was not searched for their targets. Sources not checked (unWISE and VVV gave no credible replies): Caveats.

## Reproduce
`python verify.py attachments entry.md` recomputes the headline numbers from the attached tables (stdlib, < 5 s).

Code and history: https://github.com/lbillings-pixel/skydex/tree/30fd3004ffa35e155779395bb8e9fd2c9c875fe1/analysis/roman-1053-plane-cold-brown-dwarfs
