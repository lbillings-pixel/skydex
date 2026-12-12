---
id: roman-1085-vega-wide-companions-null
name: "No wide cold companion to Vega at 3-10 arcmin in Roman program 1085"
short_description: "No planetary-mass companion found 1,400-4,600 au from Vega in Roman commissioning images; one faint object unconfirmed"
claim: "A pre-registered colour search of Roman WFI program 1085 (F062, F087, F146) found no cold companion to Vega between 3 and 10 arcmin (about 1,400-4,600 au). No candidate brighter than F146 = 22.0 survives anywhere in the zone, which excludes companions down to about 5.0 M_Jup at 0.45 Gyr (6.4 M_Jup at 0.70 Gyr; Sonora Bobcat) over the searched area. Of six fainter colour candidates (F146 22.0-23.3), four were excluded by unWISE W2 and archival Spitzer IRAC 4.5 µm images, one is probably background on its forced F087 colour, and one (V03) stays unconfirmed. Their number matches the contaminants expected from a 10-15 arcmin control annulus."
claim_type: null-result
kind: wide-companion-search-null-result
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-12'
viewer: data-plot
coords:
  ra_deg: 279.234735
  dec_deg: 38.783689
identifiers:
  - "Vega (HD 172167, alpha Lyr)"
  - "Roman program 1085 (prism with very bright stars), 35 pointings around Vega, 2026-12"
  - "V03 (this search's label for the unconfirmed object): RA 279.140645, Dec 38.683176 at epoch 2026.93"
summary_rows:
  - label: searched
    value: "3-10′ from Vega (1,380-4,600 au)"
    dim: "71% of 3-5′ and 93% of 5-10′ after masks · CatWISE has no sources inside 10′"
  - label: bright tier
    value: "0 candidates at F146 ≤ 22.0"
    dim: "≈ 5.0 M_Jup (0.45 Gyr) · 6.4 M_Jup (0.70 Gyr) · Teff ≈ 400 K"
  - label: completeness
    value: "0.83 at F146 22.0"
    dim: "0.59-0.60 if faint point sources fail the shape test as often as galaxies · 90% to F146 20.9 (6.1 M_Jup)"
  - label: faint tier
    value: "6 candidates (F146 22.0-23.3)"
    dim: "control predicts 9.3 · no excess (P = 0.17, 0.97)"
  - label: excluded
    value: "4 of 6"
    dim: "2 by unWISE W2 · V01 and V04 by Spitzer IRAC 4.5 µm (≈ 9σ below prediction)"
  - label: left
    value: "V03 unconfirmed · V02 probably background"
    dim: "V02: forced F087 − F146 = 1.04, bluer than any model · V03: 1.90, model-like"
viewer_data:
  export_pill: "No wide cold companion to Vega at 1,400-4,600 au · Roman program 1085"
  plot:
    mode: scatter
    x_label: "F146 (AB) of a point-like cold companion"
    y_label: "Completeness of the unmasked area"
    y_min: 0
    y_max: 1
    legend_pos: bottom-left
    series:
      - label: "3-5′ (S2 fail fraction from Gaia stars)"
        color: '#b45309'
        style: line+points
        points: [[16.5, 0.916], [17.0, 0.939], [17.5, 0.939], [18.0, 0.925], [18.5, 0.925], [19.0, 0.892], [19.5, 0.889], [20.0, 0.903], [20.5, 0.909], [21.0, 0.828], [21.5, 0.828], [22.0, 0.825], [22.5, 0.822], [23.0, 0.811], [23.3, 0.82]]
      - label: "5-10′ (S2 fail fraction from Gaia stars)"
        color: '#0f766e'
        style: line+points
        points: [[16.5, 0.928], [17.0, 0.951], [17.5, 0.951], [18.0, 0.936], [18.5, 0.936], [19.0, 0.906], [19.5, 0.906], [20.0, 0.92], [20.5, 0.92], [21.0, 0.838], [21.5, 0.838], [22.0, 0.838], [22.5, 0.838], [23.0, 0.835], [23.3, 0.819]]
      - label: "5-10′, pessimistic (S2 fail fraction of all sources)"
        color: '#7c3aed'
        style: line
        points: [[16.5, 0.928], [17.0, 0.951], [17.5, 0.951], [18.0, 0.936], [18.5, 0.936], [19.0, 0.906], [19.5, 0.906], [20.0, 0.92], [20.5, 0.92], [21.0, 0.709], [21.5, 0.709], [22.0, 0.596], [22.5, 0.596], [23.0, 0.392], [23.3, 0.385]]
reproduce:
  command: "see findings/code/roman-1085-vega-wide-companions-null/README.md (order of scripts and arguments)"
  files:
    - path: findings/code/roman-1085-vega-wide-companions-null/README.md
      label: "How the scripts fit together, in order"
    - path: findings/code/roman-1085-vega-wide-companions-null/prereg.md
      label: "Pre-registration (frozen before the search zone was opened) and amendments 1-5"
    - path: findings/code/roman-1085-vega-wide-companions-null/run_selection.py
      label: "The frozen selection S1-S6"
    - path: findings/code/roman-1085-vega-wide-companions-null/select_primary.txt
      label: "Counts after each step, 3-10′"
    - path: findings/code/roman-1085-vega-wide-companions-null/select_control.txt
      label: "Counts after each step, 10-15′ control annulus"
    - path: findings/code/roman-1085-vega-wide-companions-null/survivors_primary.csv
      label: "Colour survivors, 3-10′"
    - path: findings/code/roman-1085-vega-wide-companions-null/excess.csv
      label: "Excess test against the control annulus"
    - path: findings/code/roman-1085-vega-wide-companions-null/unwise_survivors_primary.csv
      label: "unWISE W2 forced photometry of the survivors (V0)"
    - path: findings/code/roman-1085-vega-wide-companions-null/vetting_verdicts.md
      label: "Blind pixel vetting verdicts"
    - path: findings/code/roman-1085-vega-wide-companions-null/irac_check.txt
      label: "Spitzer IRAC 4.5 µm check of V01 and V04"
    - path: findings/code/roman-1085-vega-wide-companions-null/forced_ap.txt
      label: "Forced F146/F087/F062 aperture photometry of V02, V03 and the control V05"
    - path: findings/code/roman-1085-vega-wide-companions-null/completeness.csv
      label: "Completeness per ring and F146 (plotted)"
  repo: null
  data_inputs: "Public Roman WFI program 1085 L4 *_cat.parquet catalogues and L2 *_cal.asdf / *_wcs.asdf files at s3://stpubdata/roman/public/1085/ (anonymous HTTPS; about 1 GB read and deleted); unWISE neo7 W2 tiles; Spitzer IRAC ch2 mosaics from IRSA (URLs in irac_mosaic_urls.csv); Gaia DR3 and CatWISE2020 cones; Sonora Bobcat evolution and photometry tables; ATMO 2020 spectra (Phillips et al. 2020) for the colour design."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1085; Spitzer IRAC; WISE/NEOWISE (unWISE)"
  measured_by: "Roman Science Operations Center pipeline at STScI (L2 images, L4 catalogues); selection, forced photometry, vetting and limits by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Roman WFI commissioning, program 1085"
  release: "Public files on the STScI/AWS open-data bucket as served on 2026-12-12 (67,734 keys, re-listed the same day: no second epoch)"
  usage_rules: "Public, no proprietary period. Commissioning data; catalogue parameters are not tuned for flight data."
known_check:
  date: "2026-12-12"
  sources:
    - "Janson et al. 2015 (A&A 574, A120): Spitzer 4.5 µm imaging of Vega analysed to 45″ only"
    - "CatWISE2020: no sources within 10′ of Vega (glare)"
    - "SIMBAD (CfA mirror; Vega found as positive control): nothing within 3″ of any vetted object"
    - "VizieR per-table cones with positive controls (Gaia DR3, 2MASS, AllWISE, PS1 DR2): no counterpart; PS1 rows near V03 are single-epoch detections in Vega's glare"
  result: "No earlier search found that reaches 3-10′ from Vega; no catalogued counterpart for any vetted object"
reported_to: "not yet"
---

## Evidence

**Why this zone.** Inside about 10′ (4,600 au) Vega's glare leaves WISE and CatWISE blind, and published high-contrast imaging stops at about 1′. Roman program 1085 imaged the field in F062, F087 and F146 for prism calibration. A cold (T/Y-type) companion would be bright in F146 and faint or absent in F087 and F062.

**Method.** The selection was developed on a 10-15′ control annulus, then frozen (code hashes checked at run time) before the 3-10′ zone was opened.
- S1-S6: detected in ≥ 3 F146 exposures and in ≥ 50% of those covering it; point-like; outside Vega's diffraction spikes and bright-star masks; F146 ≤ 24.5; red or undetected in F087 and F062 by a magnitude-dependent cut drawn from model spectra.
- Tiers: bright (F146 ≤ 22.0), faint (22.0-23.3), secondary (23.3-24.5, reported only as counts).
- Excess test: survivor counts against the control annulus, scaled by parent counts.
- Vetting of the faint tier, in this order: unWISE W2 forced photometry; Gaia; blind pixel vetting; SIMBAD and VizieR; archival Spitzer IRAC 4.5 µm photometry at the position propagated with Vega's motion (rule written before any IRAC measurement).

## Measured

**Counts (3-10′).** 134,254 F146 sources → 7,044 parents (3,783 bright, 1,711 faint, 1,550 secondary) → 266 colour survivors: **0 bright**, 6 faint, 260 secondary. Control annulus: 0 bright, 14 faint, 372 secondary. No tier shows an excess (faint P = 0.17 at 3-5′ and 0.97 at 5-10′; secondary P = 0.050 and 0.79).

**The six faint candidates.**
- Two: W2 forced flux far below the cold-companion prediction → excluded.
- V01 (3.2′, F146 23.12) and V04 (3.1′, 22.96): 10 and 7 Spitzer IRAC epochs (2004-2015); comoving 4.5 µm flux 8.8 ± 11 and 4.1 ± 12 µJy against about 111 µJy predicted → excluded. Injected companions are recovered at 1.04-1.08×. One V01 epoch sits on a stray-light streak from Vega; without it the flux is −0.1 µJy. V04 also looks extended.
- V02 (5.0′, F146 23.14): forced F087 − F146 = 1.04 ± 0.08, bluer than any model (≥ 1.75). It passed the colour cut only because its F087 PSF fit failed → probably background.
- **V03 (7.6′, F146 23.19): unconfirmed.** Forced F087 − F146 = 1.90 ± 0.12 and no F062 detection, consistent with a cold object. No IRAC coverage, and too faint for UHS, PS1 or 2MASS. A second Roman epoch (Vega moves 0.35″/yr) or JWST would settle it.

**Limits** (Sonora Bobcat, F146 − J = 1.77, d = 7.68 pc).

| F146 | completeness (5-10′) | 0.45 Gyr | 0.70 Gyr | status |
|---|---|---|---|---|
| 20.9 | 0.90 | 6.1 M_Jup | 7.7 M_Jup | clean |
| 22.0 | 0.84 (0.60 pessimistic) | 5.0 M_Jup | 6.4 M_Jup | clean |
| 23.3 | 0.82 (0.39 pessimistic) | 4.1 M_Jup | 5.3 M_Jup | except possibly V03 |

**Limitations.**
- Companions brighter than F146 ≈ 16 (≳ 21-25 M_Jup) are not covered, because saturated sources fail the shape test.
- Not searched: inside 3′, and masked areas (29% of 3-5′, 7% of 5-10′).
- Single Roman epoch, so no motion test.
- The checks added after the freeze are logged in amendment 5 of the pre-registration.
- The blind vetting was only partly blind (magnitudes had been seen).
