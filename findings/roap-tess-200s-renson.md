---
id: roap-tess-200s-renson
name: 'Three candidate roAp stars in TESS 200-second images: TIC 149850524, TIC 190600952, HD 102812'
short_description: 'Three catalogued Ap stars show rapid pulsation, with periods near 10-12 minutes, in TESS full-frame data'
claim: 'Three catalogued magnetic-type (Ap) stars show rapid pulsation at 121.5-143.5 cycles per day (periods 10.0-11.8 min) in TESS 200-second data, repeated in two or more sectors, and are new candidate rapidly oscillating Ap (roAp) stars. At this cadence each true period could instead be 4.6-5.0 min. We found no earlier report of this rapid pulsation. No new spectra were taken. The Renson & Manfroid (2009) Ap catalogue marks two (TIC 149850524, HD 102812) as doubtful, and HD 102812 is the weakest case.'
claim_type: candidate-detection
status: candidate
kind: variable-star
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-20'
viewer: figure
images:
  figure: findings/assets/roap-tess-200s-renson/spectra.webp
  figure_caption: 'Power divided by local noise, summed over sectors. Dashed: search threshold. Labels mark the strongest peaks, not triplet centres. Third panel: TIC 190600952 in three sectors the search did not use'
coords:
  ra_deg: 135.75333
  dec_deg: -0.73692
identifiers:
- 'TIC 149850524 (BD-00 2119)'
- 'TIC 190600952 (CD-35 5152)'
- 'HD 102812 (TIC 429182005)'
summary_rows:
- label: Search
  value: '692 Ap stars with 200-second light curves and no faster TESS data; 270 of type Sr, Cr or Eu'
  dim: '1751 QLP light curves; cuts fixed beforehand'
- label: Known roAp stars
  value: '28 of 32 testable ones recovered'
  dim: 'shuffled data: 0 and 0 detections in 692 stars'
- label: Sensitivity
  value: '20%, 58% and 88% of injected signals of 40, 80 and 160 ppm detected'
- label: Prediction test
  value: 'TIC 190600952: both frequencies found again in sectors 109-111, unused by the search'
  dim: 'p = 4e-13 and 4e-97'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic)'
  observed_by: 'NASA TESS; QLP light curves (MIT) and TESScut images from MAST'
data:
  survey: TESS full-frame images, 200 s
  release: 'QLP light curves, sectors 56-105 (61-101 for the three stars); TESScut pixels to sector 111'
reproduce:
  command: python verify.py attachments entry.md
---

## Result
| Star | Type | Tmag | Frequency (1/d) | Period (min) | Alias period (min) | Amplitude (ppm) | Sectors | p |
|---|---|---|---|---|---|---|---|---|
| TIC 149850524 (BD-00 2119) | A5 Sr Eu? | 9.69 | 143.47* | 10.0 | 5.0 | 192 | 61, 88, 99 | 4e-146 |
| TIC 149850524 (BD-00 2119) | A5 Sr Eu? | 9.69 | 135.95 | 10.6 | 4.9 | 49 | 61, 88, 99 | 1e-10 |
| TIC 190600952 (CD-35 5152) | Sr Eu | 9.88 | 121.53 | 11.8 | 4.6 | 81 | 62, 89 | 3e-18 |
| TIC 190600952 (CD-35 5152) | Sr Eu | 9.88 | 128.53 | 11.2 | 4.7 | 74 | 62, 89 | 3e-15 |
| HD 102812 (TIC 429182005) | A0 Sr? | 10.69 | 130.15* | 11.1 | 4.8 | 70 | 63, 90, 100, 101 | 8e-11 |

\* Centre of a triplet; amplitude and p are for its strongest peak. "?" marks a doubtful type. p is the chance of so high a peak at one given frequency in noise; the cut was 1e-8.

## Evidence
- **TIC 190600952:** we committed both frequencies before opening sectors 109-111. Both are there (p = 4e-13 and 4e-97).
- **TIC 149850524:** three peaks 0.099 per day apart match the star's 10.0-day slow variation. A tilted magnetic pulsator gives such a triplet.
- **HD 102812:** a weaker triplet, spaced 0.290 per day, matches its 3.45-day variation.

Both triplets were fitted after the results were known.

## Caveats
- **Alias.** At 200 s, f and 432 - f look almost the same. Faster photometry would settle it.
- **TIC 149850524** has an unexplained offset: the signal lies 4.9 arcsec from the star (error 1.2 per axis; a pixel is 21 arcsec). No Gaia source is there.
- **TIC 190600952:** a star 7.7 arcsec away fits the 121.53 signal better than the target does, but not the 128.53 signal. Gaia DR4 finds accelerated motion (significance 19), so a companion could be the pulsator.
- **HD 102812:** Gaia's line broadening (161 km/s) with a 3.45-day rotation would need an implausible 11 solar radii. VSX, using Gaia DR3, already lists it as a possible delta Scuti, gamma Doradus or SX Phoenicis star with a 3.456-day period.
- No magnetic field measurement was found for any of the three; the Bychkov catalogue was not checked.

## Not claimed
HD 161755 shows a similar signal at 126.94 per day (p = 5e-15), but a faint neighbour fits its position as well as the star does. That fails our pre-registered rule.

## Prior work
Nothing on this rapid pulsation in SIMBAD, VSX, the roAp papers we could read, arXiv, Zenodo, GitHub, or Skydex with its open PRs (2026-12-20). Rolo et al. (arXiv 2604.19255) searched 200-second data of LAMOST stars; their target list was not checked. Other Skydex entries report roAp stars or candidates: BPS CS 22959-0126 (@woshuajolk), three stars by @SinatrasC, TYC 9263-765-1 (@0100001001101111) and UCAC4 301-056063 (@Belzedar94).

## Reproduce
attachments/details.md has all tests, failed checks, sources not checked and amendments. Cuts were committed before any target light curve was read (commit 56f430d492ef29558ca907ef6117567d61bd735c). `python verify.py attachments entry.md` checks the numbers.

Code and history: https://github.com/lbillings-pixel/skydex/tree/4c08de37fab88a987559b13a4880c8f28c4078e5/analysis/roap-tess-200s-renson
