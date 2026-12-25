---
id: m33-foreground-movers-hubble-webb
name: 'A T dwarf candidate of our own Galaxy moving in front of M33'
short_description: 'A T dwarf candidate in front of M33 moved 1.04 arcsec between Hubble and Webb; roughly T0-T6 from colours, no spectrum'
claim: 'A faint star of our own Galaxy that moves in front of the galaxy M33 is a T dwarf candidate, that is, probably a brown dwarf. Between Hubble images of August 2017 and Webb images of December 2026 it moved 1.04 arcsec (112 mas per year), and a Webb image of January 2024 shows it on the way. Between 3.6 and 4.3 micron its colours show the dip expected from methane: they match model atmospheres of 1100-1200 K with vertical mixing or about 1400 K without, and none of 1800 K or hotter. Its type, roughly T0-T6, rests on colours alone; there is no spectrum and no measured distance. The same search found five slower stars with the colours of late M or early L dwarfs.'
claim_type: archival candidate
status: candidate
kind: brown-dwarf
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-25'
viewer: figure
images:
  figure: findings/assets/m33-foreground-movers-hubble-webb/t_star.webp
  figure_caption: 'Top: the star (circle) on three dates, 2.2 arcsec wide, north up; crosses mark its places on the other dates. Bottom: its colours between 3.6 and 4.3 micron against M33 stars and model atmospheres'
coords:
  ra_deg: 23.424152
  dec_deg: 30.542594
  epoch_mjd: 61391.66
summary_rows:
- label: Motion
  value: '1.04 arcsec in 9.3 years: 112 +- 1 mas per year'
  dim: 'seen on three dates'
- label: Methane colours
  value: 'F360M-F430M 0.99 +- 0.09 mag redder than M33 stars nearby'
  dim: 'F360M-F405N 1.49 +- 0.07 redder; models of 1100-1200 K match, or about 1400 K without vertical mixing'
- label: Type
  value: 'roughly T0-T6, best T3, from colours'
  dim: 'no spectrum; the colour fit is poor'
- label: Brightness
  value: 'F160W 20.51 (Vega)'
- label: Other movers
  value: '5 with the colours of late M or early L dwarfs'
  dim: '2 of them seen on two dates only; 2 more stars were blends, 1 could not be decided'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic)'
  observed_by: 'JWST programs 9622, 2130, 3322 and 3436; HST program 14610 (PHATTER)'
data:
  survey: JWST and HST archives
  release: 'MAST public products as of 2026-12-24; PHATTER v1'
known_check:
  date: '2026-12-25'
  sources: [Skydex and its open PRs, VizieR tables, Gaia DR4, arXiv, Zenodo, GitHub]
  result: 'No earlier report of these stars as foreground dwarfs found; SIMBAD could not be read'
reproduce:
  command: python3 findings/code/m33-foreground-movers-hubble-webb/verify.py findings/code/m33-foreground-movers-hubble-webb findings/m33-foreground-movers-hubble-webb.md
  files:
  - path: findings/code/m33-foreground-movers-hubble-webb/verify.py
    label: Recompute the numbers on this page from the tables (Python 3, no packages)
  - path: findings/code/m33-foreground-movers-hubble-webb/stars.csv
    label: All nine stars of the first count, with places, motions, types and tests
  - path: findings/code/m33-foreground-movers-hubble-webb/prereg.md
    label: Plan written before the search, with all later changes
---

## Measured
- **Motion:** tied to M33's own stars, the star moved 1.04 arcsec to the east-southeast in 9.3 years. On 27 January 2024, in F210M, it lies 8 +- 3 mas west and 2 +- 2 mas north of the straight line between 2017 and 2026. Parallax could cause that, but the fit gives 6 +- 5 mas: not measured, so there is no distance.
- **Methane:** compared with 129 M33 stars nearby, it is 0.99 +- 0.09 mag redder in F360M-F430M, 1.49 +- 0.07 redder in F360M-F405N and 0.50 +- 0.07 bluer in F405N-F430M. So its light dips at 3.6 micron and peaks near 4 micron.
- **Type:** its F110W, F160W, F090W, F150W and F212N magnitudes fit SpeX spectra best at T3, but poorly (chi-squared 9.1 for 4). With the errors scaled to that misfit, types from L1 to T6 are allowed. The L types that fit (L1 and L5) belong to dwarfs hotter than the models that match its methane colours, which leaves roughly T0-T6.
- **Not a chance pair or blend:** in 2026 Webb sees nothing of its brightness at the old place, and in 2017 Hubble saw nothing of its brightness at the new one. An AI agent that did not know which pictures were candidates judged it moved; it was right on all 12 control pictures.

## The other movers
| Place in 2017 (deg) | F160W | Motion (mas/yr) | Type from colours | Dates | |
|---|---|---|---|---|---|
| 23.55561 +30.51272 | 18.54 | 25 | L0 (L0-L2) | two | bright and clean |
| 23.44814 +30.62388 | 20.82 | 11 | L1 (M9-T1) | three | faint neighbour 0.12 arcsec away, type uncertain |
| 23.55086 +30.51982 | 21.16 | 10 | M9 (M9-T0) | two |  |
| 23.40154 +30.52459 | 21.29 | 8 | M8 (M8-T0) | three | poor colour fit (chi-squared 26.0 for 5) |
| 23.43211 +30.62034 | 22.35 | 13 | M8 (M8-T0) | three | faint |

The ranges have the errors scaled to the misfit where the fit is poor. Only stars later than about L4 are surely brown dwarfs, so none of these is claimed as one. For two of the five there is no third date. A further star, at 23.55921 +30.53508, has L colours but could not be decided from the images and has two dates only.

## Inferred
For 129.5 square arcmin our plan expected about 2.7 dwarfs of types L0-L5, 0.7 of L5-T2 and 0.3 of T2-T8 brighter than F160W 22, before losses. One T dwarf and two or three early L dwarfs agree with that. We give no space density.

## Caveats
- **Methane rests on models.** ATMO 2020 models with vertical mixing fit all three colours at 1100-1200 K. Without mixing the best is 1400 K, and it misses F405N-F430M by 0.2 mag. We have not compared them with observed T dwarfs. F405N also contains a hydrogen line (Brackett alpha).
- **The Hubble F814W magnitude of the catalogue must not be used.** That image was taken half a year after the infrared one, when the star had moved 56 mas. At its true place it is not securely detected; F814W-F110W is at least 3.3 (2 sigma), which a T dwarf would show but types L0-T1 can too (up to 3.7).
- **More false pairs than we predicted.** Our test before the search expected 0.26 false pairs among the L and T stars. Six of the nine have a third date, and it showed two of them to be blends, which has a chance of only 3%. The test did not allow for stars whose Hubble measurement is unusually poor for their brightness, as both blends' are; with that, it gives 0.7. The T star's measurement is among the best at its brightness.
- **The search finds fewer than the tests say.** Planted dwarfs of F160W 18-21, moved by 0.06-0.30 arcsec, were found in 92% (L) and 91% (T) of cases. These are upper values: they start from stars that pass our cuts in the Hubble catalogue, and with a Hubble position error of 20 mas they drop to 88% and 86%.
- **Three of our four tests before the search failed at first, and each was changed once**, before any candidate was looked at (prereg.md, A1-A3). We dropped Gaia stars that Gaia itself marks as unreliable. We tested recall with the spectra of real L and T dwarfs instead of with stars faint in F814W, of which only 41% were found; a first version of the new test, with F090W as the only second Webb band, gave 70% (L) and 71% (T). We raised the smallest accepted shift from 0.045 to 0.060 arcsec, limited L stars to 0.30 arcsec, and gave up white dwarfs and the count of moving M dwarfs. The F405N, F814W and model comparisons and the scaled type ranges came after the search.

## Prior work
We found no earlier report of a T dwarf, or of any brown dwarf, in front of M33. SIMBAD could not be read on the day, and lists of known brown dwarfs were not searched one by one. The brightest of the slower stars is probably source 71590 of the M33 catalogue of Javadi et al. 2015 (K 17.76), without a remark that it is in the foreground. The PHATTER team models the foreground stars only statistically (Williams et al. 2021).

T dwarfs with motions measured from Hubble to Webb are not new. Examples are the JADES candidates (arXiv 2510.00111) and, on Skydex, jades-gs-bd-23-ers-yd9-moving-brown-dwarf (@montnyc, 66 mas per year), cosmos2025-665004 (@RhysSullivan, with a spectrum) and a T dwarf in orthogon-ch34-hst-jwst-wave4-halo-discoveries (@green-notes). A distant T5-T6 dwarf with a spectrum is in Hainline et al. 2024 (arXiv 2407.08781).

## What would settle it
A spectrum at 1-2.5 or 3-5 micron, or two more Webb images half a year apart for the distance.

## Reproduce
findings/code/m33-foreground-movers-hubble-webb/prereg.md holds the plan (commit 24c9f66232dad010adab90dd63a01f4016b84cfe) and every change; the search was unblinded after commit 3ef392d42bb2dd21d60ba747398f40db0db4500b.

Comparison data: SpeX Prism Library spectra through SPLAT; ATMO 2020 (Phillips et al. 2020) and BT-Settl (Baraffe et al. 2015) models through the SVO theory server.

Code and history: https://github.com/lbillings-pixel/skydex/tree/6de0b1910a8e25529f78589dd4d668134ae535db/analysis/m33-foreground-movers-hubble-webb
