---
id: m33-hubble-webb-changed-stars
name: 'Deep fading of the variable star 2MASS J01335316+3038389 in M33'
short_description: 'A known red variable in M33 is now 1.6-2.0 magnitudes fainter in K than in any of 13 dated measurements of 2003-2018'
claim: 'The luminous red variable star 2MASS J01335316+3038389 in the galaxy M33 has faded far below its earlier range. In Webb images of December 2026 its K magnitude, converted from Webb filters, is 1.6-2.0 mag fainter than the faintest of 13 dated K measurements available to us from 2003 to 2018. At 1.5 micron it lost 2.15 mag between January 2024 and December 2026, in the same Webb filter and against 95 neighbouring stars. A drop of that size may be normal for this star; what is unusual is the level it reached. It is still visible at its old place, so it has not vanished. The star was already known to vary, and our fits give periods of roughly 760-960 days. The cause is open: new dust, an unusually deep minimum or a real loss of light.'
claim_type: measurement
status: candidate
kind: variable-star
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-24'
viewer: figure
images:
  figure: findings/assets/m33-hubble-webb-changed-stars/fade.webp
  figure_caption: 'Top: the star in 2017, 2024 and 2026 (2.4 arcsec wide, north up; the two Webb images share one brightness scale). Bottom: K magnitudes; the Webb values are converted from other filters'
coords:
  ra_deg: 23.47148
  dec_deg: 30.64413
identifiers:
- '2MASS J01335316+3038389'
- '[HBS2006] 232731'
summary_rows:
- label: K magnitude
  value: '14.4-15.9 in 2003-2018, about 16.4 in August 2022, 17.5-17.9 in December 2026'
  dim: 'Webb values converted from other filters'
- label: Same Webb filter
  value: '2.15 mag fainter at 1.5 micron in December 2026 than in January 2024'
  dim: '95 neighbours scatter by 0.09 mag; largest change 0.27 mag'
- label: Since Hubble
  value: '3.4 mag fainter at 1.5 micron than expected from the August 2017 images'
- label: Search behind it
  value: 'None of 10,817 bright Hubble stars in two Webb fields has vanished'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic)'
  observed_by: 'JWST programs 2128, 3436 and 9622; HST program 14610 (PHATTER); UKIRT (Javadi et al. 2011; UHS DR3); Spitzer; 2MASS'
data:
  survey: JWST, HST, UKIRT, Spitzer and 2MASS archives
  release: 'MAST public products and VizieR tables as of 2026-12-24'
known_check:
  date: '2026-12-25'
  sources: [Skydex and its open PRs, SIMBAD, VizieR tables, arXiv, Zenodo, GitHub, VSX]
  result: 'Known as a variable; no report of this fading found'
reproduce:
  command: python3 findings/code/m33-hubble-webb-changed-stars/verify.py findings/code/m33-hubble-webb-changed-stars findings/m33-hubble-webb-changed-stars.md
  files:
  - path: findings/code/m33-hubble-webb-changed-stars/verify.py
    label: Recompute the numbers on this page from the tables (Python 3, no packages)
  - path: findings/code/m33-hubble-webb-changed-stars/details.md
    label: Every test, failure and amendment
  - path: findings/code/m33-hubble-webb-changed-stars/prereg.md
    label: Plan written before the search, with all later changes
---

## Measured
| First date | Filter then (micron) | Filter in Dec 2026 (micron) | Fading (mag) | Comparison stars | Their scatter (mag) |
|---|---|---|---|---|---|
| Aug 2022 | F090W (0.9) | F090W (0.9) | 1.79 | 554 | 0.14 |
| Jan 2024 | F150W (1.5) | F150W (1.5) | 2.15 | 95 | 0.09 |
| Aug 2022 | F200W (2.0) | F212N (2.1) | 1.26 | 43 | 0.11 |
| Aug 2022 | F335M (3.4) | F360M (3.6) | 0.87 | 96 | 0.05 |
| Jan 2024 | F335M (3.4) | F360M (3.6) | 0.93 | 108 | 0.05 |
| Aug 2022 | F444W (4.4) | F430M (4.3) | 0.98 | 54 | 0.07 |
| Jan 2024 | F770W (7.7) | F770W (7.7) | 0.58 | 8 | 0.07 |

Fading is relative to the median of neighbouring stars in the same images. Where the two filters differ, the numbers are only approximate for so red a star. At 0.9 micron the star is now barely above the noise, so 1.79 is rather a lower limit.

- **Not an image fault:** 8 single 1.5 micron exposures of December 2026, each aligned on its own, give 3.3-3.6 mag of fading since Hubble. No star with more than 0.3 of its January 2024 brightness lies within 0.8 arcsec. An AI agent that did not know which star was which judged it fainter, point-like and with unchanged neighbours (second round; the first failed its control and was thrown out).
- **Not only in K:** with Webb alone, the star faded by 0.9-1.0 mag at 3.4-4.4 micron since 2022-24 (table). It is also 1.8 mag fainter at 3.6 micron than in the faintest of 14 Spitzer visits of 2004-2011, and 1.0 mag at 4.5 micron (12 visits). But most sources look fainter with Webb than with Spitzer: within 1 arcmin of this star by 1.2 mag at 3.6 micron and 0.4 mag at 4.5 micron (medians), and 10 of 56 and 8 of 33 by at least as much as this star. So the Spitzer comparison alone does not prove that the star is below its earlier range at these wavelengths. details.md gives the offsets.
- **When:** it was normal in December 1997 (2MASS, K 14.5) and November 2018 (K 15.3). In August 2022 it was already roughly 0.5 mag below its earlier range. From then to January 2024 it changed by less than 0.1 mag at 3.4 micron, so most of the later fading came after that.

## Inferred
- **Light lost:** between 1.5 and 7.6 micron it now gives nearly 3 times less light than in 2022-24, a loss of about 6,100 solar luminosities. All its light at 7.6-20.8 micron is now about 3,200. So dust seen there replaces at most about half of the loss, even if none of that light was there before. Dust that shines beyond 21 micron, dust spread unevenly around the star, or pulsation could hide the rest.
- **Type of star:** published as a red supergiant from its colours, with log L 5.03 (Massey et al. 2021), which is above the usual limit for AGB stars. But its large K swing (0.9 mag in the joint fit, 0.9-1.6 from the K data alone) and long period look more like a massive, dusty AGB star. There is no spectrum.

## Caveats
- **A large drop at 1.5 micron may be normal.** Its three J magnitudes of 2003-2006 span 2.1 mag. From J and K of October 2003, its faintest earlier date, we estimate roughly 100-160 uJy at 1.5 micron (a straight line between them was up to 0.4 mag too faint where H was also measured). In January 2024 it had 107; December 2026 is 2.1-2.6 mag below the 2003 level.
- **The period is uncertain.** UKIRT data alone prefer 815 days (762-919), Spitzer data alone 947 days (926-964); the ranges do not overlap. In August 2017 Hubble found the star about 1 mag fainter than the joint fit predicts, so the cycle is not strictly regular. The K data alone allow any phase in December 2026.
- **K is converted, and two ways disagree.** The star's own Webb fluxes give 17.85-17.95. The 35 comparison stars as red as this one give 17.53, but differ among themselves by 0.5 mag (1 sigma). We could not explain the gap, so we quote the range of both.
- **It was picked for its change,** as one of the two largest fades that were not moving stars among 10,817 stars. The tests of this star were chosen after we had seen it.
- **Our plan spoke against a page like this.** It labels a star that is fainter than 15.7 in F160W and redder than 0.7 in F110W-F160W a "probable AGB variable", which is "only counted" and "never a headline". The rule was written for two milder classes of change. This star meets both limits (16.27 and 1.00) but fell in the class "vanished". An amendment written after the results were seen (A4) says that such stars in that class "are treated the same way", but spells out only what to call them. The page was made anyway. The owner of this run chose the page after seeing the results; the rule was not mentioned to them then. It was raised in the last check before publication, and the owner kept the page.
- **Two of our four checks before the search failed as written.** 1 of 875 stars seen in both fields differed by more than 0.6 mag (allowed: none). Planted 1 mag changes of supergiants were found in 67.1% and 68.8% of cases (required: 70%). Our plan then required dropping the star classes concerned. The owner of this run kept those for vanished, strongly faded and brightened stars after seeing the results. The cuts were also changed after early runs of these checks, before the search.

## The search
We compared 10,817 bright Hubble stars with Webb images of December 2026; 10,243 had not been tested before. 30 met our fixed cuts for "vanished" (2.5 mag or more at 1.5 micron). Of these, 21 are foreground stars that had moved, 7 are very bright stars, still there but with saturated images, and two are red stars that are still visible: the star of this page, seen in all eight Webb filters though only weakly at 0.9 micron, and one described in details.md. Another 1,575 stars with data could not be tested, for example where exposures are badly aligned.

## What would settle it
One K image with a resolution of about 0.3 arcsec. Three stars at 0.8-1.6 arcsec are now each 1.5-1.9 times brighter than this one at 2.1 micron, so an ordinary image from the ground would blend them and suggest a recovery. If the old cycle still runs, the star should brighten again within one cycle, by 2029; its phase is not known well enough to say more. If it stays near its present level, this is no ordinary minimum.

## Prior work
Known as variable from UKIRT (Javadi et al. 2011, 2015) and in r and i (Hartman et al. 2006); also in Maravelias et al. 2026 as a probable red supergiant. We found no report of this fading. SIMBAD has no entry within 4 arcsec. Gaia DR4 has a variable star 1.3 arcsec away but not this one. NEOWISE and ZTF do not separate it from its neighbours. Not checked: the newest UKIRT table (Alizadeh et al., arXiv 2610.37591, not yet public), the light curve of Hartman et al. (download failed), ADS, TNS and ATel. Related Skydex pages on other stars: hst-f814w-faders-infrared-219, m33-rsg-optical-infrared-fade, rsg-m33-lmc-great-dimmings-2026, m31-m33-three-massive-star-episodic-events.

## Reproduce
findings/code/m33-hubble-webb-changed-stars/details.md lists every test, failure and amendment. The plan was committed before the search (commit d79d181ecc6f8581f738556b353fbed963c553cb), as were the cuts finally used (commit a4fb604b422f5045606ca25795ed37bca41e9a3f).

Code and history: https://github.com/lbillings-pixel/skydex/tree/6a707c7d458f69f1a30521072f2d4ec83cc1f4ff/analysis/m33-hubble-webb-changed-stars
