# Pre-registration: roAp stars among Renson Ap stars in 200-s TESS data

Written before any light curve of a target was downloaded or read. Seen beforehand: target and sector lists (metadata), and three
QLP files of TIC 312111544 (a published roAp star, not a target), used by the prior-claim scan to test access.

## Question
Which magnetic Ap stars of the Renson & Manfroid (2009) catalogue, with 200-s full-frame data (sectors 56+) and no 2-min or 20-s TESS
data, show rapid pulsation (period 5-24 min)?

## Samples (targets.py)
- Targets: Renson stars typed Si, Sr, Cr or Eu; no TESS 2-min or 20-s target within 15 arcsec in sectors 1-111; images in sector 56 or later;
  brightest TIC star within 15 arcsec, within 1.5 mag of the catalogued V. Primary: types with Sr, Cr or Eu ("cool"). Secondary: Si only.
- Positive control: 46 roAp stars of Holdsworth et al. 2021 (sections 4.1 and 4.3), their QLP 200-s files only.

## Data
QLP light curves from MAST, SAP_FLUX, QUALITY 0, sectors 56+. Sectors with fewer than 2,000 points left out.

## Search (search.py)
0.5-d running median removed, 5-sigma clip, amplitude spectrum 10-216 /d per sector, power divided by its local mean. Sectors combined by
summing normalised power (Gamma(n) under noise). Detection: a peak at 60-216 /d with p < 1e-8 (about 0.1 false detections expected over 735
stars if the noise is white).

## Gates, in this order, before any target result is interpreted
1. Positive control: the published frequency (or its alias 432 - F) recovered within 0.1 /d in at least 60% of controls with data whose
   published TESS amplitude, after 200-s smearing, is above 5 times the measured noise. If lower: fix or stop.
2. Null: the target light curves with fluxes permuted (2 seeds): at most 1 detection per pass.
3. Completeness: one sine of 40, 80 and 160 ppm injected per target (frequency uniform 65-240 /d, smearing applied).

## Classification of target detections
- Rejected, instrumental: the same frequency (within 0.03 /d) detected in 3 or more targets, or in 2 targets within 1 degree, or a peak within
  0.03 /d of a harmonic of 1/d that is also seen in unrelated stars.
- Rejected, delta Scuti or combination: the frequency equals a sum, difference or low multiple (up to 6) of stronger peaks at 10-60 /d
  (within 0.03 /d), or the star has a stronger significant peak at 10-60 /d and the candidate is below 80 /d.
- Class A: 2 or more sectors, and the peak found again in the summed power of the other sectors after the best sector is left out (p < 1e-3 within
  0.05 /d).
- Class B: one sector only, or fails the repeat test. Reported separately, never counted as new roAp stars.

Every class A star is then tested with: own photometry from TESScut pixels, in at least two sectors (repeat at p < 1e-3); where the
signal peaks on the pixels, against the target and all Gaia sources within 63 arcsec and 5 mag (within 1 pixel of the target and no brighter or
equally close alternative); the true frequency when an alias above 216 /d is possible (both values stated unless the time stamps decide);
rotation period and rotational side lobes (reported, not required); Teff and spectral type.

## Prior claims
Before the target search: compare the target list with Balona 2022's table and the roAp lists in Holdsworth 2021 and 2024 and Rolo 2026, as far as they can be read.
Full check for every class A star: Skydex with open PRs, SIMBAD bibcodes, VizieR, VSX, arXiv, Zenodo, GitHub.

## Wording, fixed now
- Class A surviving all tests and not claimed before: "new roAp star candidate" (discovery claim, status candidate). "Confirmed" is not used.
- Already reported elsewhere: "independent recovery".
- No class A star: null result, with the measured completeness at 40, 80 and 160 ppm; no page unless the limit on the roAp fraction
  among cool stars is below the published 5.5%.

## Amendments
A1 (before any target light curve was read): (a) 39 of the 46 controls have a frequency in the tables of Holdsworth et al. 2021; only these can
be tested. (b) TIC 411247704 (HD 196470) is a known roAp star at 133.40 /d (Holdsworth et al. 2024 list): it stays in the search as a control and is
not counted as new. It is the only target found in our list of 892 known stars (data/known). Rolo et al. 2026 do not print their target list, so
the overlap with it is not checked. (c) The sector service returns a code 1751 for 47 stars; only sectors 56-111 are used: 729 stars with images,
287 of them cool, 2,441 files.
A2 (after gate 1 on the controls, before the target search): search.py listed at most 8 peaks over 10-216 /d, so a star with many slow pulsations
could hide a fast one (control TIC 394124612). Now up to 8 peaks are listed separately above and below 60 /d. The detection threshold is unchanged.
Gate 1 with the first version: 27 of 32 testable controls recovered.
A3 (after the target search, before any pixel data was downloaded): (a) HD 196470 has only sector 92 and no QLP file, so it was never searched. Its
pixels (sector 92) are the control of pixels.py instead: pass if 133.40 /d is found with p < 1e-3 within 0.5 pixel of the star.
(b) TIC 190600952 was searched in sectors 62 and 89 only. Sectors 109-111 are untouched data. Prediction: 121.53 and 128.53 /d (within 0.05 /d) are both
found in their combined pixel light curves with p < 1e-3. Failure of one is reported; failure of both removes the star.
(c) Frequencies, sectors, aperture (3x3 pixels) and tests are fixed in pixels.py.
A4 (after seeing the positions for TIC 149850524 only, 0.5-0.8 pixel off with formal errors of 0.1 pixel): formal errors ignore pointing jitter. The position
scatter is now measured with 40 equal signals planted on the star at empty frequencies, and the offset is compared with that distribution. The rule (within 1 pixel,
no equally good neighbour) is unchanged.
A5 (after pixels.py): the HD 196470 control could not be used (the star is at the detector edge in sector 92: 5,932 points, scatter 66%). Replacement controls,
named before their pixels were read: the known roAp stars TIC 363716787, 434449811 and 294266638, latest sector with a QLP file each; pass if the published frequency is found
with p < 1e-3 within 0.5 pixel in at least 2 of 3. Added tests: frequency stability between sectors for f and for 432 - f (alias), and rotation from the raw QLP flux.
A6 (exploratory, added after seeing the power spectra): test for rotational side lobes at f +- 1 and 2 rotation frequencies (sidelobes.py). Reported as exploratory, whatever the result.
A7 (after independent review, 2026-12-20): the review refitted the stars and found the 143.37 /d peak of TIC 149850524 to be the lower side lobe of a triplet centred at 143.468 /d, and a triplet centred at 130.15 /d in HD 102812. triplet.py (own code) reproduces both. The page now gives the centres as the pulsation frequencies; the detections, their p values and the cuts are unchanged. Also added: the position from the whole triplet, the time-stamp test of f against 432 - f, the faint neighbour of TIC 190600952, the corrected neighbour count of HD 161755, and the conflict between rotation period and line broadening in HD 102812. All of this is exploratory.
A8 (after a second independent review, 2026-12-20): the review found that the frozen position rule (within 1 pixel of the target and no brighter or equally close alternative) is not met by the 126.94 /d signal of HD 161755 (a faint Gaia star fits the position slightly better) nor by the 121.53 /d signal of TIC 190600952. Applying the rule as written: HD 161755 is removed from the claim and reported as a signal of uncertain origin; TIC 190600952 stays, because its 128.53 /d signal meets the rule.
