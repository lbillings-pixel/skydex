# Amendments to prereg.md (times: see the commit that adds each)

A1. Before any UKIDSS data beyond the calibration detector were read. Reason: gaps in the rules found while writing the code, not a result.
- "Appeared" also needs: no UKIDSS K source within 2.5 arcsec that is as bright as the Roman source plus 1 mag or brighter (UKIDSS may have merged two stars into one, half way between them);
  at least 3 UKIDSS K sources of that epoch in each quadrant within 25 arcsec (this is what "UKIDSS covered the place" means).
- An exposure in which Roman has no PSF measurement, or a fit quality number above 1,000, is left out if another exposure is good; if none is good the source is not used.
- Halo limits: for each 2MASS K range, the largest distance at which stars more than 60 arcsec from listed young stars still show more than 3 times the change rate of places far from bright stars
  (and more than 0.2%). Set by `select_k.py halo`, stored in halo.json, committed before the list is opened.
- G2 fails if fewer than 20,000 ordinary stars are available.

A2. Before any UKIDSS data beyond the calibration detector were read, and before any gate was run. Reason: terms the pre-registration uses without defining them, and faults found by testing
the code on the calibration detector (already seen) with planted movers and planted changes. New thresholds: `RULES_A2.json` and the keys "group" and "crosstalk" of `RULES.json`; no old key was changed.
The outputs of the tests named here are in `a2_tests.txt`.

Selection
- Movers. The pre-registration excludes fast movers from "a change"; the gate code did not, and the list code missed those that had moved by 1.1 to 2.5 arcsec. A star that moved by about 1 arcsec (53 mas/yr over 20 years)
  already looks like a fade of 1 mag. Now: a faded source is a mover if a Roman source within 0.5 mag of its UKIDSS K lies within 4 arcsec and has itself no UKIDSS K source of that epoch within 0.6 arcsec; a brightened one is a mover
  if such a mover lies within 4 arcsec and matches it in brightness; and any source within 1 arcsec of a Gaia DR4 star above 100 mas/yr, taken back to the UKIDSS year. Movers are counted apart, in the gate too.
  Gaia stars of 65 to 180 mas/yr are the control: how many are still left as a change is printed.
- Group. The K light of everything within 3 arcsec must have changed in the same direction by 0.5 to 2 times the change claimed for the source (UKIDSS sum within one frame set). This removes wrong splitting of blends by UKIDSS. It applies to tiers A and B.
- Second detection. A faded source must also be detected by UKIDSS in J, in H or in the other K epoch. K-only single detections are not counted.
- Crosstalk. The UKIDSS camera leaves false images at steps of 51.2 arcsec from bright stars, along the rows and columns. Which steps (1 to 8) from which stars (2MASS K classes) are masked is set from ordinary stars more than
  60 arcsec from listed young stars: the share of UKIDSS sources without their light in Roman at that step is more than 3 times the share half-way between steps (and than the overall share), with at least 3 cases.
  Set by `select_k.py xtalk`, stored in xtalk.json, committed before the list is opened. An image cannot show this fault: the false star is really in the UKIDSS image.

Classes (`classes.py`)
- Inside the cloud: at least 10 listed young stars within 8 arcmin.
- "In a published list of young stars" means Guieu+2009, Rebull+2011 (complete list and table 8), Fang+2020 table 4, Kuhn+2020 tables 2 and 7, within 1 arcsec. The list is named for each object; most are candidate lists, not members with a spectrum.
  Objects of Fang+2020 table 6 (infrared excess, not members) are never "likely young".
- Infrared excess, Spitzer: the K, [3.6], [4.5] rule of Gutermuth et al. (2009, appendix A.2) with their dereddening, [3.6] brighter than 14.5; magnitudes from GLIMPSE360, else from the Spitzer SEIP list. K is the UKIDSS epoch that gives the smaller excess.
- Infrared excess, WISE: W1-W2 above 0.5 and dereddened K-W2 above 0.5, no artefact flag in W1 or W2.
- WISE is used only if the other UKIDSS K sources within 6 arcsec together have less than half the K light of the source, and the WISE position is within 1.5 arcsec.
- Regular period: a sinusoid of 80 to 1,000 days on a straight line takes away at least 70% of the scatter of at least 15 points, half amplitude at least 0.15 mag, reached by at most 1% of 200 shuffled light curves; ZTF (nightly medians) or WISE visits.
  The WISE visits are half a year apart: a period below a year found from them alone is not quoted, only "regular".
- Long change in WISE (words "long eruption candidate", "long fade"): every visit from some date to the last one, at least 2 years, is brighter (or fainter) by 0.7 mag or more than the median of all earlier visits, of which there are at least 3.

Images
- One control per candidate: a tier A star without a change, within 0.06 degree of it, close to its old or new brightness. The reviewer sees the UKIDSS K image of the epoch of the change, the Roman image blurred to the same sharpness and the Roman image as taken,
  the first two on one brightness scale set by the zero points; numbers only, order at random. Question for each: is the star in the circle brighter, fainter, the same, or cannot tell.
- More than 60 candidates: tier A first, then tier B in order of the size of the change, up to 60; the rest is listed as "not looked at".
