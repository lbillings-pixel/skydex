# Pre-registration: later Roman passes for all 178 distant candidates of `roman-1400-xmm-lss-tnos`

Written before any catalogue is fetched or read for this work, except as disclosed below. Asked for by the owner of the run on 28 December 2026. Later changes are amendments, each with its reason.

## Question
Are the 164 accepted and 14 provisional objects of the search field where their published detections put them in the later Roman passes, and how far away are they with the longer arc?

## Data
Roman program 1400 source catalogues at MAST that were not used to link the objects: late F106 of pass 72, passes 73, 63, 75, 76, and any newer pass in MAST's list on the day of the download. The list is made once and kept.

## Already seen by the author
- The held-out test of the first page (pass 73 and late F106 of pass 72): most of the objects it covers were found again; those with 3 or 4 epochs did worse (6 of 16 not found) than those with 5 or 6 (7 of 82).
- Step 1 of `roman-1400-tno-decam-orbits`: 25 objects brighter than magnitude 25, some of them among the 164, with these same passes and the code reused here (73 per cent of the covering exposures gave a match; 1 false match in 2,896).
  That result stays frozen; the DECam run does not use anything from here.
- @WoshuaJolk's page `98au-object` on S059 (R1400-S059): seven later detections, 98.5 au. Its text was read, its table of positions was not.

## Matching
In time order, refitting after each exposure group (3 hours of one pass and filter). A detection is taken if it is
1. inside the 3-sigma prediction with all distances the fit allows (at least 0.10, at most 1.5 arcsec, 0.03 arcsec alignment error included),
2. at S/N 4 or more and within 0.75 mag of the object's median, after the median colour of the objects in that filter (F213: colour from a first pass within 1.2 mag, as in the earlier run),
3. not at a fixed source (nothing within 0.3 arcsec in any exposure of another epoch).
Two candidates in one exposure: neither is taken. Exposures with a fixed source within 0.3 arcsec of the predicted place do not count as covering.
**False rate:** the same search at 8 places 60 arcsec away for every object and exposure, in bins of magnitude (below 25, 25 to 26, above 26).

## Seen again
An object is **seen again** if its matches come from at least 2 exposure groups and the chance to get that many false matches in its covering exposures (binomial, 95 per cent upper limit of the false rate of its bin) is below 1 in 10,000.
Over 178 objects this allows at most 0.02 false ones. A bin whose false rate is above 3 per cent per exposure is reported without this verdict.

## Not seen again
The chance to detect an object in an exposure is measured, not assumed: the share of fixed point-like sources of the same magnitude and filter, known from other epochs, that the exposure's catalogue has under the same cuts.
The object's flux is taken as 0.75 of its catalogue flux, because fluxes near the limit run bright (measured at 0.65 to 0.85 on the first page). An object is **not confirmed** if at least 3 detections are expected and the chance of
seeing as few as were seen is below 1 per cent. These are named on the page and leave the count. All others that are not seen again are "not testable". Provisional objects are counted apart and are not promoted.

## Distances
Fit to all positions with the Sun and the four giant planets and a weak bound-orbit prior. Given: best distance, formal 95 per cent range, and the range when any one pass is left out. The larger of the two is the quoted range.
No semimajor axis, class or resonance is given: 4.4 days cannot carry them. A perihelion limit is given only for objects beyond 60 au, with its range when any one pass is left out.

## Controls, before the 178 are opened
1. The known objects of the first page (true distances from JPL) go through the same code: each distance within 3 sigma and within 2 per cent; all with 3 or more expected detections seen again.
2. The 25 objects of the earlier run give the same matches with the new code (it reads the sky in tiles; nothing else may change).
A control that fails stops the work until the cause is found and logged.

## Known objects and earlier claims
On the day the page is made: JPL, SkyBoT, the Skydex entries and open pull requests, Zenodo, arXiv; Minor Planet Center files if they can be read, otherwise "not checked". S059's later detections were first published by @WoshuaJolk and are credited. Nothing is submitted anywhere.

## Wording
- "Later Roman images show N of 164 distant candidates where their first detections predict; the arc grows from 1.8 to 4.4 days and the typical distance error falls from X to Y au." Claim type: confirmation of our own page. Status: candidates.
- The not-confirmed objects are named in the summary, whatever their number.
