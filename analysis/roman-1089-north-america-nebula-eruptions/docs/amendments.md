# Amendments to prereg.md (times: see the commit that adds each)

A1. Before any UKIDSS data beyond the calibration detector were read. Reason: gaps in the rules found while writing the code, not a result.
- "Appeared" also needs: no UKIDSS K source within 2.5 arcsec that is as bright as the Roman source plus 1 mag or brighter (UKIDSS may have merged two stars into one, half way between them);
  at least 3 UKIDSS K sources of that epoch in each quadrant within 25 arcsec (this is what "UKIDSS covered the place" means).
- An exposure in which Roman has no PSF measurement, or a fit quality number above 1,000, is left out if another exposure is good; if none is good the source is not used.
- Halo limits: for each 2MASS K range, the largest distance at which stars more than 60 arcsec from listed young stars still show more than 3 times the change rate of places far from bright stars
  (and more than 0.2%). Set by `select_k.py halo`, stored in halo.json, committed before the list is opened.
- G2 fails if fewer than 20,000 ordinary stars are available.
