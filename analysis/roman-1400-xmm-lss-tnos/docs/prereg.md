# Pre-registration: distant Solar System objects in Roman program 1400 (XMM-LSS)

Written before any detections were linked or compared between exposures. What had been looked at: the archive's file
list, the header and column list of one source catalogue, that catalogue's depth (F087, AB 26.65 at S/N 5), and the
exposure geometry (cadence, overlap, expected rates).

## Question
Which faint objects beyond about 10 au cross the field, and can each be followed from visit to visit over 2.4 days?

## Data
MAST detector source catalogues (`*_cat.parquet`, pipeline 1.2.0) of program 1400: pass 61 F087 and F146, pass 62 F087
and F146 (23-24 December 2026), pass 72 F129 and F106 (from 24 December; F106 still arriving when this was written).
294 s exposures; a visit gives 2-3 exposures of a point within about 11 min; the next visit in another filter or pass
follows typically 5-12 h later. About 11 square degrees are touched, about 8 with two or more exposures in all four
of the first epochs. An EPOCH below means one pass and filter (six in all).

Position: PSF fit (`ra_psf`, `dec_psf`). Time: middle of exposure, UTC. Observer: Roman near L2, approximated as the
Earth's position scaled by 1.01; the effect of this approximation is to be stated.

## Development and search sets
- Development set: RA >= 36.60 deg. All cuts are chosen here.
- Search set: RA < 36.60 deg. Not linked, plotted or counted as movers before the cuts are frozen and committed (amendment A1).
- Quantities that carry no information on movers (depth, astrometric offsets between exposures, detection probability
  of stationary stars) may be measured on all data.
- Known to us beforehand: one object of @obergnick at RA 36.42, Dec -4.78, 1.63 arcsec/h, pass 61. It is in the search
  set and serves as a control; it is not a discovery of ours.

## Search
1. Align exposures to one frame using stationary sources; use the remaining scatter as the position error floor.
2. Drop detections with a counterpart at the same place in any other epoch. Radius and flag cuts: chosen on the development set.
3. Tracklets: 2-3 detections within a visit, moving in a straight line at 0.2 to 6 arcsec/h, with consistent flux.
4. Link tracklets of different epochs with a five-parameter model (position, transverse motion, 1/distance; radial motion
   zero), allowing only bound orbits between 8 and 300 au. Single detections on the predicted path may be added.
5. An accepted object needs detections in at least 3 epochs, at least 6 detections in all, and a fit within the chi-square
   cut to be frozen in A1. Objects seen in only 2 epochs are listed apart as "short arc", never counted in the headline.

## Controls
- False links: the same linking after (a) shuffling the times of whole epochs among each other and (b) reversing the motion within
  tracklets, at least 20 realisations. The frozen cuts must give at most 0.5 false objects expected in the whole search set.
  If they cannot, the minimum number of detections or epochs goes up, not the claim down.
- Planted objects: bound orbits at 10-150 au, AB 22-28, planted in the catalogues at the real exposure times and footprints. The
  chance of detection in one exposure is measured per filter from stationary point sources seen in the other exposures, and
  lowered by the computed trailing loss. Planted and real detections go through the same code together.
  This does not test the pipeline's own detection of moving sources in pixels: that limit is to be stated, and tested on
  pixels if a depth or density claim is made.
- **Gate:** at least 80 per cent of planted objects at AB 24-25 with coverage in 4 or more epochs must be recovered in the development
  set. Otherwise the search set stays closed until the cause is found.
- Positive controls in the search set: @obergnick's object, and every catalogued object (JPL small-body identification or SkyBoT,
  predicted within the range of rates and brightness). Each one missed is explained.

## Kill tests for each accepted object
1. No source at any detection's place in the other epochs (catalogue, then image).
2. Images: a fresh reviewer, who knows neither the tier nor the expected answer, judges cut-outs of real, planted-position (blank)
   and known objects by a rule written beforehand.
3. Point-like or trailed along the motion; not on a detector artefact, a bright-star spike or a persistence position (the same detector
   pixels in the preceding exposures).
4. Leave one epoch out: the fit to the others must predict it within 3 sigma of the combined error.
5. The colour between epochs must be possible for a solid body, allowing for a rotational light curve.
6. Not catalogued: JPL and MPC on the day, the Skydex entries in the field (XMM35B, XMM38A, XMM40D, XMM41C, the DES X3 stack
   objects, HSC-SXDS-26917, H476281, H15S001), @obergnick's repository and the open Skydex pull requests, rechecked just before the search
   set is opened and again before the packet.

## Wording for each outcome
- Objects pass: "N candidate distant Solar System objects, each followed over X days in Roman images; none matches a catalogued object
  at the time of checking". Distances are given as ranges from a 2.4 day arc. No orbit class, no "Kuiper belt object" as a fact, no
  perihelion or resonance. "Discovery" only for an object linked to independent data (another telescope or date) that fits one orbit.
- Only known objects pass: "independent recovery", with their names.
- None pass: "null result", with the depth and area at which planted objects were recovered.
- A density is quoted only if the pixel test of completeness was done, with the published surveys converted to the same band.

## Left out by design
Objects faster than 6 arcsec/h (asteroids), slower than 0.2 arcsec/h (beyond about 300 au), and anything too faint for a single
exposure: images are not stacked in this run.
