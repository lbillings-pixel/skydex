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

---
# Amendment A1: cuts frozen on the development set, before the search set was linked

Commit time: see `git log`. The search set (RA < 36.60) had not been merged, filtered or linked. Its catalogues were only being downloaded.

**What the development set showed** (RA >= 36.60, 1.95 sq deg with two or more exposures in three or more epochs):
59 chains pass the acceptance rule. Planted objects: 0.99 of 405 recovered at AB 24-25 (gate 0.80), above 0.95 to AB 26.5 (F087), 0.68 at
26.5-27, about 0 beyond 27. Controls with the
frozen code: 26 realisations (25 epoch shifts, 1 mirror) gave no accepted chain; the longest had 5 detections. Scaled to the search
set (about 4 times the area) that is at most about 0.5 false objects expected (95 per cent limit).

**Frozen cuts** (`run_search.py` CUT, `link.py` defaults)
- Detection: S/N >= 4.5; no detection of another epoch within 0.15 arcsec; `psf_gof` < 2.2 + (S/N / 15)^2; `sharpness` -0.1 to 1.12; `semimajor` < 0.35 arcsec.
- Position error: catalogue error with 9 mas added in quadrature (measured on the development chains: extra scatter along the motion).
- Tracklet: 0.2-6 arcsec/h, within 1 h, fluxes consistent within 5 sigma and 15 per cent.
- Path: distances 8-300 au, bound; a detection is added within 4 sigma of the path for any distance still allowed, if chi-square rises by < 16.
- **Accepted object: >= 6 detections in >= 3 epochs, chi-square per degree of freedom < 4.5.** Chains with 5 detections in 3 epochs, or in 2 epochs only, are not accepted.
- Observer: Roman's position from JPL Horizons (-211), replacing the Earth x 1.01 approximation of the pre-registration.

**Changes to the pre-registration, with reasons**
- Control (a), shuffled epoch times, is replaced by shifting each epoch by its own 150-400 arcsec: this also breaks all real links and keeps the visit
  pattern. A first version (random mirror flips) left real objects intact when epochs drew the same flip; it was dropped.
- Control (b), reversed motion, is done as an east-west mirror of the whole sky.
- The linker first kept only its best distance and lost near, fast objects (recovery 0.5-0.8 inside 40 au). It now follows all allowed distances.
- The number expected in the search set, scaled by area from the development set, is 59 x (its area / 1.95 sq deg). A count that differs by more than a factor 1.5 is to be
  explained before anything is claimed.

**Not yet done:** image checks, catalogued objects, pixel-level planting. The development objects are reported with the search-set objects but marked, since the cuts were chosen on them.

---
# Amendment A2: asteroids, short arcs, development objects (still before the search set is opened)

Reason: an outside audit of the plan raised three points after A1 had been committed. Each was checked before being adopted. The search set was still
closed: its catalogues were about half downloaded and had not been merged, filtered or linked.

1. **Asteroids as negative controls** (`plant.py ... asteroid`, `freedist.py`, `accept.py`). Main-belt, Hilda and Trojan orbits slower than 6.5 arcsec/h
   were planted in the development set: 5,469 had detections in 3 or more epochs, in 8 sets. **The A1 rule failed this test:** it accepted 54 of
   them before any distance test. All had 6 or 7 detections in exactly 3 epochs, most with an unrelated detection in the chain. New rule:
   - every chain is refitted with the distance free from 0.5 to 300 au (radial motion and the Sun's gravity included);
   - **accepted**: the A1 rule, and the whole free-distance range (chi-square within 9 of the best, scaled) at 8 au or more, and
     **at least 8 detections or at least 4 epochs**;
   - **provisional**: passes all but the last condition; listed apart, never counted in the headline.
   No planted asteroid is accepted under it (0 of 5,469); 31 are provisional. The rule was chosen on the first set (1,118) and held on the seven later ones (4,351).
   Planted distant objects still accepted with 4 or more epochs covered: 399 of 405 at AB 24-25, 177 of 187 at AB 26-26.5.
   Development set: 51 accepted, 8 provisional; no accepted or provisional chain allows a distance below 8 au.
2. **Short arcs (2 epochs) are not listed at all.** Of 638 planted asteroids linked in 2 epochs, 636 allow a distance below 6 au: such arcs cannot tell an
   asteroid from a distant object. This replaces the "short arc" list of the pre-registration.
3. **Development-set objects (RA >= 36.60) are reported in their own table**, with the statement that the cuts were tuned on them. The headline count is the
   search set alone.

The expected count for the search set (A1) now scales from 51 accepted, not 59.

---
# Correction to A1 and rule for the catalogued controls (still before the search set is opened)

- A1 says that the longest chain in the 26 controls had 5 detections. That is wrong: seven controls hold chains of 6 (eight chains), all in exactly 2
  epochs; the longest chain in 3 or more epochs had 5. No control chain passes the A1 or A2 rule, so no cut changes.
- Catalogued bodies beyond 5 au (`known.py`: JPL small-body identification from Roman's own position, 23-25 December, six times) were looked up
  before opening: 2013 TJ229, 2015 TP362, 2015 TQ454, 2017 RZ137, 2025 VG39, 2025 WX46. They and J022540.9-044643 are the positive controls.
- A chain is identified with a catalogued body if it lies within 30 arcsec of the predicted place at the same time and its rate agrees within 0.1 arcsec/h
  on each axis. An offset beyond 30 arcsec with an agreeing rate is reported as "possible, not identified". Each control outside the footprint of
  3 epochs, or missed, is listed with the reason.
- The packet states how many accepted objects have only 3 epochs. "0 of 5,469 planted asteroids" is the result of this test, not a guarantee.

---
# Amendment A3: which exposures are linked, and a held-out epoch (still before the search set is opened)

Seen so far of the new data: MAST's file list only (`reinv.py`, 25 December 16:2x UTC). Pass 72 F106 is still incomplete there (949 detector
catalogues of about 1,728) and a further epoch, pass 73 F129, has begun to arrive (exposures from 25 December 12:07 UTC). No catalogue of pass 73 was read.

- **Linked:** passes 61, 62 and 72 as in the pre-registration, with the F106 catalogues listed at MAST when the main download ends. Files
  refused or missing at MAST after a retry are listed in the packet. F106 catalogues arriving later are not added to the linking.
- **Held out:** pass 73, and F106 of pass 72 that arrives later. They are used only to test objects already accepted, never to find, rescue or
  promote one, nor to change a cut. If they have not arrived when the packet is written, the packet says so.
- **Test:** each accepted object's place in a held-out exposure is predicted from its frozen fit (all distances still allowed). Success: a detection
  passing the A1 detection cuts within 4 sigma of the predicted path (prediction and position error combined), flux consistent within 0.75 mag allowing
  for colour. The same is done at 8 false places per object, 60 arcsec away around it. Only objects whose predicted places are inside at least 2 held-out exposures count.
- **Expectation:** at least 80 per cent of the accepted objects brighter than AB 26 succeed. If fewer do, the headline count is not claimed until the
  cause is known. An object covered by at least 2 held-out exposures, brighter than AB 25.5 and seen in none, is listed as "not confirmed" and leaves the headline.

---
# Deviation log, written after the search set was opened

- **F106 of pass 72.** A3 links the F106 catalogues listed at MAST when the main download ended (1,399). The downloader's own limit of 25 failed
  files (all "not found" at MAST although listed) stopped it, without a further retry, so 1,256 were linked. This was noticed when the
  results came out. The remaining 143 are not added; they join the held-out set. No cut was changed.
- **First result, frozen cuts:** search set 171 accepted, 14 provisional; development set 51 accepted, 9 provisional (one more than before: F106 was more complete).
  One accepted object fails kill test 4 (leave one epoch out, 4.2 sigma) and leaves the headline count.
- **Held-out test, order fixed before the first run (2026-12-25 18:37 UTC):** one interim run now (427 F106 catalogues of pass 72, 664 of pass 73) and one final run when pass 73 is complete at MAST
  or when the packet is written, whichever is first. The final run is the one that counts under A3; both are reported.
- **Independent red team (25 December, before the final held-out run).** No candidate fell; the text was corrected. Deviations that this log had not yet named:
  - Kill test 2 asked for images of each accepted object. 36 of the 171 in the search field were viewed (`image_review.md`), because each image is 214 MB.
  - Kill test 6 asked for a check at the Minor Planet Center on the day. Its services were not queried; this session may not contact them. JPL, SkyBoT and the Skydex entries were checked.
  - Kill tests 3 (artefacts, persistence) and 5 (colour) were done after opening, without thresholds written beforehand: no two detections of accepted objects within 3 pixels of each
    other on one detector, no warning flag, no catalogued source brighter than AB 18 at the same pixels in the hour before (`persist.py`), no colour beyond 4 sigma from the median with 0.15 mag allowed for rotation.
  - Added after the review: 4,000 slow asteroids planted at F087 AB 26-27.5 (`plant.py`, `pooldp.py`), because the planned ones ended at AB 26. No cut was changed.
- **Held-out test.** The reviewer ran the frozen `heldout.py` on the catalogues present at that time (1,133 of pass 73): 85 of 98 in the search field, 45 of 48 brighter than AB 26. So its outcome was known before
  the final run. The rule for the final run is unchanged: it is made when the packet is written, with every pass 73 catalogue that MAST then has, and it counts whatever it gives.
  "Found" means a matching detection in at least one covering exposure; A3 did not say this in so many words.

---
# Amendment A4: images of the unused exposures (written after the held-out result, before any of these images was fetched)

Prompted by results already seen: in the final held-out run, 6 of 16 search-field objects with 3 or 4 epochs were not found, against 7 of 82 with 5 or 6 epochs.
That split was chosen after the misses were seen. The catalogues cannot tell a real object at the detection limit from a wrong link or a wrong
path. The images can. The acceptance rule and the final held-out run stay as they are.

- **Objects** (`forced.py plan`, from catalogues only; `forced_plan.json` holds every place, exposure and flux used below). Asked about: R1400-S107, S120, S121, S125, S129.
  Compared: missed objects with 5 or 6 epochs, S070, S073, S081, S094, S104; and the five faintest objects that were found, S050, S076, S156, S088, S116.
  Not S091 (2 arcsec from an AB 17.9 star), S077 and S078 (at a brighter source).
- **Exposures.** Those of the final held-out run. The flux is measured with the PSF at the predicted place, although a catalogue source may be missing. Used: exposures in which no
  fixed source (seen in 2 or more searched exposures) lies closer to the path than a clearance set by its brightness and size. If one does, but not within 0.1 arcsec or 35 per cent of
  the clearance, an F129 exposure is used after subtracting the flux at the same sky place in up to two pass 72 F129 images, taken when the object was elsewhere. Fewer than 2 usable exposures: undecided.
  So S070 is undecided from the start (1 usable); S125 has 2, S120 3 and S129 3. 47 images, about 10 GB.
- **Places tried.** The path for every distance the frozen fit still allows, 0.03 arcsec apart, times offsets within 2.5 sigma of the prediction and alignment error, the same in all exposures of an object. The
  highest combined signal-to-noise ratio counts, provided that the signal without its strongest exposure is still 1.5 sigma or more.
- **False rate.** The same search, with the same number of places tried, at up to 4,000 blank places near the object, as clear of fixed sources as its own path (with a neighbour if templates are
  used). The threshold is the value that 0.2 per cent of them exceed.
- **Expected flux.** Catalogue fluxes near the limit run bright. The flux is therefore fitted to the searched exposures with the non-detections included: for these objects it is 0.65 to 0.85 of the catalogue
  median. Its one-sided 95 per cent lower limit is the LOWEST FLUX. Sources of that flux, with 0.15 mag of scatter for rotation and colour, are added to the blank places, and the share above the threshold is the recovery.
- **Verdicts, fixed now.**
  PRESENT: above the threshold, and 0.4 to 2.5 times the fitted flux.
  ABSENT: not above the threshold, and recovery at the lowest flux 95 per cent or more.
  UNDECIDED: everything else.
- **Validity.** At least 4 of the 5 found objects must come out PRESENT. Otherwise the test is void and all ten are undecided.
- **Consequences.** An ABSENT object among the ten leaves the 164 and is listed with the reason. PRESENT and UNDECIDED objects stay; undecided ones are marked. The page gives all three counts. PRESENT is support for the object, not a
  new detection count: the held-out numbers do not change. A found object that comes out ABSENT is reported and kept, because the catalogue has it at the predicted place.
- **Order.** The code was tried on invented images only (8 objects put in, 7 left out: no wrong verdict). First run on the real images without looking at the objects' own places (PSF, flux scale, thresholds, recovery); a fault found there is mended and logged; then one run on the objects' places.

---
# Correction to A4: faults found in the calibration run (before any flux at an object's own place was measured)

The calibration run on the real images uses stars, blank places and invented objects only. It gave the catalogue fluxes of 4,008 stars back to 1 per cent (scatter 3 per cent), and showed these faults, all mended
in `forced.py` before the objects' own places were read:

- Stars with a dead pixel in the fitted part are left out.
- Blank places partly off the detector, or on a dead pixel, had counted as places without a signal. They are no longer drawn.
- The list of fixed sources lacked those without a PSF fit in the catalogue. They are added (19 more). No exposure changed its class; `forced_plan.json` is the new plan, with the same 47 images.
- Cosmic rays and pixel defects in ONE exposure set the threshold in several fields. New condition, the same for objects, blank places and invented objects: the strongest exposure must agree
  with the rest combined, within 3.5 sigma and 25 per cent.
- Blank places for exposures with a template could lie much closer to much brighter sources than the object does. Their neighbours may now be at most 1.2 times as large in clearance and not below 0.8 times as distant, relative
  to the clearance, as the object's own.

After this the recovery at the lowest flux is 95 per cent or more for every object except S125 (93), S129 (84) and S104 (0.4; a very bright star 5 arcsec away). These three can come out PRESENT or UNDECIDED, not ABSENT; S070 is
undecided. The verdict rules, the validity rule and the consequences of A4 are unchanged.

---
# Result of A4

One run on the objects' own places (`forced_final.json`), after the correction above had been committed. Valid: 5 of 5 found objects PRESENT. Of the ten missed objects 8 are PRESENT (S107, S120, S121, S125, S129, S073, S081, S094),
none is ABSENT, and S070 and S104 are UNDECIDED. The list stays at 164.
