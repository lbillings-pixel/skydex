# Blind image check: sample, panels and rule (written before any image was downloaded)

**Sample** (`cutouts.py`, seed 1400): from the accepted objects of the search set, all with a best distance beyond 60 au, all with detections in only
3 epochs, the one that fails leave-one-epoch-out, and random others up to 36 in total. Full calibrated images are 214 MB each, so not every object is viewed.
**Decoys**, from the same images: 12 blank places (no catalogued source within 0.8 arcsec in the first image) and 12 stationary faint point sources of similar brightness.
**Case**: four cut-outs of 4 x 4 arcsec, same grey scale rule. Panels 1 and 2: two exposures of one epoch within an hour (any detector), each centred on the object's catalogued place in that exposure.
Panel 3: an exposure of another epoch, centred on the object's place there. Panel 4: the sky place of panel 1 seen in the exposure of panel 3. Blank and
stationary cases are built in the same way (centre fixed on the sky). Cases are shuffled and numbered; the key is kept in a file the reviewer is not told about.

**Rule for the reviewer** (a fresh agent that sees only the numbered pictures and this rule). For each panel: is a source at the centre (within 0.2 arcsec)
yes / no / unclear, and is it a point, extended, or an artefact (spike, streak, single hot pixel, detector edge)? Then the case:
- MOVING: source at the centre of at least 2 of panels 1-3, including panel 3, no source at the centre of panel 4, none judged an artefact or extended.
- STATIONARY: source at the centre in panel 4 as well.
- EMPTY: at most one of panels 1-3 has a source at the centre, and panel 4 none.
- UNCLEAR: anything else, or an artefact at the centre.
**Pass**: at least 90 per cent of the real cases are MOVING, and no decoy is. A real case judged STATIONARY, or an artefact, is looked at again by a second fresh reviewer at larger size
and leaves the headline if confirmed. EMPTY or UNCLEAR real cases fainter than S/N 7 in the panels are reported, not removed.

## Round 1 is void (25 December, after its verdicts, before round 2 was built)
All 36 real cases were judged MOVING and no decoy was, but the reviewer pointed out that in every decoy panels 3 and 4 were the same picture: a fixed sky place in the
same image. That gives the decoys away, so round 1 does not count as a pass.

**Round 2** (`cutouts2.py`, a new fresh reviewer, same rule, same 36 real cases, new numbering). Decoys now follow the path of a real object: the steps between
panels 1, 2, 3 and 4 are those of a real case, laid over a blank place (12) or a stationary point source of similar brightness (12). So panel 3 and panel 4 are different places
in one image for every case, and in the stationary cases the source is at the centre of panel 1 and panel 4 only. Expected verdicts: blank EMPTY, stationary STATIONARY.
Pass mark unchanged. The reviewer is not told of round 1. The decoys come from 6 of the image sets.

## Round 2, result: pass
36 of 36 real cases MOVING; no decoy MOVING (stationary: 12 STATIONARY; blank: 10 EMPTY, 2 UNCLEAR). One stationary decoy was drawn twice (cases 23 and 40),
so there are 23 independent decoys. The reviewer's least certain verdict on a real case is 12 (a faint blob about 3 pixels from the centre of panel 4). The reviewer noted that
stationary cases share a pattern (nothing in panel 3, panel 2 displaced): that is what a fixed source looks like along a moving path, and is what the rule tests.
The check covers 36 of the 171 accepted objects of the search set.
