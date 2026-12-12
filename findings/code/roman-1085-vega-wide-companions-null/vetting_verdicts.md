# V2 pixel vetting verdicts (amendment 1 A9)

Objects were shown as anonymous ids in shuffled order, with no position, separation or zone on the panels. `_key.csv`
was not read before every verdict below was written.

**Limit to the blinding:** the Phase D printouts (`unwise_survivors_*.txt`) already listed the magnitudes and
separations of these five objects, so the vetter knew which magnitudes and separations were in the set.

Each verdict is written before the next object is viewed. Fixed rejection list:
- persistence;
- optical ghost;
- bleed or saturation feature;
- within 10″ of a G < 14 star;
- unseparated blend;
- extended in the stack.

| id | verdict | notes |
|---|---|---|
| V01 | pass (no rejection reason) | Compact point source at the centre in all 36 F146 exposures, which put it on different detector pixels (x 2125–2354, y 3783–3892), so it is not persistence or a ghost. The previous-exposure panels show nothing bright on those pixels. Faint counterpart in the F087 median; nothing in F062. Point-like in the F146 median; no neighbour, bleed or spike. |
| V02 | pass (no rejection reason) | Point source at the centre in F146 exposures 1–13 and in the median. In panels 14–15 the cutout is clipped at the detector edge, which misplaces the centre mark: a plotting artefact of `cutouts.py`, not an absence. Clearly detected in F087 (several singles and the median); nothing in the F062 median. Diagonal scattered-light bands in panels 6, 9 and 12 do not coincide with the object, which is present without them. The previous-exposure panels show nothing on those pixels. |
| V03 | pass (no rejection reason) | Point source at the centre in all 23 F146 exposures (different detector pixels) and in the median. Faint in the F087 median; nothing in F062. Previous-exposure panel 6 has a faint dot near those pixels, but it could affect only one of 23 exposures, so it is not persistence. Panel 11 has many masked pixels but the source is present. Point-like; no bleed or neighbour. |
| V04 | **reject: extended in the stack** | Source at the centre in all F146 exposures, but visibly broader and more diffuse than the compact neighbour about 0.8″ to its east. Confirmed with `tools/vet_shape.py`, which compares catalogue shape against detections within ±0.5 mag in the same files that are not flagged extended: FWHM 1.26× the local point-source value (16–84%: 1.09–1.41), sharpness 0.77 against 0.89, psf_gof 4.3 against 2.2, and 24% of members flagged extended. Most likely a compact galaxy. Faint in F087; nothing in F062. A scattered-light arc crosses the lower part of several panels without reaching the object. |

Note added after V04: `vet_shape.py` was also run on V01–V03 once their verdicts had been written. All three measure as
point sources: FWHM / local reference 0.97 and 0.99 (NaN for V02, where the catalogue fwhm is empty), sharpness within
0.03 of the reference, psf_gof no worse than the reference, 0–7% of members flagged extended. Their verdicts are
unchanged.
| V05 | pass (no rejection reason) | Compact point source at the centre in all 17 F146 exposures and the median. Faint counterpart in some F087 singles and the F087 median; nothing in F062. A brighter, bluer star about 2″ to the SE is clearly separated, so not an unseparated blend. Panels 5 and 9 are clipped at the detector edge. The previous-exposure panels show nothing on those pixels. |
(shape check for V05 run after its verdict was written)
