# w175 follow-up: decision rule (written 2026-12-10, before any follow-up test was run)

w175: RA 328.99891, Dec -47.91529, cell 327m50x34y73, host m158 = 19.9. Current status: weak candidate.

Tests, in order. Each is scripted; numbers quoted only from script output.

1. Smooth-model subtraction (existing 3-band zoom stamp, no download): median profile in elliptical annuli (galaxy's own
   ellipticity/PA from its inner light), arc and hook masked when building the profile; look at residuals in each band.
   - DOWN (to "probably not a lens"): residual shows a closed or near-closed ring at the arc's radius, or the arc is
     continuous with the galaxy (residual light connects arc to the inner galaxy, e.g. via the hook) like an arm.
   - UP: arc is detached (a gap of residual-free light between arc and galaxy all along the arc) and no ring.
   - NOWHERE: ambiguous at the stamp's S/N.
2. Counter-image where an SIS would put it (no download): from the arc's radius and tangential stretch, the SIS source
   offset beta and the counter-image position (theta_E - beta, opposite side) and flux (|mu-|/mu+ of the arc flux).
   Measure the model-subtracted residual there.
   - DOWN: predicted counter-image would be >= 5 sigma above the measured limit but is not seen.
   - UP: excess >= 3 sigma at the predicted position, with colour like the arc's.
   - NOWHERE: predicted counter-image below ~3x the limit (cannot test).
   Note: an SIE or external shear can move/suppress counter-images, so DOWN here is a strong hint, not proof.
3. Seven-band SED (F062 F087 F106 F129 F158 F184 F213; ~100 MB of new range requests). Regions frozen from the 3-band
   data before cutting: arc (clipped mask), hook (wide minus clipped), outskirts at the arc's radius away from both.
   Compare the arc's SED shape with the hook and outskirts (not the core).
   - DOWN: arc SED matches hook/outskirts within errors (same stellar population -> arm/ring).
   - UP: arc clearly differs (e.g. bluer in F062-F087 or a break at a different wavelength) beyond a stated PSF floor.
   - NOWHERE: featureless/ambiguous.
4. Catalogues (coordinates only): NED retry; VizieR cone search over all catalogues (published lens-candidate lists from
   DES/Legacy Surveys, host photo-z). Confirm survey coverage of this position before reading an empty result as "not known".
   - UP: listed as a lens candidate elsewhere. DOWN: none of the tests here. A host photo-z enables a plausibility check
     (Einstein radius ~1.5-1.8" needs a massive deflector); implausible -> DOWN unless a group/cluster is present.

Outcome: two or more DOWN and no UP -> "probably not a lens" (publish null result, w175 mentioned as examined and
disfavoured). Two or more UP and no DOWN -> "candidate" (draft an entry for the user). Otherwise stays "weak".
Any publication needs the user's explicit go-ahead on the shown draft.

## Log
- Tests 1-2 run (`tools/w175_model.py` -> `o3/w175_tests12.txt`, `o3/w175_resid.png`). Test 1 NOWHERE: gap S/N 1.24 vs
  control 0.34 +- 0.48 (~2 sigma, not a clear connection, not clean detachment); no closed ring, but a faint bin on the far
  side (-150 deg, S/N 2.9/px). Test 2 NOWHERE: predicted counter-image / limit = 1.2 sigma (clipped arc, measured AR 3.0)
  and 3.7 sigma (wide mask, AR 2.9), below the 5-sigma DOWN threshold; 19 sigma only if AR = 4 (not measured).
- Noted BEFORE test 3: the "hook" is the arc continuing round the right side at ~1.6-1.8" (not an arm running inward),
  so arc vs hook cannot separate a lensed arc from a ring segment (both would match). The informative comparison in
  test 3 is arc vs outskirts (galaxy light at the same radius) and arc vs galaxy SED shape; arc vs hook is a consistency check.
- Test 3 run (`tools/w175_sed.py` -> `o3/w175_test3.txt`, `o3/w175_sed.png`; 63 MB of new range requests + 4 catalogues
  ~3 MB). Calibration: catalogue aperNN labels are radii in tenths of an arcsec; stamp/aper08 (0.8") = 1.028-1.035 in six
  bands, 1.067 in F062 -> colours good to ~0.04 mag. PSF/aperture floor 0.22 mag. Arc vs hook: all colours within 1 sigma
  (same object, as expected). Arc vs outskirts: largest differences F087 -0.87 (2.0 sigma), F213 +0.57 (1.6), F062 -0.56
  (1.2): neither a match nor a clear difference -> NOWHERE. (Outside the rule: arc vs galaxy r<1" bluer at 3.6/3.0 sigma
  in F062/F087; the arc's largest step is at F062->F087, the same place as the galaxy's, and it is flat from 1.06 to
  2.13 micron, i.e. no sign of a break redder than the galaxy's. Mild hint of same redshift; not decisive.)
- Test 4 run. NED: HTTP 503 (down all session). Host = DES DR2 J215559.73-475454.9 (0.16"; g 22.27, r 21.27, i 20.75,
  z 20.44, Y 20.39); LS DR8 south photo-z 0.651 +- 0.166 (`o3/w175_test4_viz.txt`). DESI DR1, Galaxy Zoo DESI, LS DR10
  photo-z: no rows within 30" (not covered). VizieR all-catalogue query is NOT reliable (it missed DES DR2 that the
  targeted query found; `o3/w175_test4_vizall.txt`). Eight lens-candidate catalogues queried by ID, all confirmed by
  VizieR title (Diehl+2017 DES, Jacobs+2019 DES x2, Huang+2020 DECaLS, Huang+2021 DESI LS, Rojas+2022 DES, O'Donnell+2022
  DES, Zaborowski+2023 DELVE): none within 10" (Jacobs+2019 has 4 within 1 deg, so the area was searched)
  (`o3/w175_test4_lenscats.txt`). Plausibility (`tools/w175_plaus.py` -> `o3/w175_test4_plaus.txt`): SIS sigma needed
  at z_l 0.651 = 245-300 km/s for theta_E 1.03-1.18" (z_s 2.5-1.5), 300-369 for theta_E = arc radius 1.54-1.80" ->
  a massive galaxy, not implausible; neighbours with |zphot - 0.651| < 0.1: 8 within 30" vs 4.0 expected (mild excess).
  -> NOWHERE (not listed; plausibility not violated).
- OUTCOME (by the rule): 0 DOWN, 0 UP -> w175 stays "weak candidate". Nothing published.
- 2026-12-10, after the outcome (descriptive, added after the rule, not a test):
  - Ridge radius against azimuth (`tools/w175_ridge.py` -> `o3/w175_ridge.txt`): the feature (peak S/N > 3) spans array-frame
    azimuth +40..+120 deg (80 deg, PA ~310 -> ~30 deg through north; `o3/w175_orient.txt`), and its ridge radius falls
    from 1.95" to 1.55" across it: not at one radius about the galaxy. The "roughly 140 deg" in the test-1 entry above
    was the window width, not the feature. Other S/N > 3 runs peak at 0.80-0.85", the inner edge of the range (model residual).
  - Pixel scale: the cell catalogue's WCS gives 0.0549"/px (`tools/o3_orient.py`); the scripts assumed 0.056. Radii are
    ~2% large and stamp fluxes ~3.6% (0.04 mag) bright, which explains test 3's stamp/aper08 ratio of 1.03. Colours,
    S/N values and the test outcomes are unaffected.
  - Known-candidate check over the whole searched area (`tools/o3_knownrecov.py` -> `o3/knownrecov.txt`): one published
    candidate inside a searched cell, Jacobs+2019 table 5 (CNN-selected, not visually graded) at 329.07546 -47.95288.
    Not a target: its galaxy (m158 17.74) passed every shape cut but the F087 centroid was 3.3 px away, beyond the 3 px
    colour match (`o3/knownrecov_why.txt`). That match drops 4.4% of shape-passing sources (`o3/colourloss.txt`).
    Roman stamp (`o3/stamps/jacobs_0000_00.png`, non-blind look): a face-on disk with spiral/ring structure, no clear arc.
  - NED retried: object search still HTTP 503 (an M31 control query fails the same way).
  - Draft-entry cutouts (`tools/lens_assets.py` -> `o3/entry_assets/`): in the model-residual frame a second curved
    residual lies on the SE side at r 0.85-1.35" (the far-side ridge run, S/N 4-6), wrapping the core opposite the arc;
    together they look like a two-armed spiral pattern (judgment, post hoc; not where the SIS counter-image is predicted,
    due south at ~0.5"). Recorded as an observation; the rule's outcome (weak) is not changed by it.
  - NED via TAP (`tools/w175_ned.py` -> `o3/w175_test4_ned.txt`; M31 control 168 objects): 4 objects within 30" of w175,
    all WISE sources without redshift; the host is WISEA J215559.68-475454.9 (0.5"). No lens. Test 4 stays NOWHERE.
  - Pixel scale re-measured as sqrt|det| over six cells in five fields (`o3/orient_fields.txt`): 0.055"/px everywhere
    (the 0.0549 above read one matrix coefficient of a cell rotated 1.3 deg). Cell handedness differs by field
    (142p27, 248p76 not mirrored), which does not affect w175's cutout (its cell is mirrored: N up, E left after the row flip).
  - Round-2 B's vetted for the entry (`o3/r2_vet.txt`): v204 straight (0.008" vs 0.271"); v112 and v395 masks merge with
    the galaxy residual (unmeasurable). Lens-list coverage by field: `tools/o3_lenscov.py` -> `o3/lenscov.txt`.
