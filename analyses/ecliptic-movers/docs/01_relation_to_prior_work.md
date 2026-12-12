# How this analysis relates to earlier work

## In skydex

Dataset K has been searched before, in this project, by the same user (with Claude), and the result
is **live**: [`findings/roman-ecliptic-stare-asteroids.md`](https://skydex.org/roman-ecliptic-stare-asteroids)
(macrogrants/skydex #84, corrections #117 and #119; code and tables in
`findings/code/roman-ecliptic-stare-asteroids/`).

That search was catalogue-level:

- **Input:** the STScI L4 source catalogues of all 2,160 detector-exposures.
- **Removing stationary sources:** a source is stationary if it has a counterpart within 0.25″ in more
  than one of up to 24 comparison exposures taken ≥ 0.4 h away.
- **Linking:** leftover detections were linked into straight tracklets per filter block at
  **1–60″/h**, then joined across blocks.
- **Pixel confirmation:** each track was confirmed on `data + dumo` difference images.
- **Result:** 188 tracks (187 pixel-confirmed). 54 are known asteroids; 133 had no catalogue match,
  at 22.3–26.4 AB and 1.3–23.0″/h. "0 tracks moving west." A 13-object MPC report is drafted, not
  submitted.

What this analysis adds, and why the old result does not already answer it:

1. **Distant objects move slower than the old search's floor.** Seen from Roman on 2026-09-30, bodies at
   30–50 au on the line of sight move **0.78–1.03″/h toward PA ≈ 257°** (west-south-west); 100 au moves
   0.43″/h (`outputs/phaseB/rates.csv`).
   - Most classical and scattered TNOs are below the old 1″/h linking floor. So "0 tracks moving west"
     is **not** a TNO null result.
   - Only the fast tail (Neptune Trojans at 1.04–1.29″/h; plutinos near perihelion) was inside the old
     search, and that tail's efficiency was never measured there.
   - The stationary-source rule did not remove 30–50 au movers: they move ≥ 0.31″ in the 0.4 h minimum
     separation, beyond the 0.25″ match radius. Bodies slower than 0.63″/h (beyond ~65 au) would have
     been removed as stationary. For 30–50 au, the linking range was the limit.
2. **Depth.** Single-exposure catalogues stop near 26–26.8 AB. Shift-and-stack of up to 120 exposures
   reaches ~2.5 mag deeper (Phase B).
3. **Neptune L5.** The field's line of sight crosses Neptune's orbit 0.04° in heliocentric longitude (0.25° in
   all, counting latitude in Neptune's orbital plane) from
   the L5 point (Phase B §2). The Trojan question was not part of the old entry.
4. **Rotation.** The old entry measured mean magnitudes only.

**Disclosure (for the pre-registration).** The 188 old tracks, their catalogue detections, three cutout
images of K0087, and the pixel-confirmation statistics have been seen and are public. No shift-and-stack
image and no difference image of a slow (< 1″/h) mover has been made or looked at. Phase B's noise check
(`tools/noise_check.py`) differenced two exposures per filter on WFI09, but only to measure flux
scatter at random empty positions and to stack bright stars. It saved no image, and none was viewed.
The asteroid S/N tiers use the old pipeline's per-epoch statistics (`z2`), not light curves. Any change to the
classification of a published track (for example, a published "asteroid" that turns out to be
distant) changes a live entry and needs the user's explicit go-ahead first.

## Work by others on the same data (found 2026-12-11, after Phase B was first committed)

Phase B first compared only against the entry above. A check of skydex (all findings on `main`, all pull
requests, issues) and of the sources those entries cite found substantial prior work on the TNO goal:

- **Paul Barbaste (H Company), skydex entry `roman-1083-tnos-mpc-2026-12-10`** (macrogrants/skydex #89),
  with the follow-up `second-batch` (#302, merged 2026-12-11).
  - A shift-and-stack search of the L2 images over a grid of TNO-like velocities, with an
    inverted-velocity null grid. The threshold is S/N ≥ 12 (37 real against 2 null detections).
  - 450 injected sources: 98% recovered at AB 26–26.5 and 83% at 26.5–27.
  - Seven TNO candidates sent to the MPC (station 289) on 2026-12-10, AB about 24.5–27.0. Six have arcs
    of 9.5–13.3 h and a parallax ranging that rejects the ~8 au Centaur solution.
  - Further peaks are reported but not submitted, so this work is active.
- **rpinho1, Hugging Face dataset `rpinho1/roman-1083-ecl-moving-objects`** (CC-BY-4.0, outside skydex).
  - 176 moving objects from detection linking: 48 known controls and 128 uncatalogued, of which 30 are
    TNO candidates to about AB 26.
  - Its dataset card notes the 8 au / 35–45 au rate degeneracy at this elongation.
  - No efficiency tests, luminosity function, Neptune Trojan discussion or rotation periods.
- **Consequences for this analysis:**
  - KBO *discovery* brighter than AB ≈ 27 is done. A search here adds only fainter objects, and must
    cross-match against and credit both lists.
  - The ~37 existing TNO candidates outnumber the Phase B model's 12–22 brighter than R ≈ 26.5, so the
    TNO yield model needs recalibrating. These candidates are also ready-made validation objects.
  - Nobody has measured asteroid rotation, the Neptune L5 / Trojan question, an efficiency-corrected
    faint slope, or L1 ramps on these data. With the user, the order was changed on 2026-12-11:
    asteroid rotation first (`docs/04_prereg_rotation.md`), then the
    deep TNO work.
- **What has been seen:**
  - The text and tables of both skydex entries, including the candidate rates in the entry's plot data.
  - The Hugging Face dataset *card* only.
  - Their images and the dataset's per-detection tables have not been opened.
  - The dataset's per-detection photometry of main-belt objects will not be opened before the
    rotation pipeline is frozen.

### Update 2026-12-12: cross-match after the rotation results (R6)

The Hugging Face tables (revision 07a344509baf) were opened only after R6. The plan and tests were fixed in
`docs/04_prereg_rotation.md` §11 before any of its light curves were looked at. Results are in
`docs/05_results_rotation.md` §8 and `outputs/rotation_results/crossmatch_*`.
- **rpinho1 (Hugging Face):** 141 of our 187 pixel-confirmed tracks match one of its objects (median separation
  ≤ 1″ over ≥ 5 detections; 50 known, 91 without a known orbit). Two more of its entries duplicate our tracks: K0053 is
  split into ROMAN-1083E-076 and -095, and K0116 is split into -094 (first 5.9 h) and -071 (last 4 h, plus one early point 6.8″ off the track). Checked
  2026-12-12: neither pair shares an exposure, and each pair fits one straight track (residuals 0.34″ and 0.16″ median). Its other 33
  objects are the 30 TNO candidates, one Centaur/SDO candidate (0.63″/h), and two fast movers at 22–23″/h
  (ROMAN-1083E-097, -098). Those two are in no tier of the live entry's catalogue; the live entry is not changed here.
  46 of our tracks are not in the release.
- **Other skydex entries on Program 1083** (origin/main, 2026-12-12; credited here, none overlaps our 187 tracks):
  - Paul Barbaste (@Paulhb7), `roman-1083-tnos-mpc-2026-12-10`: 4 TNO candidates at 0.82–0.94″/h, sent to the MPC.
  - Alhwyn Geonzon (@Alhwyn), `roman-1083-12-unlisted-movers`: 12 faint asteroid candidates (AB 24.7–25.6). Their own
    check against our live entry found its closest track ≥ 85″ away. Also `roman-1083-deep-stack-tno-candidates`: 20 slow
    movers at 0.74–1.03″/h.
  - Belzedar94, `roman-1083-13-ultrafaint-tnos`, and Varun, `roman-1083-22-faint-kbo-candidates-pixel-stack`:
    shift-and-stack TNO candidates (AB ≈ 27–28).
  - Henry Paradiz (@hparadiz), `roman-1083-orion-capricornus-tracklets`: four Capricornus tracklets in this field. Three
    are slow; the fast one, J201213.3−194129 (6.0″/h), is 84″ from our nearest track.
  - Aurel Prosz (@Paureel), `roman-e122-f146-precovery`: six earlier F146 detections of HF's ROMAN-1083E-122, a TNO
    candidate at 0.82″/h (added 2026-12-12; it was missed in the first pass over the entries).
  - All the TNO candidates move more slowly than our slowest track (1.28″/h), so they do not overlap the rotation
    sample. They matter for the deep TNO stage.

## Reused from earlier work

- **Shared helpers** (`analyses/_common/romankit/`):
  - S3 listing, range reads and remote parquet columns
  - MAST `MastMissions` queries and product lists
  - FACE attitude reader with the 0.05–0.5 Hz jitter summary
  - Horizons and SB Identification with Roman as the observer
- **Environment:** the same pinned stack (romancal 1.2.0 Linux-only; not yet installed).
- **Conventions:** one folder per analysis, a phase-by-phase README status table, an `outputs/phaseB/`
  file for every quoted number, a pre-registration committed before any candidate is examined, and
  local commits whose pushes wait for the user's go-ahead.

**Known-object matching** follows the old entry's method: JPL SB Identification fed with Roman's
heliocentric state from Horizons (-211), rather than a geocentric query shifted afterwards. It is
rewritten here to classify objects with the SBDB API and to add a wide slow-mover search.
