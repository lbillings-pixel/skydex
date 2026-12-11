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
