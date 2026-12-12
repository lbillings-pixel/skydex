# Moving objects in Roman commissioning Dataset K (ecliptic stare, PID 1083)

Two goals in one undithered 13.85 h stare at RA 303.12°, Dec −19.93° (ecliptic latitude 0.03°):

1. **Shift-and-stack** detection of faint trans-Neptunian objects (and Neptune Trojans: the field sits on
   Neptune's L5 point), with F106/F146/F158 colours.
2. **Rotation light curves** of small main-belt asteroids from their trails, including sub-exposure
   measurements from the L1 ramps.

> **Commissioning data, prompt products only.**
> - Taken **before final focus** and before payload alignment. Point sources have a sharp core
>   (FWHM ≈ 0.15″) but broad wings: only 64–73% of the light falls within 2 px (0.22″). The
>   catalogue's `fwhm` column (0.44–0.48″) is a size inflated by those wings.
> - A **0.1 Hz attitude oscillation** is present in all three FACE files: 5–13 mas amplitude, with
>   11–22 mas per-exposure jitter in the headers.
> - Ice film on the detectors.
> - Nonstandard configuration: one pointing, no dithers, three filters in sequence.
> - romancal 1.2.0 / CRDS roman_0104.pmap.
> - Ramp fitting moves much of a moving source's signal into `dumo` (over-aggressive jump detection).
>
> Sources and the full list: `docs/02_data_map.md` §1.

**Earlier work in this project:** the catalogue-level asteroid search of these same data is live as
`findings/roman-ecliptic-stare-asteroids.md`. Its relation to this analysis, and what has already been
seen, is in `docs/01_relation_to_prior_work.md`.

## Status

| date (UTC) | phase | status |
|---|---|---|
| 2026-12-11 | A: orientation | done: STScI pages re-read for Dataset K; literature on faint TNOs, Neptune Trojans and small-asteroid spins gathered (`docs/03_phaseB_feasibility.md` §7); shared helpers in `analyses/_common/romankit` |
| 2026-12-11 | B: geometry, known objects, feasibility | **done**. Field sits on Neptune's L5 point (0.25° from the field centre in Neptune's orbital plane; 0.04° in longitude); Pluto 4.7° away. TNOs move 0.78–1.03″/h WSW (below the old search's 1″/h floor). Stacked 7σ depth ≈ AB 28.25–28.65 (R 28.3–29.0; single-exposure noise measured on pixels) → ~55–130 TNOs expected; Neptune Trojans 0.01–9 depending on the faint slope (identification ambiguous on a 1-day arc); ~80 asteroids with measured per-exposure capsule S/N ≥ 10 (≈0.3–5 km, sizes corrected 2026-12-11). Verdict: run the TNO search (primary) and L2 light curves; pilot L1 only. See `docs/03_phaseB_feasibility.md` |
| 2026-12-11 | re-plan after prior-work check | Others have already searched for TNOs on these data (Barbaste, skydex `roman-1083-tnos-mpc-2026-12-10`; rpinho1 on Hugging Face): see `docs/01_relation_to_prior_work.md`. New order: (1) asteroid rotation, (2) the deep TNO / L5 work. Phase B asteroid sizes corrected (Δ interpolation bug: sizes were ~2× too small) |
| 2026-12-11 | C1: rotation pre-registration | **committed before any light curve exists**: `docs/04_prereg_rotation.md`; frozen sample geometry `outputs/rotation_prereg/` |
| 2026-12-11 | D (rotation): R1, R2 | done on the development set; candidate freeze bbe60d4 |
| 2026-12-11 | D (rotation): R3 | code frozen at bbe60d4; full run on the 187 objects started |
| 2026-12-12 | history rewrite | The branch history was rewritten to drop an unrelated folder. Commit ids quoted in these docs were remapped to the new ids; code, results and commit dates are unchanged. The live entry's `repo:` link is re-pinned to match |
| — | C2: TNO / L5 pre-registration | not started; must be committed before any stack or difference image of a candidate is examined |
| — | D: TNO / L5 analysis | not started |
| — | E: results | not started |

Nothing has been sent to the Minor Planet Center or posted publicly. Candidates and any MPC submission
wait for the user's go-ahead.

## Layout

| path | what |
|---|---|
| `docs/01_relation_to_prior_work.md` | the published entry, what is new, what was reused (shared Roman helpers) |
| `docs/02_data_map.md` | verified dataset facts, file locations and volumes, staged plan |
| `docs/03_phaseB_feasibility.md` | geometry, Neptune L5 / Pluto check, known objects, depth, yields, verdict |
| `tools/` | every script that produced a number (run order below) |
| `outputs/phaseB/` | their outputs |
| `data/inputs.sha256` | checksums of external inputs |
| `ENVIRONMENT.md`, `pyproject.toml`, `uv.lock` | environment and calibration context |

## Reproduce Phase B

```sh
uv sync
uv run --no-sync python -I tools/mast_products.py <inv>              # MAST rows + products, S3 listing
uv run --no-sync python -I tools/volumes.py <inv> > outputs/phaseB/volumes.txt
uv run --no-sync python -I tools/geometry.py <inv>/mast_exposures.ecsv outputs/phaseB
uv run --no-sync python -I tools/known_objects.py outputs/phaseB <cache>   # SB Ident, SBDB, Horizons
uv run --no-sync python -I tools/depth.py outputs/phaseB 6
uv run --no-sync python -I tools/jitter.py <face_dir> outputs/phaseB
git show origin/main:findings/code/roman-ecliptic-stare-asteroids/catalog.csv > <published_catalog.csv>
uv run --no-sync python -I tools/noise_check.py <tmpdir> outputs/phaseB 9    # downloads 6 L2 files, deletes them
uv run --no-sync python -I tools/yields.py outputs/phaseB <published_catalog.csv> [<p2_epochs.csv>]
```

## Reproduce the rotation sample freeze (pre-registration C1)

```sh
# <k>: the old pipeline's work directory (real_objects.parquet, real_object_members.parquet, k_exposures.csv;
#      checksums in data/inputs.sha256)
uv run --no-sync python -I tools/rot_sample.py <k> <published_catalog.csv> outputs/phaseB outputs/rotation_prereg
uv run --no-sync python -I tools/rot_controls.py <published_catalog.csv> outputs/rotation_prereg <cache>   # JPL SBDB
```

## Main references

- STScI Roman documentation: "High-Cadence Time Series Datasets", "Commissioning data considerations",
  the commissioning datasets overview, the WFI imaging MultiAccum tables (roman-docs.stsci.edu, read
  2026-12-11).
- The literature list is in `docs/03_phaseB_feasibility.md` §7.
