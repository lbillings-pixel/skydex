# Vega wide companions, Roman program 1085: scripts and outputs

Run with Python 3.12 (numpy, pandas, scipy, astropy, asdf, gwcs, lz4, pyarrow, matplotlib). Scripts that read the
bucket import `romankit.s3`, a small HTTPS range-read helper. It is in `analyses/_common/romankit/` of the fork
https://github.com/lbillings-pixel/skydex at commit 3f6e27c.

## Order
1. **Inputs.**
   - `fetch_cats.py`: L4 catalogues of program 1085.
   - `footprints.py`: exposure footprints and Vega's position at epoch 2026.93.
   - `groups.py`: links detections into sources per filter.
2. **Phase B, feasibility and rule design.** `pilot_recovery.py`, `depth.py`, `reach.py`, `model_colours.py`,
   `colour_rule.py` (→ `colour_rule.csv`), `masslim.py`, `spikes.py`, `spike_pa_pixels.py`, `coverage.py`,
   `wise_blind.py`.
3. **Development on the 10-15′ control annulus, then the freeze.** `dev_checks.py`, `control_check.py`, `areas.py`,
   `rates.py`, `v0_checks.py`, `s5_mc.py`.
4. **Search.**
   - `run_selection.py` → `select_*.txt`, `survivors_*.csv`. It refuses to run if any frozen file's hash differs.
   - `excess.py` → `excess.csv`.
   - `unwise_forced.py`: V0 → `unwise_survivors_primary.csv`.
5. **Vetting.**
   - `cutouts.py` and `vet_shape.py` → `vetting_verdicts.md`, `vetted_positions.csv`.
   - SIMBAD and VizieR checks → `v3_*.txt`.
   - `irac_geom.py` and `irac_check.py` → `irac_check.txt`, `irac_V0*_epochs.csv`.
   - `forced_ap.py` → `forced_ap.*`.
6. **Limits.** `completeness.py` → `completeness.csv`; `gaia_completeness.py` → `gaia_completeness_total.csv`.
   `relist_1085.txt` is the re-listing of the program on 2026-12-12.

7. **Check (added 2026-12-14).** `python -I -X utf8 verify.py <this folder> <entry .md>` uses the standard library only.
   It recomputes the page's numbers from the files here and exits non-zero on any mismatch. Its inputs added with
   it: `areas.csv`, `s2_fail.csv`, `limits.csv`, `masslim.csv`, `masslim.txt`, `model_colours.csv`, `reach.csv`
   (outputs of `areas.py`, `completeness.py`, `masslim.py`, `model_colours.py`, `reach.py`), `footprints.csv`
   (`footprints.py`) and `catwise_within_10arcmin.csv` (the CatWISE2020 rows within 10′ of Vega). The model grids
   themselves are no longer kept, so the 0.70 Gyr model-colour mass at F146 22.0 and the bright bound in mass are
   not recomputed.

`prereg.md` gives the rules, each amendment, and when it was written relative to the data it touches. Bulky inputs were
deleted after use; all are public.
