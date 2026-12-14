# roman-ecliptic-stare-rotation: how to rebuild

Run each step from a checkout with `romankit` (S3 access to the public Roman bucket) installed. The paths below are
relative, and `<k>` is the track list from `findings/code/roman-ecliptic-stare-asteroids/`.

1. `rot_sample.py`: the sample and per-exposure geometry from the track fits alone. `rot_controls.py`: SBDB
   positive controls (none available).
2. `rot_cutouts.py <k> <prereg dir> <boxes> <tmp> all`: streams every L2 `_cal` image (463 GB, deleted as it goes) and
   cuts difference-image boxes for each object and its 40 parallel null tracks.
3. `rot_phot.py`: refits the tracks and runs forced trailed-PSF photometry (objects and null trails).
4. `rot_select.py`: the §2 selection (105 objects).
5. `rot_period.py --empirical-fap`: the period search, the six vetoes and the U labels (headline scheme B).
6. `rot_inject_params.py`, then `rot_phot.py --inject-var`, `rot_period.py --params`, `rot_eps.py`: completeness from
   1,050 injected variable trails.
7. `rot_horizons.py`, `rot_results.py`: geometry, H, sizes, fast fraction (`rotation_objects.csv`, `fast_fraction.csv`).
8. `rot_crossmatch.py`: the Hugging Face release and the other Skydex 1083 entries.
9. `rot_k0123_export.py`: the 805180 light curve (`k0123_lightcurve.csv`) and the plot on the page.
10. Correction of 2026-12-14: `rot_badepoch.py sweep` lists displaced epochs (`bad_epochs.csv`), `apply` marks them
    unusable in a copy of the photometry, steps 5 and 7 are rerun on it, and `splice` keeps every other object's
    published row.
11. `verify.py <this folder> <entry .md>`: standard library only; recomputes the 805180 period, amplitude and tests
    from `k0123_lightcurve.csv` and checks the page's table against `catalog.csv`.

Each script's docstring gives its arguments. `prereg_rotation.md` holds the registered rules and a dated log of every
deviation.
