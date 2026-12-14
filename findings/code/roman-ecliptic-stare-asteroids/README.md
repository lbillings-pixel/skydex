# Roman ecliptic stare: moving-object search (program 1083, STScI dataset K)

Everything here was run on the public Roman commissioning products for the three visits
`r0108301001001001001` (F146 x 24), `r0108301002001001001` (F106 x 48) and
`r0108301003001001001` (F158 x 48): one fixed pointing, no dithers, 294 s exposures,
2026-09-30 16:20 to 2026-10-01 06:06 UTC.

## Files

| File | What it is |
|---|---|
| `catalog.csv` | One row per track (188). `status`: unmatched / known / known, orbit offset / possibly known. `tier`: pixel-confirmed or rejected. `pix_Z`, `pix_epochs`: stacked difference-image statistic and number of epochs. Positions are the first and last detection. `rate_arcsec_h`, `pa_deg` (east of north), `fit_rms_arcsec` from the track fit. `mag_*`: AB magnitudes from difference images (median over epochs; blank below 3 sigma or with fewer than 2 epochs). `V_est`: predicted-V scale tied to the matched known asteroids. |
| `detections_unmatched.csv`, `detections_known.csv` | Every catalogue detection linked into a pixel-confirmed track: mid-exposure MJD (UTC), RA, Dec (degrees, Roman L4 catalogue centroids), filter, detector. |
| `summary.json` | Every number quoted in the entry, written by `k_final2.py`. |
| `*.py` | The pipeline, in the order below. |
| `only_here.csv`, `xlists_match.csv`, `shuffle_runs.csv`, `crossmatch_hf.csv`, `prediction_test_42.csv` | Added 2026-12-12 and 2026-12-14: comparison with other lists and the wider shuffled-time control (see the end of this file). |
| `verify.py` | Added 2026-12-14: `python verify.py <this folder> <entry .md>` checks the page against these files. Standard library only. |

## Environment

Python 3.12 with `numpy pandas pyarrow asdf lz4 pillow pyyaml` (run here as
`uv run --no-project --with ... python -I <script>`). Work in an empty directory; the scripts use the
relative folders `inv/`, `kcat/` (catalogues, 7.8 GB), `kcal/` (images, about 82 GB) and `k/` (outputs).

## Stages

```
python inventory.py inv                       # list the public bucket (anonymous HTTPS)
python exposures.py inv inv/exposures.tsv     # read each exposure's header
python fetch_kcat.py inv kcat                 # 2,160 L4 catalogues
python k_orphans.py inv/exposures.tsv kcat k/orphans.parquet     # 17,572,733 sources -> 417,330 non-stationary
python k_link.py k/orphans.parquet k/real                        # tracklets per filter block
python k_link.py k/orphans.parquet k/shuf1 --shuffle 1           # control: exposure times shuffled (also seeds 2, 3)
python k_join.py k/real                                          # acceptance rule + join across blocks -> 188 tracks
python k_join.py k/shuf1                                         # same rule on each control -> 0, 1, 1 tracks
python k_known.py 0.04 6.9 13.8               # JPL SB Identification from Roman's position (Horizons -211)
python k_match.py                             # match tracks to JPL; known_predicted.csv
python k_skybot.py                            # IMCCE SkyBoT, geocentric, shifted by the Earth-Roman parallax
python fetch_cal.py <iexp:det> ...            # L2 images; the 409 used are listed below
python k_phot2.py k/p2                        # difference-image photometry + empty-sky controls
python k_conf.py k/p2                         # pixel-confirmation rule, per-filter fluxes
python k_final2.py k/p2 k/out2                # catalog.csv, detections, summary.json
python k_vmatch.py                            # velocity-led check for known objects with offset orbits
python k_cutout.py K0087 7 56 k/cut_K0087 3 12 20
python k_entry.py <skydex repo root>
```

`iexp` is the exposure index 0-119 in time order (0-23 F146, 24-71 F106, 72-119 F158); `k_orphans.py`
writes the table `k/k_exposures.csv` that maps it to visit and exposure number.

## Rules, and when they were fixed

- **Track acceptance** (set from the shuffled-time control before any candidate was viewed): fit rms
  <= 0.20 arcsec and (rate >= 3 arcsec/h: >= 8 detections filling >= 50% of the arc; slower: >= 10 and
  >= 70%). Rates searched: 1-60 arcsec/h.
- **Joining blocks**: position mismatch at the midpoint time below 1.0 arcsec and rate difference below
  1.5 arcsec/h between accepted tracklets (0.5 arcsec and 1.0 arcsec/h when one side is a weaker tracklet).
- **Known**: within 5 arcsec and 1 arcsec/h of a JPL or SkyBoT prediction. **Known, orbit offset**: within
  60 arcsec and 0.3 arcsec/h. **Possibly known**: within 60 arcsec and 1 arcsec/h.
- **Pixel confirmation**: per epoch, z = r = 2 px capsule flux on (exposure - reference exposure) divided by
  the empty-sky scatter, median over reference exposures; Z = sum(z)/sqrt(n) after dropping epochs further
  than max(6, |median|) from the median when n >= 3; confirmed if n >= 2, Z >= 5 and at least two epochs
  have z >= 2. History of the clip: written one-sided (drop epochs more than 6 above the median); made
  two-sided after the first run showed cosmic rays in reference exposures producing large negative
  outliers; then widened from 6 to max(6, |median|) because a fixed 6 threw away every epoch of bright
  objects. The empty-sky control tracks and the refused-tracklet control use the final rule.
- **Images for photometry** (409 in all, chosen in four steps):
  1. nine exposures (indices 3, 12, 20, 29, 48, 67, 77, 96, 115) on all 18 detectors, plus nine images
     from the earlier sample check;
  2. extra exposures chosen from each short or faint track's own detections so that every track has at
     least three epochs;
  3. after the first run, up to six more exposures (again from their own detections) for 13 tracks that
     were marginal, unmeasured or had few epochs: K0001, K0023, K0034, K0055, K0115, K0132, K0147, K0164,
     K0174, K0176, K0178, K0181, K0182;
  4. for the 50 unmatched objects that had fewer than two measured exposures without a catalogue
     detection, up to three such exposures each (110 images), for the prediction test.
  Steps 2 and 3 use exposures where the catalogue detected the object, so they show "transient at the
  predicted place, absent in the reference", not an independent prediction. The prediction test in the
  entry uses only exposures where the catalogue did not detect the object.
- **Refused-tracklet control**: `python k_phot2.py k/rej all rej:300` then `python k_conf.py k/rej rej`
  runs the same photometry and rule on 300 random tracklets (>= 8 detections) that are not part of any
  accepted track.

## Known limits

- Catalogue fluxes of moving sources are too low (flux moved to `dumo` by the ramp fit); all
  magnitudes here are from `data + dumo` difference images, medians over epochs because `dumo` also
  holds cosmic rays.
- Motion faster than about 30 arcsec/h is mostly missed; slower than about 1 arcsec/h is removed with
  the stationary sources.
- Commissioning data taken before final focus; L4 catalogue parameters not tuned for flight data.

## Checks added 2026-12-10

Run from the same working folder as the stages above, after `k_final2.py` (they read `k/out2/`).

```
# MPC Isolated Tracklet File: https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz (130 MB, not redistributed here)
python itf_field.py itf.txt.gz k/itf_field.csv   # observations within about 4 deg of the field, 2026-09-15..10-15; counts code-289 lines
python itf_match.py                              # every track vs every tracklet over Roman-observatory distance 0.2-8 au -> k/itf_match.csv
python itf_k0087.py > k/itf_k0087.txt            # K0087 vs P22qzt7 with the F52 site position, plus chance rates
# MPChecker (https://minorplanetcenter.net/cgi-bin/mpcheck.cgi): 2026-09-30.97 UT, centre 20 13 22 -19 55 48, radius 50',
# observatory 289, saved as HTML. For code 289 MPChecker returns geocentric positions (checked identical to code 500).
python k_mpcheck3.py mpcheck_wide.html           # objects not in k/jpl_roman.csv (written by k_match.py) projected into Roman's view
```

- `itf_field.csv`: the four tracklets found, all Pan-STARRS (F52) on 2026-10-01; the ITF held no code-289 lines.
- `itf_k0087.txt`: the K0087 = P22qzt7 match (residuals, distance, rate and direction, chance rates).
- `mpcheck_missing_onfield.csv`: 2021 QS12 (already matched as K0101) and two lost objects, 2018 BM128 and 2014 HM323,
  that could fall on the footprint; their positions mean little with 3- and 4-day arcs, so other lost objects could too.
- The Pan-STARRS site is taken as lon -156.25694, lat 20.70721, height 3060 m (approximate).

## Checks added 2026-12-14

```
python k_link.py k/orphans.parquet shuf/sN --shuffle N ; python k_join.py shuf/sN     # N = 1..11
python k_shufsum.py shuf 11 shuffle_runs.csv <epoch_detections.parquet of Zenodo 25075226>
python k_xlists.py <this folder> <zenodo dir> <skydex findings/code> <out dir>            # only_here.csv, xlists_match.csv
python verify.py <this folder> <entry .md>
```

- `shuffle_runs.csv`: seeds 1-3 are the original control (0, 1, 1 tracks). Seeds 4-11 were run during an audit by an
  independent reviewer. Tracks slower than 1 arcsec/h with fit scatter at most 0.05 arcsec are real slow sources that
  survive the shuffle and are counted apart; all 14 are objects in rpinho1's list.
- `k_xlists.py` needs the files of Zenodo records 25075226, 25105944 and 25090987 and the attachment folders of five
  other Skydex entries; they are not redistributed here. `crossmatch_hf.csv` (2026-12-12) was made from the Hugging Face
  release at revision 07a344509baf with a tool in the rotation entry's repository.
- "In no other list" means: unmatched, pixel-confirmed, no `hf_id` in `crossmatch_hf.csv`, and no object of any list in
  `xlists_match.csv` on the track, either inside the track's own time span or, for list objects with the same motion,
  with the track extrapolated over the whole stare (5 arcsec + 1 arcsec per hour of extrapolation).
- `prediction_test_42.csv` is written by `k_entry.py` from the pipeline's full table (`k_final2.py`): for each of the 42,
  the number of measured exposures without a catalogue detection, the stacked signal there, whether that makes two or
  more (the prediction test), and whether the track is one of the 13 of step 3 above.
- The Meneguzzo record is Zenodo concept 10.5281/zenodo.25025692: version 1 (25025693) was created 2026-12-09 23:02 UTC
  and version 2 (25047554) 2026-12-10 10:53 UTC (Zenodo API, read 2026-12-14). Only version 2's text was compared.

## L2 images used (filter, exposure number within the visit: detectors)

```
f106 exp 0002: 08 13 16
f106 exp 0003: 12 18
f106 exp 0004: 15
f106 exp 0005: 01
f106 exp 0006: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f106 exp 0008: 02
f106 exp 0009: 15
f106 exp 0010: 16
f106 exp 0011: 09
f106 exp 0012: 02 07
f106 exp 0013: 02
f106 exp 0015: 01 04
f106 exp 0016: 15
f106 exp 0018: 04 15
f106 exp 0019: 07
f106 exp 0021: 11
f106 exp 0022: 16
f106 exp 0025: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f106 exp 0026: 08
f106 exp 0028: 12 16
f106 exp 0030: 01 02
f106 exp 0032: 13 14
f106 exp 0033: 11
f106 exp 0035: 01
f106 exp 0038: 05 07
f106 exp 0039: 12 15
f106 exp 0040: 01 09
f106 exp 0044: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f106 exp 0046: 01 12 13
f106 exp 0047: 11 18
f146 exp 0001: 02 03 05 07 08 09 11 13 14 15 16
f146 exp 0002: 02 03 05 08 09 10 11 13 15 16
f146 exp 0003: 01 02 03 04 08 09 14
f146 exp 0004: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f146 exp 0005: 01 09 10 14 16 17
f146 exp 0006: 02 04 06 09 13
f146 exp 0007: 03 07 09 11 13 16
f146 exp 0008: 02 03 09 12
f146 exp 0009: 02 07 08 09 13 14
f146 exp 0010: 05 06 07 09 11 13 14 15 16
f146 exp 0011: 03 08 10 13 16
f146 exp 0012: 03 06
f146 exp 0013: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f146 exp 0014: 02 03 06 07 13 16
f146 exp 0015: 02 03 07 11 12 13
f146 exp 0016: 01 12 13
f146 exp 0017: 02 03 07 13 16
f146 exp 0018: 05 06 11 13
f146 exp 0019: 02 03 07 11 15
f146 exp 0020: 02 03 16
f146 exp 0021: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f146 exp 0022: 03 09 15 16
f146 exp 0023: 03 11
f146 exp 0024: 02 05 06 08 11 16
f158 exp 0001: 15
f158 exp 0002: 08 12 18
f158 exp 0003: 02
f158 exp 0004: 04 17
f158 exp 0005: 01 02 16
f158 exp 0006: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f158 exp 0007: 13 17
f158 exp 0008: 13
f158 exp 0009: 01 13
f158 exp 0010: 13 15
f158 exp 0011: 08 12 13 15 18
f158 exp 0012: 01 13
f158 exp 0013: 13 15 17
f158 exp 0014: 12 13
f158 exp 0017: 13 14 15
f158 exp 0018: 01 14
f158 exp 0019: 02 08 12 17 18
f158 exp 0020: 12
f158 exp 0021: 15 16
f158 exp 0023: 01 08
f158 exp 0024: 10 15
f158 exp 0025: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f158 exp 0026: 10 17
f158 exp 0027: 05 10
f158 exp 0028: 17
f158 exp 0029: 01 10 18
f158 exp 0030: 10 14
f158 exp 0031: 01 10 15
f158 exp 0032: 02 10 12 16
f158 exp 0033: 08 10
f158 exp 0034: 14 18
f158 exp 0036: 17 18
f158 exp 0037: 02 15
f158 exp 0038: 08 18
f158 exp 0039: 04 07 12
f158 exp 0040: 01
f158 exp 0041: 01
f158 exp 0043: 17
f158 exp 0044: 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18
f158 exp 0045: 07 17 18
f158 exp 0046: 05 13 15
f158 exp 0047: 14 16
f158 exp 0048: 01 14 18
```
