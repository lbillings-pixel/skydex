# DRAFT: discussion post for huggingface.co/datasets/rpinho1/roman-1083-ecl-moving-objects

Post it from the user's own Hugging Face account, as a new discussion on the dataset. The dataset's discussions were
open and empty on 2026-12-12.

**Title:** Two objects appear split across two entries each (-076/-095, -094/-071)

**Body:**

Thanks for this release. We cross-checked our own tracks from the same stare against it, and credited it
(skydex.org/roman-ecliptic-stare-asteroids, skydex.org/roman-ecliptic-stare-rotation). 141 of our 187 tracks match
your entries. Two pairs of entries look like one object each, split in time (from `epoch_detections.parquet`, revision
07a344509baf):

- **ROMAN-1083E-076** (MJD 61313.686–61313.930) and **-095** (61313.998–61314.256) share no exposure. One straight-line
  fit to both leaves residuals of 0.34″ median (0.66″ max).
- **ROMAN-1083E-094** (61313.683–61313.926) and **-071** (F158, 61314.09–61314.25) fit one straight track with 0.16″ median
  (0.47″ max) residuals once -071's single F146 point (`r0108301001001001001_0003_wfi06_f146`, MJD 61313.6898) is left
  out. That point is 6.8″ off the joint track, and it is what stretches -071's arc to 13.5 h.

Your fast movers -097 and -098 are not in our catalogue (our linker missed them). A pixel stack along your tracks,
using only exposures your list does not include, confirms -097 (S/N 7.6, with no control track above 2.3). For -098 the
result is inconclusive: S/N 6.1 in the exposures you don't list, but only 2.6 in the 15 you do, and one control track
200 px away reaches 12.1, so our rule doesn't count it. That is not a refutation. Both are credited to you in our entry.
Script: https://github.com/macrogrants/skydex/blob/main/findings/code/roman-ecliptic-stare-asteroids/hf_fast_pixcheck.py

Please correct us if we have misread the columns.
