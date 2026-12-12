# DRAFT for the Minor Planet Bulletin (not submitted)

Status: a draft for the user to review, put into the MPB Word template (Authors Guide v3.x, mpbulletin.org) and send.
The submission address, deadline and required elements must be taken from the current Authors Guide, which was not
read here (it is distributed as a ZIP). Fill in the author name and affiliation. Claude cannot be an author: credit it in
the acknowledgements, if at all.

---

**A CANDIDATE SUPER-FAST ROTATOR, 805180 (2016 CY371), AND 14 OTHER ROTATION PERIODS FROM A 13.8-HOUR
NANCY GRACE ROMAN SPACE TELESCOPE STARE AT THE ECLIPTIC**

<Author name>
<Affiliation, city, country>
<email>

(Received: <date>)

*Abstract.* Archival Roman Space Telescope near-infrared photometry from one 13.8-hour stare at the ecliptic
(2026 Sep 30 – Oct 1) gives rotation periods for 15 catalogued main-belt asteroids. 805180 (2016 CY371) shows
P = 1.813 ± 0.001 h with an amplitude of 0.26 mag, which would place this D ≈ 0.8–1.7 km body below the ~2.2 h spin
barrier. The double-peaked solution is preferred, but the four-peaked alternative (P = 3.63 h) is not excluded.

**Observations.** Roman Wide Field Instrument program 1083 ("Dataset K", public through MAST) stared at
RA 303.19°, Dec −19.97° (ecliptic latitude 0°) for 13.8 h, with 120 exposures of 294 s in three consecutive blocks:
F146 (wide, 0.93–2.00 µm), F106 (Y) and F158 (H). There were no dithers. Times are UTC at mid-exposure and are not
corrected for light time.

**Reduction.** For each of 187 moving-object tracks, forced trailed-PSF photometry was measured on difference images
(each exposure minus the median of 8 nearby exposures in which the asteroid had moved away). The flux scale agrees with
the Roman L4 catalogue to 0.01 mag. Periods come from a two-harmonic Fourier fit with free offsets per filter block.
False-alarm probabilities were calibrated empirically on 2,923 constant trails injected beside the asteroids, and
completeness and reliability come from 1,050 injected variable trails. Six vetoes guard against instrumental periods,
and the U codes follow a rule fixed in advance. The analysis plan and every departure from it are public:
skydex.org/roman-ecliptic-stare-rotation.

**Results.** Table I lists the catalogued objects with U ≥ 2. Phase angles were 17–28°. H comes from our photometry,
with V − AB = +0.15 / +0.27 / +0.12 (F146 / F106 / F158) and G = 0.15.

*805180 (2016 CY371).* The period is significant in each filter block on its own (7.6 rotations in total). The
single-peaked solution at P/2 is rejected (Δχ² = 832). The double-peaked solution rests on the second harmonic exceeding
the first by 3.5σ. A fit with harmonics 1–4 at 2P (3.63 h) does not improve the fit (p = 0.35). We report U = 3− and
call this a candidate super-fast rotator. A light curve at another viewing geometry is needed. [Figure 1: k0123_phase.png]

Table I. Rotation periods (U ≥ 2). [From catalog.csv, known objects only: number/designation, date range
2026/09/30–10/01, phase angle, LPAB/BPAB, P (h), P error, amplitude, A error, U, comments ("P or P/2", "peaks ambiguous").]

**Acknowledgements.** This work uses public data from the Nancy Grace Roman Space Telescope, program 1083, obtained
from MAST at STScI. <Optional: analysis assisted by Claude (Anthropic).> The independent photometry of
rpinho1/roman-1083-ecl-moving-objects (Hugging Face) was used for a cross-check.

**References.**
Chang, C.-K.; et al. (2019). ApJS 241, 6.
Pravec, P.; et al. (2008). Icarus 197, 497–504.
Lo, K.-J.; et al. (2020). AJ 159, 25.
Warner, B.D.; Harris, A.W.; Pravec, P. (2009). Icarus 202, 134–146 (LCDB; U codes).

---
Open items before sending:
1. Read the Authors Guide: the submission address, the table format, and whether an ALCDEF upload is expected
   alongside (`outputs/rotation_results/k0123/k0123_alcdef_DRAFT.txt`, with contact fields to fill in).
2. Decide on "U = 3−" (the LCDB convention for a reliable period with some doubt) or "U = 2+", given the peak-count
   margin.
3. Decide whether to include the 14 other known objects. Several are U = 2 with "P or P/2" flags.
4. Check the LCDB again on the day of submission (the JPL SBDB rotation field was empty for all 15 on 2026-12-12).
