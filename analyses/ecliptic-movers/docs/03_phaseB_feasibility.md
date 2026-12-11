# Phase B: geometry, known objects, depth and yields for Dataset K

Status: Phase B, 2026-12-11. This note works from ephemerides, catalogues and headers only. No stack or
difference image has been made, and no candidate has been looked at. Each number comes from a script
in `tools/` and a file in `outputs/phaseB/`.

## Verdict

> **Superseded in part (2026-12-11).** After this verdict was written, a check found that others have
> already searched these data for TNOs by shift-and-stack, to about AB 27, and sent candidates to the
> MPC (`docs/01_relation_to_prior_work.md`). The TNO yield model also undercounts the ~37 candidates
> already found. The order is now: asteroid rotation first, the deep TNO work later. The verdict below
> is kept as written.

**Goal 1, the deep TNO search, is clearly worth running and is the strongest part of this dataset.
Goal 2, rotation light curves from L2 trails, is worth running as a secondary product. The L1-ramp
extension should only be piloted.**

- **What the data reach.** Stacking all 120 exposures should reach about F146-weighted AB 28.25–28.65 at
  7σ (from single-exposure noise measured on pixels), R ≈ 28.3–29.0 for typical TNO colours. Published
  broken luminosity functions then predict **~55–130 TNOs in the 0.25 deg² field**. That confirms your "few tens" in order of magnitude, with a
  higher central value. Their count against magnitude would measure the faint-end slope to about ±0.06,
  comparable with the best published constraints, provided injections calibrate the efficiency.
- **No known TNO to test against.** No well-determined known TNO falls on the footprint, so validation
  must come from injections and the 60 known main-belt asteroids. Several recently discovered TNOs
  with short arcs (2025 designations) lie 1–1.5° away with large or unknown position uncertainties, so
  some detections may be recoveries of them.
- **Neptune L5.** Neptune's L5 point lies inside the footprint, on detector WFI12, 0.25° from the
  field centre (Neptune's orbital plane). Pluto is 4.7° away, outside the field.
  Neptune Trojans expected range from 0.01–0.45 (if the small-Trojan deficit is real) to 0.7–9 (if
  Lin+2021's faint slope extends). Detecting Trojan-rate objects could therefore test the steep model.
  But a ~1-day arc cannot tell a Trojan from a plutino at 30–35 au, so this is a by-product reported
  as "Trojan-consistent candidates", never as Trojans.
- **Rotation.** About 80 asteroid tracks (49 known) have a measured per-exposure S/N ≥ 10 in the earlier
  capsule photometry over arcs ≥ 4 h; optimal photometry should roughly double that S/N. They are
  roughly 0.3–2.4 km across if bright (p_V 0.25) or 0.6–4.9 km if dark (p_V 0.06). Expect ~1–10 rotators faster
  than 2.2 h, and periods for perhaps half the sample. This is useful, but not a large sample by the
  standards of ground surveys.
- **Ramps.** The ramp-level extension needs romancal (not yet installed), ~0.55 GB per detector-exposure,
  and an answer to the open 15-vs-16 resultant question. It adds time resolution that matters only for
  super-fast rotators. Pilot it on 2–3 bright asteroids before committing.
- **Correction to the old entry's framing.** The published catalogue search linked rates down to only
  1″/h, while most TNOs here move 0.78–0.95″/h. Its "no westward tracks" is therefore not a TNO
  non-detection.
- **Next.** Write and commit the Phase C pre-registration, then run the one-detector pilot (stage 1).

## 1. Observer geometry (`tools/geometry.py` → `geometry.txt`, `rates.csv`, `exposures_K.csv`)

**Positions.**
- Roman's heliocentric ICRF state comes from JPL Horizons (−211) at each of the 120 exposure mid-times.
  Roman is at Sun–Earth L2, 1.0098 au from the Sun.
- Every apparent position below is computed from Roman, not from Earth. At L2 the difference is about
  2000″/(distance in au): roughly 1000″ for a main-belt asteroid, about 50″ at 40 au.

**Field** (J2000 mean ecliptic, the one frame used throughout):

| quantity | value |
|---|---|
| ecliptic longitude, latitude | λ = 300.91°, β = +0.03° |
| galactic coordinates | l = 23.0°, b = −26.4° |
| solar elongation from Roman, at mid-stare | 113.7° |
| Sun's ecliptic longitude from Roman | 187.2° |

The field is 114° east of the Sun, well past quadrature, and is not at opposition. As a result:
- **Main-belt asteroids move east (prograde).** Their own orbital motion dominates.
- **Distant bodies move west (retrograde).** Roman's own orbital motion dominates; seen from Roman,
  that motion has a transverse component pointing to increasing longitude here.
- The ~60° gap in direction between the two populations, and the 10× gap in rate, separate them cleanly.

**Apparent motion from Roman** (″/h; PA east of north). Columns:
- *circular*: circular ecliptic orbit on the line of sight.
- *MC 5–95%*: 3000 random orbits per row (e and i up to each population's limit).
- *bound max*: the fastest any bound orbit at that distance can appear.
- *13.85 h motion*: distance moved over the whole stare on the circular orbit.
- *curvature*: largest offset of the true track from a straight line, using Roman's real positions,
  over the full arc and within one block.

| population | r (au) | circular rate, PA | MC 5–95% rate | MC PA range | bound max | 13.85 h motion | curvature full arc / per block |
|---|---|---|---|---|---|---|---|
| inner main belt | 2.2 / 2.5 | 20.7 / 15.3 at 78° | 13.0–27.9 | 35–120° | 124 / 99 | 285″ / 211″ | 0.67″ / 0.06″ |
| outer main belt | 2.8 / 3.2 | 11.6 / 8.2 at 78° | 7.5–17.3 | 20–136° | 81 / 65 | 160″ / 112″ | 0.56″ / 0.05″ |
| Hilda | 4.0 | 4.1 at 78° | 3.4–7.5 | 16–139° | 46 | 57″ | 0.40″ / 0.04″ |
| Jupiter Trojan | 5.2 | 1.3 at 79° | 2.3–7.8 | wide | 32 | 19″ | 0.31″ / 0.03″ |
| Centaur | 10 / 20 | 1.14 / 1.25 at 257° | 1.2–3.4 | wide | 13 / 5.3 | 16″ / 17″ | 0.16″ / 0.01″ |
| **Neptune Trojan** | 30.1 | **1.03 at 257°** | **1.04–1.29** | 234–280° | 3.2 | 14″ | 0.05″ / 0.004″ |
| plutino / hot classical | 35 / 40 / 45 | 0.94 / 0.86 / 0.80 at 257° | 0.79–1.15 | 236–278° | 2.7–2.0 | 13–11″ | 0.04″ / 0.003″ |
| cold classical | 42–46 | 0.83–0.78 at 257° | 0.77–0.85 | 254–260° | 2.2–1.9 | 11″ | 0.035″ |
| scattered / detached | 60 / 100 / 200 | 0.64 / 0.43 / 0.24 at 257° | 0.23–0.77 | 240–274° | 1.4 / 0.79 / 0.36 | 9 / 6 / 3″ | ≤ 0.025″ |

**Consequences for Phase C.**
- **TNO search grid.** It must cover about 0.2–1.4″/h at PA ~225–290°. Straight-line tracks are good to
  ≤ 0.05″ over the full 13.85 h, against a 0.15″ PSF core, so a linear grid is enough for TNOs.
- **External check of the rates.** Horizons gives Pluto (35.6 au, e = 0.25) from Roman at 1.07″/h, PA 261°,
  and 15810 Arawn (a = 39 au) at 0.885″/h. Both fall inside the table's ranges for their distances.
- **Asteroids.** Linking asteroids across blocks needs the true (curved) track: 0.3–0.7″ of curvature.
- **Trailing.** A 0.9″/h TNO moves 0.074″ (0.7 px) during one 294 s exposure, so it is not trailed.
  A 12″/h asteroid trails 1.0″ (≈ 2 FWHM) per exposure.
- **Unphysical velocities for the false-alarm controls.** By construction, no bound orbit appears
  faster than the *bound max* column at its distance. The controls should use:
  - rates of 0.2–1.4″/h at directions no TNO takes: PA 10–200°. Main-belt objects and Hildas there
    move ≥ 3.4″/h. Only a Jupiter Trojan could move as slowly as ~1.3″/h east, and Jupiter's clouds sit
    at λ ≈ 191° (L4) and 71° (L5) (Jupiter is at λ = 131.1°), far from this field;
  - the same grid with exposure times shuffled.

  **Westward motion is the TNO direction, so it is not a control.**

**Timing.** Cadence is 310 s; there are gaps of 108 and 114 min between the blocks. Spans are 2.06 h
(F146), 4.13 h (F106) and 4.13 h (F158).

## 2. Hypothesis check: Neptune L5 and Pluto

Positions come from Horizons at mid-stare (2026-09-30 23:21 UTC).

| item | value |
|---|---|
| Neptune heliocentric ecliptic longitude | 2.65° (r = 29.88 au); seen from Roman, 61.6° from the field |
| L5 point (λ_N − 60°) | λ = 302.65° |
| where the field's line of sight crosses Neptune's distance | λ = 302.69°, β = +0.03° (Δ = 29.46 au from Roman) |
| **field minus L5 (heliocentric longitude at r_N)** | **+0.04°** (L5 placed in the ecliptic) |
| L5 in Neptune's orbital plane (Neptune's position rotated −60° about r × v) | λ = 302.67°, β = **+0.28°**; from Roman RA 303.043°, Dec −19.683°: **0.25° from the field centre, on detector WFI12** |
| L5 point seen from Roman | RA 303.090°, Dec −19.960°: **0.047° from the field centre**, inside the footprint |
| Pluto (r = 35.61 au, heliocentric λ = 304.21°, β = −4.24°) | from Roman RA 306.085°, Dec −23.721°: **4.69° from the field**, so not in it |

**Your hypotheses, checked:**
- **Ecliptic latitude ~0°:** confirmed (+0.03°).
- **Longitude ~301°:** confirmed (300.9°, J2000).
- **Near Neptune's L5 point:** confirmed, and much closer than "near". The line of sight passes through
  the L5 point itself: 0.04° in heliocentric longitude, and 0.25° in all once the L5 point is placed in
  Neptune's orbital plane (it then lands on detector WFI12). The Trojan cloud spreads ±10–30° (§5), so
  the field is at its centre.
- **"Possibly within a few degrees of Pluto":** confirmed at 4.7°. Pluto is outside the 0.28 deg²
  footprint, which is ~0.5° across, and does not cross it during the stare.

## 3. Known objects (`tools/known_objects.py`, `tools/known_tno_uncertainty.py`)

**Method.**
- **Prediction:** JPL SB Identification (two-pass, no magnitude cut), fed with Roman's heliocentric
  state, at 5 epochs spanning the stare. Each predicted track is interpolated to all 120 exposures and
  tested against the 18 detector polygons from MAST `s_region`.
- **Footprint:** 0.268 deg², 0.86° × 0.57°.
- **Classification:** every object is classified with the JPL SBDB API. Raw responses are cached in
  `_work/roman-survey/k2/known_cache/` at the clone root.

**On the detectors: 63 known objects** (`known_on_chip.csv`)

| class | number | notes |
|---|---|---|
| main-belt (MBA) | 60 | V 19–24; 27 on a detector in all 120 exposures, 54 in ≥ 60 |
| inner main belt (IMB) | 1 | 322752 (2001 BN10), V 21.2, 28.9″/h |
| Mars-crosser (MCA) | 1 | (2012 QD71), V 22.3, 44.9″/h |
| TNO | 1 | (2020 KO54), nominal V 26.3, 0.99″/h, a = 39 ± 36 au; 28-day arc from 2020 |

These are the ground truth for validating asteroid astrometry and photometry in stage 1. The published
entry matched 50 known + 3 "orbit offset" + 1 "possibly known" tracks out of the same population.

**No usable known TNO for validation.** 2020 KO54 is on the footprint only nominally: its 3σ position
uncertainty from Roman at mid-stare is 76,000″ × 1,400″ (21° along the ecliptic). It is effectively lost
and cannot test the stack.

**Slow known objects within 3° (wide 6° × 6° SB Ident, < 2.5″/h; `known_slow_within3deg.csv`)**

- 106 objects: 51 TNOs, 6 Centaurs, and the rest slow outer-belt asteroids near their stationary
  points, plus a few tiny near-Earth objects.
- 13 TNOs or Centaurs lie within 1.5° of the field. Most are **2025 discoveries with 21–84 day arcs**
  (2025 NH193, NJ558, NC550, NU558, NV557, NJ551, NN50, NE191, NN550, NE548, ...). For most of them
  Horizons gives no uncertainty at all; where it does, the 3σ ellipses are 0.2–1.5° for 46–47 day arcs
  and larger for shorter ones.
- Several of these, and older short-arc objects (2020 MA53: 7°; 2004 LU32: 24° at 3σ), could in
  principle be on the footprint.
- So a TNO found here could be a **recovery** of a short-arc object rather than a discovery. Phase D
  must compare candidates with every such orbit, taking each object's uncertainty into account.

**Neptune-Trojan-like orbits** (SBDB a = 29.0–31.2 au; `known_a29-31_from_roman.csv`)

- 46 have e < 0.2: 18 on the L5 side (30–100° behind Neptune) and 21 on the L4 side. Resonance is not
  checked here, so these are "Trojan-like orbits", not confirmed Trojans.
- The nearest L5 one is **(2025 NY189)**: a = 29.70 au, e = 0.01, i = 27.7°, H = 7.5, a 6-day arc, nominally
  3.4° from the field. Its 3σ uncertainty is 120,000″ (33°), so its true position is unconstrained.
- The nearest well-determined ones are 2025 NE203 (383 d arc, 9.3° away) and 2025 NN80 (12.8°).
- No known Trojan is expected on the footprint. The many 2025 designations around L5 suggest a recent
  dedicated survey of this region. That survey was not identified here.

## 4. Depth (`tools/depth.py` → `depth.json`; `tools/noise_check.py` → `noise_check.json`; `tools/jitter.py` → `jitter.txt`)

**Single exposure, measured on pixels** (`noise_check.py`; detector WFI09, exposures 5 and 6 of each
visit, downloaded and deleted afterwards).
- The PSF is the median of 24–32 bright, isolated, unsaturated stars.
- The noise is the scatter of PSF-weighted fluxes at 4,000 empty positions of the difference of the two
  exposures (`data + dumo`), divided by √2. It therefore includes correlated noise and the imperfect
  cancellation of static sources.

| filter | σ_pix (nJy) | core FWHM | EE(r = 2 px) | EE(6 px) | NEA (px) | **σ point, measured (nJy)** | σ_pix √NEA | catalogue `psf_flux_err` | measured / catalogue | **5σ single (AB)** |
|---|---|---|---|---|---|---|---|---|---|---|
| F146 | 3.15 | 0.151″ | 0.66 | 0.90 | 15.8 | **13.4** | 12.5 | 10.8 | 1.24 | **26.84** |
| F106 | 5.44 | 0.147″ | 0.73 | 0.91 | 12.3 | **21.6** | 19.1 | 19.7 | 1.10 | **26.32** |
| F158 | 5.35 | 0.150″ | 0.64 | 0.90 | 17.2 | **25.8** | 22.2 | 20.7 | 1.25 | **26.12** |

- The stamps were centred to the nearest pixel, which blurs the stacked PSF slightly. The core FWHM is
  therefore an upper limit, and the NEA slightly pessimistic.
- **Pre-focus PSF:** the core is near the diffraction size, but a third of the light sits in a broad
  halo. The catalogue's `fwhm` (0.44–0.48″) is a size inflated by that halo, not the core width.
- The r = 2 px aperture noise is 17.7 / 29.3 / 33.0 nJy, after aperture correction. With a single
  reference exposure (×√2) and a trailed capsule, this reproduces the ~39 nJy errors of the earlier
  capsule photometry.
- The stack depths below use the measured noise, with a further factor of 1.0–1.1 for detector-to-detector
  variation.

**From the catalogues** (exposure 6 of each visit, all 18 detectors; a cross-check):

| filter | σ₁ formal (nJy) | 5σ formal | 5σ (formal × 1.29–1.34) | catalogue counts peak | catalogue `fwhm` (wing-inflated) | pixels in segments | sources / arcmin² |
|---|---|---|---|---|---|---|---|
| F146 | 10.8 | 27.07 | **26.75–26.79** | 26.6 | 0.48″ | 10.0% | 173 |
| F106 | 19.7 | 26.42 | **26.10–26.14** | 26.1 | 0.44″ | 6.0% | 133 |
| F158 | 20.7 | 26.36 | **26.05–26.09** | 26.1 | 0.46″ | 7.6% | 142 |

All magnitudes are AB, m = −2.5 log f[nJy] + 31.4.

**Stacks.** These assume σ ∝ 1/√N, then subtract a 0–0.3 mag penalty for template noise, imperfect
subtraction and correlated noise (an assumption that stage 1 will measure):

| stack | 5σ (AB) |
|---|---|
| F146 block (24 exposures) | 28.16–28.56 |
| F106 block (48) | 28.02–28.42 |
| F158 block (48) | 27.82–28.22 |
| all 120 exposures, inverse-variance weighted, flat AB spectrum: 5σ | 28.9–29.0 (before penalty) |
| **all 120, 7σ** (a placeholder detection threshold; the real one will be set in Phase C from false-alarm stacks) | **28.25–28.65** |

**Attitude.**
- All three FACE files show the oscillation at **0.100 Hz**, with amplitudes of 5–6 mas (δ) and
  10–13 mas (ε). Here δ, ε and ζ are FACE's attitude angles, which appear to be in radians.
- The header jitter for each exposure is 11.0–22.3 mas (major axis; median 12–13.5) and 5.6–18 mas
  (minor axis).
- These are ≤ 0.2 px. That is small next to the PSF but not negligible for differencing, because the
  core is only ~1.4 px wide.
- The pointing also drifts by < 0.06″ over the 13.85 h.
- Phase C will handle this with a per-exposure sub-pixel registration and a PSF-matching kernel, rather
  than by ignoring it.

## 5. Expected yields (`tools/yields.py` → `yields.json`, `yields.txt`, `asteroid_lightcurve_snr.csv`)

### 5a. Trans-Neptunian objects

**Converting the depth to R.** The TNO luminosity functions are in Cousins R (Vega), so the 7σ combined
limit is converted to R:
- The Sun's F146 − R is +0.14, using WFC3 F140W as a proxy (Willmer 2018).
- TNOs are redder than the Sun in R − J by 0.25 (hot classicals) to 0.58 (cold classicals) (MBOSS-2,
  Hainaut+2012). F146 is assumed to reach 90% of that reddening.
- Result: **R_lim ≈ 28.3–29.0**.

**Effective area:** 0.247 deg² (the footprint minus the area inside catalogue segments).

**Counts:** the counts below run to the 50%-completeness magnitude, the usual stand-in for the
efficiency roll-off. Stage 1's injections replace this.

| luminosity function (faint end) | Σ(<R_lim) per deg² | **N expected in the field** |
|---|---|---|
| Bernstein+2004, all TNOs (α₂ = 0.32) | 220–380 | **55–94** |
| Fuentes, George & Holman 2009 (α₂ = 0.20) | 340–510 | **84–126** |
| Fuentes+2010, HST archival (α₂ = 0.29) | 320–520 | **78–128** |
| Gladman+2001 unbroken power law (α = 0.69) | 2,200–6,600 | 530–1,620: *excluded already* by every deep survey since 2004 |

**Your estimate ("a few tens of KBOs to ~28–29 AB if faint-end densities extrapolate") holds in order
of magnitude, but the central value is higher: ~55–130**, if the published broken power laws hold to
R ≈ 28.7. The faint slope α₂ (0.2–0.38 in the literature) changes N by less than 2× at this depth. What
these data measure well is the *shape*:
- About 12–22 TNOs are expected brighter than R ≈ 26.5, and 55–130 brighter than R ≈ 28.7.
- With efficiency measured by injection, the ratio of the two counts gives α₂ to about ±0.06.
- That is comparable with the tightest published constraints (Bernstein+2004: 3 objects; Fuentes+2010:
  14; Fraser & Kavelaars 2009: 36 to R 26.8).

**Neptune Trojans** (the field sits on L5).
- **Cloud model:** libration amplitude ~ Rayleigh(σ = 12–15°) and inclination width σᵢ = 12–16°
  (Lin+2021). With this, the footprint holds **1.7–2.8 × 10⁻⁴ of one Trojan cloud**.
- **Depth in H:** H_r ≈ 13.6–14.2 at r = 29.9 au, after a distance modulus of 14.72, a 0.15 mag phase term,
  and F146 = r − (0.2–0.5).
- **Calibration:** N(H_r < 10) per cloud = 70–245 (Lin+2021: 149 (+95/−81); Alexandersen+2016).
  Nothing has been measured fainter than H_r ≈ 10, so the faint end is pure extrapolation:

| assumed faint-end cumulative slope | N per cloud to H_lim | **N in field** |
|---|---|---|
| 0 (no more small Trojans: the strongest form of the Sheppard & Trujillo 2010 deficit) | 70–245 | **0.01–0.06** |
| 0.2 (shallow) | 360–1,800 | **0.06–0.45** |
| 0.5 (Lin+2021 "divot" faint slope, extended) | 4,300–34,000 | **0.7–8.6** |

So the data can tell the steep extrapolation (a few NTs expected) from a real small-NT deficit (≪ 1).
**The catch is identification.**
- Over a ~1-day arc, the rate and direction of a 30 au Trojan (1.04–1.29″/h) overlap those of plutinos
  and other TNOs at 30–35 au (0.94–1.15″/h).
- Perhaps 5–15% of the 55–130 TNOs fall in the Trojan rate window anyway.
- Any Trojan statement will therefore be "*n* candidates consistent with Neptune-Trojan distance",
  compared with that background. It can be a weak test of the steep model, and never a Trojan
  identification.

**Consistency with the published search.**
- About 19–33 TNOs should be brighter than the single-exposure F146 limit (R ≈ 27.0). Perhaps 10–20%
  of them move ≥ 1″/h, which was inside the old linking range.
- The old search found no westward track. That is mildly low (≈ 1–4 expected after its detection-count
  requirements), but its efficiency at 1–1.3″/h was never measured.
- This is a check for stage 1, not a result.

### 5b. Main-belt asteroids

**Counts by magnitude.** These are measured: the 187 pixel-confirmed tracks of the published entry, by
mean AB magnitude over the filters. Cumulative counts N(<m):

| m < | 21 | 22 | 23 | 24 | 25 | 25.5 | 26 | 26.5 |
|---|---|---|---|---|---|---|---|---|
| N | 14 | 25 | 49 | 72 | 117 | 155 | 182 | 187 |

- That is ≈ 440 deg⁻² to AB 25. The log-slope over 22.5–25 is 0.20 per mag.
- Fainter than ~25 the catalogue search is incomplete, so those counts are lower limits.
- Per-block shift-and-stack along trailed tracks would reach AB ≈ 27–27.5 for 1″ trails. Extrapolating
  at 0.1–0.3 per mag, that would mean **~200–650 asteroids in the field**, many of them a few tens of
  metres to ~100 m across.
- A trailed-source search over 1–60″/h is a much larger velocity grid than the TNO one. It is
  **not** proposed as a primary goal.

**Rotation light curves.**
- **Per-exposure S/N, two ways:**
  - **measured:** the median per-epoch z (r = 2 px capsule on exposure − reference, `data + dumo`) from the
    earlier pipeline's photometry of each published track (`k/p2_epochs.csv`, a local work file);
  - **model:** the published magnitude, the measured σ (× 1.0–1.1), and a trailing loss of
    √((L + w)/w), with w = √NEA ≈ 0.42″ and trail length L = 0.5–1.5″ per exposure.
  - The model is ~2.1× the measured capsule S/N (median ratio). The capsule uses a small aperture
    (EE ≈ 0.66) and one reference exposure (×√2), so optimal trail photometry should land between the
    two.
- **Sizes:**
  - heliocentric distance from the rate (circular-orbit geometry, roughly ±20%);
  - H from the entry's V estimate with an H-G phase function (phase angles 10–25°, median 19°);
  - *corrected 2026-12-11:* the first version interpolated Δ over an unsorted table (Δ = 1.59 au for all,
    most phase angles 0°), which made every size about 2× too small. The table below is corrected.
  - D = 1329 km / √p_V × 10^(−H/5), for p_V = 0.25 or 0.06 (the peaks in Masiero+2011).

| tier | tracks | known | D range if p_V = 0.25 | D range if p_V = 0.06 | D < 1 km (p_V 0.25 / 0.06) |
|---|---|---|---|---|---|
| **measured** capsule S/N ≥ 10, arc ≥ 4 h | **80** | 49 | 0.29–2.4 km | 0.59–4.9 km | 57 / 23 |
| measured capsule S/N ≥ 20, arc ≥ 4 h | 54 | 47 | 0.33–2.4 km | 0.68–4.9 km | 32 / 3 |
| measured capsule S/N ≥ 5, arc ≥ 4 h | 121 | 49 | 0.17–2.4 km | 0.34–4.9 km | 98 / 61 |
| model S/N ≥ 20, arc ≥ 4 h | 87 | 49 | 0.26–2.4 km | 0.53–4.9 km | 64 / 29 |
| model S/N ≥ 20, arc ≥ 8 h | 77 | 44 | 0.26–2.4 km | 0.53–4.9 km | 55 / 23 |

**What to expect.**
- Fraction of fast rotators (P < 2.2 h) at D ≈ 0.2–2 km: ~1% (Pan-STARRS super-fast rotators, Chang+2019)
  to ~11% (not debiased, Lo+2020).
- So about **1–10 fast rotators among ~80 usable light curves**, and **0–1** genuinely below the spin
  barrier at D ≳ 0.3 km.
- Periods up to ~2/3 of the arc (≲ 6–9 h) looked measurable here. The rotation pre-registration
  (`docs/04_prereg_rotation.md`) is stricter: each filter is one contiguous block, so per-filter offsets
  absorb slow variation, and a period counts only with a full cycle inside one block (P ≲ 4 h).
  Longer periods become lower limits. Fewer objects will get a period than "half the sample".
- The 310 s cadence resolves periods down to ~20 min (double-peaked).
- L1 resultants (15 per 294 s ramp; the `nresultants: 16` mismatch is open) would push this to ~1–2 min.
  That matters only for super-fast rotators below ~200 m, which are rare among objects bright enough
  here.

## 6. Limits of this Phase B

- **Depth.** Single-exposure noise was measured on one detector (WFI09) and two exposures per filter. The
  stacked numbers assume √N gains, less a 0–0.3 mag penalty. Real stacks of pre-focus, jittery data with a
  haloed PSF may fall short. Stage 1 measures this with
  injections made **before** the template is built.
- **TNO colours.** The step from R to F146 uses visible–near-IR class means and a WFC3 proxy for F146
  (uncertain by ±0.2 mag). Each 0.5 mag lost in depth costs roughly 20–30% of the count.
- **TNO density.**
  - All luminosity functions are on-ecliptic fits away from Neptune's L5. This field sits on the edge
    of the plutino concentration (Chiang & Jordan 2002: between −90° and −60° of Neptune, Twotinos are
    about as dense as plutinos), which could raise counts slightly.
  - No longitude dependence is applied.
  - The New Horizons HSC fields (Fraser+2024) lie ~15° away and report an excess beyond 70 au.
- **Neptune Trojans.**
  - Every number past H_r ≈ 10 is an extrapolation.
  - The cloud's sky distribution is a simple model.
  - A 1-day arc cannot separate Trojans from other TNOs.
- **Asteroids.**
  - The S/N uses the published median magnitudes, which come from `data + dumo` because ramp fitting
    moved trailed flux into `dumo`.
  - Sizes inherit the published V scale (±0.2 mag) and the rate–distance relation (±20% in r).
- **L1 ramps.** The 15 vs 16 resultant question is open. romancal is not installed (WSL + uv needed).
- **Literature.** Values marked "unverified" in §7 were not checked against the journal version.

## 7. References

**STScI** (roman-docs.stsci.edu, read 2026-12-11):
- "High-Cadence Time Series Datasets" (Dataset K section; visits_K.csv)
- "Roman Commissioning Datasets" overview
- "Commissioning data considerations"
- "Imaging MultiAccum tables"

**Trans-Neptunian objects:**
- Bernstein, Trilling, Allen, Brown, Holman & Malhotra 2004, AJ 128, 1364 (astro-ph/0308467): HST/ACS
  pencil beam, double power law (Table 3).
- Fuentes & Holman 2008, arXiv:0804.3392.
- Fuentes, George & Holman 2009, arXiv:0809.4166 (ApJ 696, 91: journal reference unverified).
- Fraser & Kavelaars 2009, arXiv:0810.2296 (AJ 137, 72: unverified).
- Fuentes, Holman, Trilling & Protopapas 2010, arXiv:1008.2209 (HST archival; journal reference unverified).
- Fraser, Brown, Morbidelli, Parker & Batygin 2014, ApJ 782, 100 (arXiv:1401.2157).
- Gladman et al. 2001, AJ 122, 1051.
- Trujillo, Jewitt & Luu 2001, AJ 122, 457.
- Napier et al. 2024, PSJ (DEEP V, arXiv:2309.09478).
- Fraser et al. 2024, PSJ (New Horizons HSC search, arXiv:2407.21142).
- Chiang & Jordan 2002, AJ 124, 3430 (astro-ph/0210440; journal unverified).

**Colours and solar magnitudes:**
- Hainaut, Boehnhardt & Protopapa 2012, A&A 546, A115 (MBOSS-2).
- Willmer 2018, ApJS 236, 47.
- Fraser et al. 2023, PSJ 4, 80 (Col-OSSOS).

**Neptune Trojans:**
- Sheppard & Trujillo 2010, ApJL 723, L233 (arXiv:1009.5990): small-Trojan deficit.
- Alexandersen et al. 2016, AJ 152, 111.
- Lin et al. 2019 (DES, arXiv:1806.09696).
- Lin et al. 2021, Icarus 361, 114391 (arXiv:2006.10674).
- Bernardinelli et al. 2025, AJ 169, 305.
- Murtagh et al. 2025, arXiv:2512.03892.

**Asteroid spins and sizes:**
- Pravec, Harris & Michałowski 2002, Asteroids III, 113: spin barrier.
- Pravec et al. 2008, Icarus (spin-rate distribution of small asteroids; volume unverified).
- Chang et al. 2015, ApJS 219, 27 (iPTF).
- Chang et al. 2019, ApJS 241, 6 (PS1).
- Lo et al. 2020, AJ 159, 25 (journal reference unverified).
- Masiero et al. 2011, ApJ 741, 68 (albedos).
- Kruk et al. 2022, A&A 661, A85 (Hubble Asteroid Hunter).
- Burdanov et al. 2025, Nature 638, 74 (JWST decametre asteroids).

**Prior work in this project:** `findings/roman-ecliptic-stare-asteroids.md` and its code folder.

The literature numbers were gathered by a research pass over arXiv abstracts and full texts on
2026-12-11. Equations and fit parameters were copied from the papers' tables; journal volumes marked
"unverified" were not seen in a primary source.
