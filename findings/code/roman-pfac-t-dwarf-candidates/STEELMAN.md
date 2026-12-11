# PFAC T-dwarf candidates: steelman checks before any Skydex entry (2026-12-11 UTC)

The user asked for a steelman before the entry was drafted: the strongest case against the claim, tested with data
where possible.

The claim under test: 26 photometric T-dwarf candidates in the PFAC deep field (Roman program 1084, 0.4034 deg2,
romancal 1.2.0 cells), led by 9 bright, point-like ones (tier A).

**Tests added for this steelman.** All were added after the candidates were selected, and none changes the list.
- Scripts:
  - `tools/pf_contam_sed.py` and `pf_contam_sed_prior.py`
  - `pf_f087rate.py`
  - `pf_splithalf.py`
  - `pf_margins.py`
  - `pf_ucd.py`
  - `pf_known_hits.py`
  - `pf_g1088.py`
  - a positive control for `pf_known.py`
- Outputs (in `pf/`):
  - `contam_sed.txt`, `contam_sed_fit.csv`, `contam_sed_prior.txt`
  - `f087rate.txt`
  - `splithalf.txt`
  - `margins.txt`
  - `known_hits.txt`, `known_ctl.txt`
  - `g1088_coverage.txt`
  - `arxiv_2611.31352.xml`

## 1. "They are galaxies or quasars." The strongest objection; tested

**Inverted SED search** (`pf/contam_sed.txt`). Instead of showing that typical templates miss the box, I searched for any
model that gets in.

- **Grid.**
  - 1,713,600 galaxy models: z 0.05-10, UV slope -3 to +1, 4000 A break 1-3, A_V 0-5, nebular lines with
    EW([OIII]) 0-3000 A rest and Halpha/[OIII] 0.3-2.
  - 9,000 quasar models: power laws with broad lines and IGM absorption.
  - Every model gets the same A4 data-minus-synthetic offsets as the T templates.
- **Quasars:** none passes C1-C4, and only 1 passes C1-C3.
- **Galaxies:** 1,138 pass C1-C4.
  - All are at z 1.10-1.85, and all have EW([OIII]) >= 1000 A rest. At 1000 A they also need a 4000 A break of 3, the
    grid maximum.
  - The mechanism depends on redshift (`pf/contam_lines.txt`): at z 1.40-1.55 (684 of the 1,138 models) [OIII] boosts
    F129 and Halpha boosts F158; at z 1.10-1.15 [OIII] falls in F106 and Halpha in F129; at z 1.75-1.85 Halpha falls in
    F184.
  - Another 1,907 pass C1-C3 but not C4, i.e. they would pass if there were no F087.

**Can a model reproduce each candidate's own colours?** I compared the best chi2 over 4 colours with the T-template chi2.
Both use the same errors, the same 0.05 mag floor and the same treatment of limits (`pf/contam_sed_fit.csv`).
- **Quasars** are worse for every candidate, by at least 7.9 in chi2.
  - In tier A the margin is at least 109.5, even though the best quasars sit at z ~ 7, the classic T-dwarf mimic.
- **Any galaxy in the grid** compared with the T templates:

  | Tier | Median chi2 difference (galaxy - T) | Smallest |
  |---|---|---|
  | A | +18.8 | +6.4 |
  | B | +6.8 | -1.3 (43y66_2466) |
  | C | -0.9 | |

  - Galaxies fit as well as T templates (difference < 4) for five tier-B objects: 2466, 2413, 3769, 2740 and 4773.
  - In tier A every best galaxy needs a 4000 A break of 3 (the grid edge) together with EW([OIII]) 2000-3000 A: an
    extreme starburst on an old continuum.
- **Physically plausible galaxies only** (`pf/contam_sed_prior.txt`): galaxies with EW >= 1000 A may not also have a
  4000 A break > 1.5 or A_V > 1.

  | Tier | Median difference (galaxy - T) | Smallest | Within 4 |
  |---|---|---|---|
  | A | +44.4 | +18.0 | 0 of 9 |
  | B | +12.5 | +4.4 (39y70_2413) | 0 of 15 |
  | C | -0.9 | | 2 of 2 |

  - For 2740 the best plausible galaxy is a z ~ 7.5 Lyman-break galaxy, which is worse by 9.4.
  - The models are simple: fixed line ratios, delta-function lines, no mixes of AGN and host.

**Empirical galaxy evidence: galaxies do reach the box and F087 removes them** (`pf/f087rate.txt`).
- 31 stage-2 sources pass everything except possibly the F087 rule and have F087 pixels. The F087 rule alone removes 5
  of them (16%; 95% interval 5-34%).
- Two of those five are resolved: 40y70_8581 (r50 0.29", F087-F129 0.73 at S/N 10.5) and 41y68_1775 (r50 0.21", 1.80,
  0.12 mag short). Both pass the methane colours C1-C3, as the SED search predicts for z ~ 1-2 emission-line galaxies.
- All 7 resolved stage-1 sources (r50 > 0.17") fail stage 2. That alone bounds their survival below 35% (95%).
- At the 16% rate, the expected number of the 2 tier-C candidates that the F087 rule would have removed is 0.32.

**Size** (`pf/size_null.txt`).
- 21 of 26 candidates lie in the stellar r50 window, against 3.0 expected for quality-passing sources of the same F158
  magnitudes (Poisson P 1.6e-11). At F158 >= 25: 12 of 17, against 0.5 expected.
- That null is too easy. Stage 2 removed every stage-1 source with r50 > 0.17", so the survivors are compact whatever
  they are, and above F158 = 24 the Q2-Q5 comparison sample has no r50 upper bound. Restricted to comparison sources with
  r50 <= 0.17" (added while drafting the entry): 21 of 26 against 7.6 expected; tier A (F158 < 25) 9 of 9 against 5.0;
  F158 >= 25, 12 of 17 against 2.6.
- Exact tails (Poisson-binomial over each candidate's own bin fraction; a Poisson tail is too conservative for a bounded
  count with large probabilities): P = 2.0e-9 for all 26, 3.5e-3 for tier A, 3.4e-7 at F158 >= 25.
- For tier A the test still has power: 60.5-85.0% of compact sources sit in the window below F158 = 24.5, but only 38.4%
  at 24.5-25, where 4 of the 9 lie. Each tier-A r50 is 0.121-0.131" (s.e. <= 0.003").
- The window was chosen after the size histograms were seen.
- Per object, compact galaxies cannot be excluded at F158 >= 25. A galaxy with an intrinsic half-light radius below
  ~0.06" (~0.5 kpc at z ~ 1.5; quadrature estimate, flat LCDM with H0 = 70) would have r50 inside the window. Size is
  therefore weaker evidence against the compact emission-line galaxies that the SED search allows.

**Verdict.**
- **Tier A:** quasars and physically plausible galaxies are excluded by the colours alone (all 9 differ by >= 18 in
  chi2), and all 9 have stellar half-light radii where the stellar ridge is distinct (9 of 9 in the window: exact P
  0.0035 against compact sources of the same magnitudes).
- **Tier B:** two candidates are colour-ambiguous with unrestricted galaxies (2466, 2413). With the physical
  restriction, all 15 prefer T templates by >= 4.4.
- **Tier C (no F087):** colour-compatible with extreme emission-line galaxies at z ~ 1.1-1.9, and the empirical removal
  rate says about 1 in 6 such sources would have failed F087. The page must say this.
- **What carries the exclusion:** the F087 cut, and F087 is a single visit (Oct 14).

## 2. "Noise scattered M and L dwarfs into the box."

- **Stage-1 leakage** (`pf/contam.txt`): about 0.8 compact and 1.0 extended false entries are expected at stage 1. This
  is noise leakage of ordinary sources, not an astrophysical-contaminant rate. Stage 2 re-measures every colour with
  independent forced photometry.
- **Margins inside the cuts** (`pf/margins.txt`):

  | Tier | C1 | C2 | C3 | C4 (measured F087) |
  |---|---|---|---|---|
  | A | >= 0.19 mag (12.5 sigma) | >= 0.18 mag (11.9 sigma) | >= 0.16 mag (4.2 sigma) | >= 0.67 mag (5.0 sigma) |
  | B | down to 3.5 sigma | down to 2.3 sigma | down to 1.7 sigma | down to 1.0 sigma |

  - In tier A all 9 F087s are measured.
  - In tier B, 2413 and 4773 pass the F087 rule by only 1.0 sigma. Three tier-B candidates have only F087 limits
    (2312, 2466, 2740).
- **Template fits:** chi2 0.3-4.3 over 4 colours in tier A. Two tier-B candidates are flagged for poor fits:
  37y65_2125 (12.4) and 35y70_1472 (8.2).

## 3. "Calibration offsets made the colours."

- Only romancal 1.2.0 cells are used (A9). The 80 cells on 1.0.x are left out: their photometry differs from 1.2.0 by
  0.11-0.25 mag per band, and their F106-F129 by 0.13-0.14 (`pf/vercross.txt`, `pf/vercross2.txt`).
- Colour offsets measured on M dwarfs are folded into the thresholds (A4) and into every model compared here.
- The largest version difference in any colour (0.14 mag, in F106-F129, which is C3) is below the smallest tier-A
  margin in C3 (0.16 mag).
- The absolute scale (+-0.25 mag) affects distances, not colours.

## 4. "Artefacts or transients."

- Every candidate is detected in F158 on >= 2 dates.
- The frozen per-visit check passed: without the highest-S/N visit, F158 and F184 each keep S/N >= 5.
- Veto (e) checked the published PFAC transients.
- Stamps were inspected for every stage-2 pass, which is how veto (c) removed 37y68_1154.
- **Split-half** (`pf/splithalf.txt`): C1 and C2 recomputed separately from the early and the late half of each
  candidate's visits.
  - All 26 stay inside C1 and C2 in both halves (9 of 9 in tier A).
  - No early-late difference exceeds 3 sigma.
  - chi2 of the differences: 35.3 (C1) and 33.7 (C2) for 26 dof (p ~ 0.1), i.e. errors at most ~15% small.
  - Four candidates have F129 on one side only, so their C1 halves are not independent.

## 5. "Not new."

No catalogue reaches J ~ 22-26 here, so absence is expected and is not evidence of novelty. Write "not in any
catalogue checked".

**SIMBAD, Gaia DR3 and CatWISE2020** (`pf/known_fast.txt`): none within 3", 2" and 3" respectively, for all 26.
- Positive control (`pf/known_ctl.txt`): TYC 4436-111-1 and Gaia DR3 1652370022960486016 (G 20.46) are returned by all
  three services.

**VizieR all-catalogue cone, 2", CfA mirror** (`pf/known_hits.txt`, from the raw replies).
- **Answered for all 26:** 19 in the first run (01:25 UTC) and the other 7 in a fourth pass (03:50 UTC,
  `pf/known4.txt`): 311, 764, 845 and 5994 (tier A), and 1098, 2466 and 2740 (tier B).
  - The mirror replied "database not currently reachable" from 02:17 UTC onward. The first version of `pf_known.py`
    logged those replies as "none"; fixed.
  - Reruns at 02:35 and 02:57 UTC also failed for all 7 (15 "not reachable" replies and 6 dropped connections over the
    first three runs), and the CDS primary showed "Page unavailable". A watcher (`tools/vizier_wait_and_rerun2.sh`)
    reran only the still-failing ones, into a fresh raw directory; its first pass answered all 7.
  - None of the 26 answered replies is a bare reply of the kind described below: each echoes its query position.
  - None looks cut off (`pf/known_complete.txt`): a reply has no end marker, but each runs at least to the last
    catalogue that appears in >= 90% of the replies (rank 236 of 245 in their common order).
  - The fourth pass also repeated SIMBAD, Gaia DR3 and CatWISE2020 for the 7: none, as before.
  - Cross-check: parsing all 26 replies by table body (`pf_ucd.py`'s parser, not a leading digit) gives the same
    tables within 2" (VI/42 at 26 positions, I/267 and I/350/comscanl at one each) and nothing else.
- **Hits among the 26 answered**, none of them the candidate (the 7 answered last show only VI/42):
  - **VI/42** (constellation look-up): at every position.
  - **I/350/comscanl, 1.6" from 37y67_2686:** a record of where Gaia's field of view pointed at one moment (the scanning
    law), not a source. The field is ~7 deg from the north ecliptic pole, which Gaia scans often.
  - **I/267 APM-North EO0756-0060503, 1.95" from 35y70_1472:**
    - It is detected on the blue plate only (B 21.3); the red plate is at its limit.
    - The brightest Roman source within 4" of the plate position has F087 24.33 (3.96" away), so the plate detection has
      no counterpart anywhere near that bright: probably a plate flaw or a moving object.
    - For 1472 itself (F129 24.66), B - J would be -3.4, impossible for a T dwarf.

**Ultracool-dwarf catalogues (targeted 5" cones, `pf/ucd.txt`): checked; no row within 5" of any of the 26.**
- The catalogues: Best+ 2018 (PS1), Kirkpatrick+ 2021, Best+ 2021, Skrzypek+ 2016 and Carnero Rosell+ 2019. The DES
  and UKIDSS LAS footprints do not reach Dec +73 in any case.
- Each of their 11 object tables has a positive control (the same 5" cone at the table's own first row returns it), and
  all 26 queries were processed for every catalogue. `pf/ucd.txt` is a resumed run: its candidate replies date from
  03:07 to 03:40 UTC (processed replies were reused, empty ones repeated) and every control was re-run at 03:44 UTC.
- Limit: the members of Kirkpatrick+ 2021, Best+ 2021 and Best+ 2018 are nearby and often fast, with positions at older
  epochs (16" of drift for one control object). A 5" cone at the Roman epoch is therefore not a complete test for a
  fast mover. The conclusion rests on magnitude: these catalogues list objects far brighter than F129 22-26.
- The 02:15 UTC run is withdrawn: it began as the mirror failed, could not tell an outage reply from "no row", and kept
  no raw replies.
- The 03:07 UTC rerun showed a second outage mode. 15 replies were an empty resource (`#RESOURCE=` with no name) that
  neither echoes the query position nor carries the catalogue's metadata, i.e. a query never run: both failed controls
  and 13 candidate replies (10 Best+ 2018, 1 Skrzypek+ 2016, 2 Best+ 2021), all counted as answered. A processed reply
  with no row still echoes the position and carries the metadata. `pf_ucd.py`, `pf_known.py` and `pf_known_hits.py`
  now treat a reply without the echo as a failure.
- Two faults in the controls were found and fixed on the way:
  - the row counter missed a table's separator line when its first column is one character wide, and the first version
    also counted the separator as a row;
  - a control centred on VizieR's J2000-epoch position (propagated with the proper motion) missed the first row of
    Kirkpatrick+ 2021's `plx` table, 16" away at its 2015.6 epoch. Controls are now centred on each table's own main
    position columns.

**Other sources.**
- **Legacy Surveys DR9** covers the field (a g, r, z cutout has data), but these sources are far below its depth.
- **Literature** (arXiv abstract searches and a Skydex grep, 2026-12-10/11): no T dwarf from Roman data found.
  - arXiv 2612.08216 (Backyard Worlds) gives synthetic Roman colours only.
  - arXiv 2611.31352 simulates z > 7 quasar selection with the Roman grism and names no PFAC objects.
  - Searches of this kind can miss work in progress by Roman teams.

## 6. "The types and distances are unreliable."

- **No K band.** PFAC has no F213, so gravity and metallicity are poorly constrained.
- **Population.** Heights above the plane are 138-473 pc for tier A and up to 858 pc for all 26 (Z = d sin b + 27 pc).
  At these heights thick-disk or halo T subdwarfs are plausible, with different colours and absolute magnitudes.
- **Binaries.** Unresolved equal-mass binaries would be 0.75 mag brighter, so their distances would be sqrt(2) larger.
- **Distance ranges** already include the 0.39 mag M_J scatter, the photometric error and the A9 +-0.25 mag scale, as an
  envelope over the fitted type range.
  - Where <= 3 library spectra set the type (9 candidates), the range is widened by +-1 subtype; the three T8s, for
    example, span 135-671 pc.
  - Best distances: 213-861 pc in tier A and 213-1603 pc over all 26. Widened ranges: 126-2182 pc.
- **Wording:** call these photometric types and distances.

## 7. "The rules moved after looking."

**Before any candidate was viewed:**
- Amendments A1-A9.
- Two operational stamp fixes (visit choice by coverage; ASDF header length).
- Definitions fixed before any stage-2 result was seen:
  - 0.2" aperture photometry instead of the PSF-weighted version first described;
  - the per-visit check;
  - the catalogue parts of vetoes (a) and (b).

**After the candidates were seen:**
- The F087 aperture-coverage fix, which removed 44y68_1184.
- Veto (b) redone in every band, which removed 42y63_5271.
- The tiers and the F158 = 25 boundary.
- The size window and P(point).
- The distance envelopes and the +-1 subtype widening.
- Every test in this document.

None of these added a candidate. Count trail: 29 automatic passes -> 28 (visual veto (c), 37y68_1154; part of the frozen
procedure) -> 26.

## 8. "No positive control and no injection through the whole pipeline."

- True: no known T dwarf lies in the field.
- The colour box comes from SpeX standards through the Roman curves. Its F106-F129 and F129-F158 agree with the
  polynomials of arXiv 2612.08216 to ~0.1 mag.
- The expected count (34.7 T4-T9 at stage 1; 7.5-81.8 with all uncertainty terms) uses a catalogue-level error model,
  not pixel injections.
- The gate (43 at stage 1) says the count is plausible, not that the objects are T dwarfs.

## 9. "Stellarity is not confirmed kinematically."

- True: over the 61-day F158 baseline, the galaxy-referenced frame has unresolved systematics.
- Resolved galaxies, which cannot move, show a median drift of +42.0 +- 0.2 mas/yr in grid y (`pf/pm.txt`), and +32.8
  when matched in S/N to the candidates (`pf/pm_parallax.txt`).
- Proper motions are not used.

## 10. The decisive test exists in public data and has not been done

- Program 1088 (CAR-919, 2026-10-17) took 45 grism and 12 prism exposures of 190 s at this pointing
  (`pf/g1088_coverage.txt`).
- The grism exposures cover 25 of the 26 candidates, including all 9 in tier A. 311 is on all 45 grism exposures
  (8,560 s) and all 12 prism exposures.
- arXiv 2611.31352's simulations show grism spectra separating quasars from M/L/T dwarfs at HLWAS-like depths. I have not
  checked how this dataset's depth compares.
- The public WCS files carry the imaging distortion only, so extraction needs a dispersion/trace model and is not done.
- Program 1084 itself also took 16 prism exposures of 699 s on 2026-12-06 at 8 pointings across the field
  (`inv/exposures.tsv`; extract attached with the entry). They had no catalogues when the data were read, and which
  candidates they cover has not been computed.
- A spectrum would confirm or refute the brightest candidates directly.

## Overall

- **Tier A** survives every test that could fail it: colours (including the inverted galaxy/quasar search, at >= 18 in
  chi2 against plausible galaxies), size, split-half, margins (F087 >= 5 sigma), artefact checks, and known-object
  checks with positive controls, now complete for all 9.
- **Tier B** is mostly robust in colour:
  - 2466 and 2413 are colour-ambiguous unless implausible galaxies are excluded;
  - 2413 and 4773 pass F087 at only 1 sigma;
  - per-object size is not decisive at these magnitudes.
- **Tier C** cannot be separated from extreme emission-line galaxies without F087 or a spectrum.
- The claim should stay "photometric T-dwarf candidates", with the grism data named as the test that would settle it.

## Corrections to the first version of this document (same day)

- **Known objects.** The first version counted 18 of 26 VizieR checks as complete and listed the ultracool-dwarf
  catalogues as checked. 7 replies were outage messages logged as "none", and the catalogue run overlapped the outage.
  Now: all 26 answered (the last 7 at 03:50 UTC). The ultracool-dwarf catalogues were rerun and are checked (no row),
  after a second outage mode (empty replies to queries the mirror never ran) was found and is now treated as a failure.
- **Galaxy and quasar models.** These were first compared with the data without the A4 offsets that the T templates
  carry. With them, fewer models pass (1,138 rather than 1,471 galaxies), and the tier-A conclusion is unchanged.
- **Heights above the plane.** The first version gave 140-860 pc, which were distances, not heights. Corrected to
  138-473 pc for tier A.
- **Best-fit galaxies.** "Every best-fit galaxy sits at the grid edge" was true only in tier A.
- **Rule changes.** The two operational stamp fixes were listed as post-inspection; they were made before any candidate
  was viewed.
- **Galaxy drift.** The galaxy drift is quoted from `pf/pm.txt` and `pf/pm_parallax.txt`, not as an unsourced
  "+20 to +75".
- **Size null (found while drafting the entry).** The first version quoted only the null against all quality-passing
  sources (3.0 expected). Because stage 2 left only compact sources, the fair null restricts the comparison to r50 <=
  0.17": 7.6 expected overall and 5.0 for tier A. A Poisson tail first made tier A look insignificant (P 0.07); the
  exact tail is 0.0035. Section 1 now gives both nulls with exact tails.
- **Mechanism (found while drafting the entry).** "[OIII] boosts F129 and Halpha boosts F158, with nothing in F184"
  holds only at z 1.40-1.55. Corrected from `pf/contam_lines.txt` (`tools/pf_contam_lines.py`).
