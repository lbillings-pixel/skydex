# Pre-registration: search for cold companions to Vega at 3–10 arcmin in Roman program 1085

Fixed on 2026-12-12, before any colour or dropout selection was run on real sources. Changes after this commit are
logged in §9 with the reason and whether any candidate had been seen.

**What had been seen before this commit:**
- Two F146 preview PNGs (wfi10, wfi11 of r0108503019001010001).
- The pixels of one F146 `_cal` (wfi10, same visit), used only for the spike position angles.
- Catalogue-level statistics: depth, leave-one-out recovery, single-detection counts and detection position-angle
  histograms.
- No list of individual sources was printed or inspected.

## 1. Data
- **Products:** pipeline L4 `_cat.parquet` catalogues (romancal 1.2.0) of program 1085, all three filters, for every
  exposure × detector whose footprint comes within 15′ of Vega. These are already in `data/cats` (`tools/fetch_cats.py`).
- **Positions:** detector footprints are the `s_region` polygons in `outputs/phaseA/footprints.csv`. Vega is at
  279.236663, +38.785830 (epoch 2026.93).
- **Re-listing:** program 1085 is re-listed before Phase E. If new exposures (for example prism or a second epoch)
  appear, they are reported. They enter only through an amendment in §9.

## 2. Zones
- **Primary:** 3′ ≤ r < 10′ (1,380–4,600 au). CatWISE has no usable sources here (Phase B2).
- **Control:** 10′ ≤ r < 15′ (4,600–6,900 au), where CatWISE is present.
  - The selection is run identically here.
  - Every control object is checked against CatWISE2020 (2″ around its Roman position shifted back to epoch 2015.4
    with Vega's proper motion, and also unshifted).
  - The result estimates the rate of contaminants per arcmin² and tests the confirmation ladder.
- **Not searched:** r < 3′ (catalogue-level recovery fails, Phase B4).
- **Mask:** any position within 2.0″ (perpendicular distance) of the 12 spike rays at PA 8.0, 42.5, 67.9, 101.9,
  126.5, 163.5, 187.8, 222.5, 247.7, 281.7, 306.3 and 343.5° is excluded, and the masked area is subtracted.

## 3. Grouping
- **Linking:** detections of each filter are put in the tangent plane at Vega and linked across exposures
  (friends-of-friends, 0.25″). This is the same code as `tools/pilot_recovery.py`.
- **Group properties:**
  - **Position:** the median of member positions (`ra_psf`/`dec_psf`, falling back to `ra`/`dec`).
  - **Magnitude:** the median PSF AB (31.4 − 2.5 log10 nJy).
  - **ncov:** the number of covering exposure × detectors of that filter.
  - **ndet:** the number of distinct exposures with a member.
  - **nvega:** the number of distinct detectors that held Vega in the member exposures.

## 4. Selection (all must hold)
| # | criterion |
|---|---|
| S1 | F146 group with ndet ≥ 3, ndet / ncov ≥ 0.5, nvega ≥ 2 |
| S2 | point-like: `is_extended` false in ≥ 50% of members, and median `psf_flags` = 0 |
| S3 | 3′ ≤ r < 15′ and outside the spike mask |
| S4 | F146 median ≤ 23.3 (**primary list**). 23.3 < F146 ≤ 24.5 is a **secondary list**: reported, with weaker colour evidence |
| S5 | F087: no F087 detection within 0.4″ in any covering F087 exposure (ncov_F087 ≥ 8), or median F087 − F146 ≥ 2.0 |
| S6 | F062: no F062 detection within 0.4″ in any covering F062 exposure (ncov_F062 ≥ 8), or median F062 − F146 ≥ 3.0 |

- **Thresholds:** fixed here from the SpeX standard colours (T5–T9: F087 − F129 = 2.6–3.3) and the depths of
  Phase B4. They are not tuned afterwards.
- **Sensitivity check:** S5 at 1.5 and 2.5 is reported, labelled as such.

## 5. Vetting of what passes (in order; each step's outcome is logged)
| # | check |
|---|---|
| V1 | Gaia DR3 (and DR4 if public) within 1″: a source with parallax significantly below 130 mas, or a proper motion inconsistent with Vega's, is background |
| V2 | **Pixel cutouts** of all covering exposures in the three filters, made after V1. Rejected if: on a ghost, persistence or bleed feature; within a bright star's own spikes or halo (r < 3× its FWHM-scaled spike length); or a blend. Each rejection reason is written before the next object is viewed |
| V3 | SIMBAD (cfa mirror; it returns Vega and Sirius as sanity checks) and VizieR within 3″ for any known object |

## 6. Confirmation ladder (for what survives V1–V3)
1. **Expected positions at earlier epochs:** p(t) = p(2026.93) − μ_Vega (t − 2026.93), with an allowance for orbital
   motion of 40 mas/yr × |Δt| (the circular speed at 1,380 au around 2.1 M_sun is 1.17 km/s = 32 mas/yr) plus 3σ
   astrometric error.
2. **Archives searched at both the expected and the stationary position:**
   - UHS DR2 J/K (WSA)
   - Pan-STARRS1 DR2 (z, y)
   - 2MASS
   - unWISE coadds and the unTimely epochs (W1/W2 images, even where CatWISE is empty)
   - Spitzer IRAC and JWST NIRCam images of Vega, if their footprints reach the object
3. **Verdicts:**
   - **Comoving:** detected at the expected position and excluded at the stationary one at > 5σ.
   - **Background:** detected at the stationary position.
   - **Unconfirmed:** no archival detection.

   Unconfirmed objects are reported with the expected contaminant count from the control annulus. They are not
   called companions.

## 7. Completeness and limits
- **Per-object completeness:** p_det(m, r, on Vega's detector) is the single-exposure recovery from the leave-one-out
  method (`pilot_recovery.py` tables, regenerated in Phase D with the same code). The probability of passing S1 at
  each position follows from the binomial over that position's covering exposures (ndet ≥ 3, ≥ 50%, ≥ 2 Vega
  placements), averaged over position in each separation ring.
- **Colour completeness:** S5/S6 completeness for a T5–Y object is the probability of no F087/F062 detection given its
  colour. For F087 − F146 = 2.0 at the faintest S4 magnitude it is computed from the F087 recovery; Y dwarfs are
  taken as redder.
- **Mass limits:** the F146 at which completeness is 50% and 90%, per ring (3–5, 5–7.5, 7.5–10′). It is converted to
  Teff and mass with `tools/masslim.py` for ATMO 2020 (CEQ, NEQ weak, NEQ strong) and Sonora Bobcat at 0.45 and
  0.70 Gyr.
- **The F146 − J colour (1.77) is an assumption for Y dwarfs;** a ±0.3 mag shift is shown.

## 8. What will be reported
- Counts after each step in both zones.
- The control-annulus CatWISE check.
- The primary and secondary lists with every vetting outcome.
- Completeness and mass limits against separation.
- A statement of what is ruled out: for example, no companion above X M_Jup at 1,380–4,600 au in the unmasked
  fraction f of the zone.

Nothing is published without the user's go-ahead.

## 9. Amendments
| date | change | reason | candidates seen before? |
|---|---|---|---|
| 2026-12-12 | Amendment 1, below; it replaces §2, §4 S2, S5 and S6, §6 and §7 where they conflict | advisor review of the first version, and the development checks `tools/dev_checks.py` and `tools/colour_rule.py` (outputs in `outputs/phaseB/dev_*`, `colour_rule*`, `chance_veto_groups.csv`, `model_colours*`), none of which computes a colour of a real source | no: no colour or dropout selection had been run on real sources, and no individual source was listed |

### Amendment 1 (2026-12-12)

**A1. Order of work.**
- The selection runs first on the control annulus 10–15′ only, as a development set; 3–10′ stays closed.
- Control survivors are counted and checked against CatWISE2020.
- One threshold revision is allowed, based on control-annulus data only, and is logged here. The selection is then
  frozen in a commit, and only after that commit is 3–10′ opened.

**A2. Strata.** Three zones, each with its own completeness and its own contaminant expectation:
- **3–5′:** every exposure is on Vega's detector.
- **5–10′:** both primary zones are WISE-blind.
- **10–15′:** the control.

The 3–5′ expectation is scaled from 10–15′ by area and flagged as uncertain, because the control does not represent
Vega's detector.

**A3. Rule for survivors.**
- "No companion above X M_Jup" is stated for a stratum only if it has zero unconfirmed survivors.
- Otherwise the stratum's report is:
  - its survivors;
  - its expected contaminant count (control-annulus survivors per unmasked arcmin² × the stratum's unmasked area);
  - the Poisson probability of seeing at least the observed number;
  - limits stated as "no companion above X M_Jup except possibly the listed objects".

**A4. Masks.**
- **Vega's spike rays:** the 2″ mask is kept. `dev_checks` (b) found no excess of S1 or S1+S2 groups within 5″ of them
  at 3–15′, so it costs little.
- **New mask M2:** everything within 10″ of a Gaia DR3 star with G < 14. Groups within 1″ of those stars' spike rays
  at 2–10″ are in excess: 213 against about 105 expected for G 12–14. No excess was found at 10–30″.

**A5. S2 for saturated sources.** For F146 < 16.5 the `psf_flags` condition is dropped. Gaia stars at F146 14–16 pass
S1+S2 at only 18–24% because of saturation flags, and T6 and earlier dwarfs at Vega's distance are that bright. Such
objects are checked in V2.

**A6. S5 and S6 replaced.**
- **Vetoing detection:** an F087 (F062) group with ndet ≥ 2 within 0.4″.
  - With any single detection counting, a random point is vetoed 16–18% of the time per filter at 3–5′, 4% at 5–10′
    and 3% at 10–15′.
  - With ndet ≥ 2 it is 0.5–1.3% (`chance_veto_groups.csv`).
- **S5:** no vetoing F087 group, with ncov_F087 ≥ 8; or (F087 group median − F146 median) ≥ cut087(F146) from
  `outputs/phaseB/colour_rule.csv`.
  - cut087 = min(2.0, c_min − 0.3), where c_min is the bluest F087 − F146 any model (ATMO CEQ/NEQ weak/NEQ strong
    colours; ATMO and Bobcat tracks; 0.40/0.45/0.70 Gyr) predicts at the Teff that F146 implies at 7.68 pc.
  - It is 2.0 to F146 = 21.75 and falls to 1.42 at 23.25 and 0.77 at 24.5.
  - Why: ATMO spectra put F087 − F146 below 2 for Teff ≲ 380 K (1.5–1.9 at 350 K). The fixed 2.0 cut would have
    rejected the coldest objects at the faint limit.
- **S6:** no vetoing F062 group with ncov_F062 ≥ 8, or F062 − F146 ≥ 3.0. Models predict ≥ 5 for 300–1000 K, so 3.0
  is unchanged.

**A7. Completeness.**
- **Sample:** the leave-one-out recovery uses only groups that pass S2.
- **Chance veto:** the loss is included per stratum from `chance_veto_groups.csv` (ndet ≥ 2).
- **Colour:** S5/S6 completeness uses the per-Teff model colours.
- **Mass limits:** reported both with F146 − J = 1.77 (empirical late T) and with the model value at each Teff
  (2.0–2.2 for 350–600 K, `model_colours.csv`). The model value gives slightly higher masses.

**A8. Reach of the confirmation ladder (written down before vetting).**

| survey | depth | reaches F146 at Vega's distance |
|---|---|---|
| UHS J | about 19.6 (Vega) | ≲ 21.4 |
| 2MASS J | 16.5 | ≲ 18.3 |
| PS1 y | about 21.4 AB | late T: F146 ≲ 19.5–20 |

- **Usability check:** whether UHS, PS1, 2MASS and unWISE images can be used inside 3–10′ is tested on positive
  controls before any survivor is vetted.
  - The positive controls are the three Gaia DR3 stars with proper motion > 100 mas/yr within 16′, plus Gaia stars of
    matching magnitude in each stratum.
  - Their archival positions must reproduce their Gaia motion.
- **Chance matches:** archival positions are also checked at 5 offset positions per survivor, at ±(PM_Vega × Δt)
  rotated by 90° and 180°, as a control for chance coincidences.
- **Below the reach:** fainter than F146 ≈ 21.4, no existing archive can confirm. Only a later epoch (Roman, JWST,
  large ground telescopes) or the prism exposures of this program (not public on 2026-12-12) could. Such survivors
  are reported as unconfirmed under A3.

**A9. Vetting is done blind to zone.** Pixel cutouts of control-annulus and primary-zone survivors are vetted
together, in a shuffled order, with the separation hidden. V2's rejection reasons are written per object before the
next object is shown, and are taken from a fixed list:
- persistence (matches a bright source's position in an earlier exposure on the same detector);
- optical ghost (moves with Vega's detector position);
- bleed or saturation feature;
- within 10″ of a G < 14 star;
- a blend that the PSF fit cannot separate;
- extended in the stack.

### Amendment 2 (2026-12-12): set from the control annulus (A1's one revision); freezes the selection

Before this amendment the full selection was run on the control annulus 10–15′ only (commit 21809c4,
`outputs/phaseD/`). The primary zone 3–10′ has not been through the colour stage. Its only quantities computed so
far are colour-free parent counts (`outputs/phaseD/parent_counts.csv`) and unWISE noise at random positions. The
advisor's second review asked for the changes below.

**What the control annulus showed:**
- 0 bright-tier, 14 faint-tier and 372 secondary-tier survivors.
- All 14 faint-tier survivors have F146 = 22.25–23.26. That is beyond the archive ladder's reach (21.4).
- None of them is in CatWISE2020.
- unWISE W2 forced photometry excludes 13 of the 14 as cold companions; see B2 below.

**B1. Tiers.** S4 is split:
- **Bright:** F146 ≤ 22.0. That is 4.5–5.0 M_Jup at 0.45 Gyr and 5.8–6.4 at 0.70 Gyr, Teff 375–400 K
  (`masslim.txt`).
- **Faint:** 22.0 < F146 ≤ 23.3.
- **Secondary:** 23.3 < F146 ≤ 24.5.

The secondary tier is reported as counts, the excess test of B3 and W2 verdict counts only. No pixel vetting:
366 of its 372 control survivors pass S5 only because F087 cannot reach the cut at that F146.

**B2. New vetting step V0, before V1: unWISE W2 forced photometry** (`tools/unwise_forced.py`; neo7 full-depth
tiles 2787p393 and 2785p378, sha256 in the manifest).
- **The fit:** a Gaussian PSF at the target, a plane, and every neighbour within 25″. The neighbours are Roman F146
  groups with ndet ≥ 3 and F146 < 21, plus the remaining CatWISE sources.
- **Where:** the target is the position a comoving object had at 2015.5. Neighbours within 2″ of that position or of
  the Roman position are left out.
- **Calibration:** the zero-point scale comes from CatWISE stars at 15–25′.
- **Positive control:** 98–99% of CatWISE W2 14.5–15.5 sources at 10–25′ are detected above 3σ, with 0.066 mag
  scatter.
- **Predicted W2:** the faintest W2, at Vega's distance, among the empirical T8–Y dwarfs within 0.75 mag in F146.
- **Rule:** **excluded** if (flux − predicted flux) is below the local 2nd percentile of the noise. The local noise
  is measured from 200 fits at random positions 20–90″ away, because Vega's W2 halo and spikes make the noise vary.
  A real companion is excluded with about 2% probability; anything else is **consistent**.
- **Where it can exclude a faint-tier object** (predicted W2 15.33): 7% of the area at 3–5′, 39% at 5–7.5′, 89% at
  7.5–10′ and 93–97% at 10–15′ (`unwise_depthmap.csv`). Elsewhere faint-tier survivors stay **unconfirmed**.

**B3. Excess test, replacing A3's area scaling.**
- **The test:** for each tier and primary stratum z (3–5′, 5–10′), the colour-stage survivor count N_z, before V0, is
  tested against the control count N_c with the conditional binomial:
  P(X ≥ N_z), where X ~ Bin(N_z + N_c, p) and p = P_z / (P_z + P_c).
  - P is the colour-free parent count of that tier.
  - Parent counts:

    | tier | 3–5′ | 5–10′ | 10–15′ |
    |---|---|---|---|
    | bright | 521 | 3262 | 5575 |
    | faint | 238 | 1473 | 2574 |
    | secondary | 258 | 1292 | 2203 |

  - An excess is reported if P < 0.01. There are six tests, which is stated alongside.
- **Why parent counts rather than area:** in the control, the survival fraction does not vary detectably with radius
  (faint: 0.0068 at 10–12.5′, 0.0043 at 12.5–15′) or with F087 coverage (0.0062, 0.0060, 0.0041).
  - For the secondary tier it falls with coverage, from 0.21 at 8–15 exposures to 0.16 at 16 or more.
  - The primary zone has more F087 coverage, so this scaling, if anything, overestimates the expected contaminants.
- **After V0:** the expected number of contaminants surviving V0 is the parent-scaled count × (1 − the fraction of
  the ring where V0 can exclude). It is reported as a description only.
- **A3 still applies to the objects that survive V0:** a stratum's limit is stated as clean only if it has zero
  unconfirmed survivors.

**B4. The freeze covers every input.**
- `docs/freeze_manifest.sha256` lists the sha256 of the code (line endings normalised), the Phase B tables, the Gaia
  and CatWISE extracts, the group files and the unWISE tiles.
- `tools/run_selection.py --zone primary` checks both that file and its own text against the commit named by
  `--frozen`, and refuses to run if anything differs.
- S2 is worded as it is coded: `is_extended` is true in fewer than half the members (frac_ext < 0.5).

**B5. Before any limit is stated (Phase E):**
- **S5 completeness by Monte Carlo** for objects whose F087 is near the detection limit.
  - The input is the F087 recovery curve and the scatter of detected members.
  - Such objects form ndet ≥ 2 groups with a median biased bright, and can fail cut087.
  - The 0.3 mag margin stays until this is measured.
- **S2 completeness for faint point sources:** the S2 fail fraction against F146 for control groups with
  ndet/ncov ≥ 0.9.
- **The W2 test's 2% false-exclusion rate** enters completeness.

### Amendment 3 (2026-12-12): checks after the freeze; documentation only, the primary zone is still unopened

The advisor's third review asked for these checks, all on control or synthetic data, in new files
(`tools/v0_checks.py`, `tools/s5_mc.py`). None of them changes code or input in the freeze manifest, so freeze
commit 462e0f3 stands.

**C1. Is V0's predicted W2 conservative?** (`v0_checks.txt` (a))
- Model W2 at Vega's distance was computed for ATMO 2020 CEQ, NEQ weak and NEQ strong and for Bobcat, at 0.40–0.70
  Gyr, with both the model's own F146 − J and 1.77. The faintest model value is 15.02–15.36.
- It is brighter than V0's empirical faintest prediction for F146 ≤ 23.1: by about 1.0 mag at 22.0–22.4 and by 0.02–0.18
  mag at 22.5–23.1.
- At 23.2–23.3 it is 0.01–0.03 mag fainter, a flux difference of at most 3%. This is accepted and stated, not changed.

**C2. V0's false-exclusion rate.**
- Real CatWISE sources of W2 15.0–16.1 at 10–25′, with their catalogue W2 as the prediction: 2.5–2.8%
  (`v0_catwise_false_excl.csv`).
- Injected PSFs at W2 15.33 and 16.09: 0.7–3.3% per ring, from 3′ to 15′.
  - Measured flux / true flux is 0.98–1.01.
  - The rate does not change between 200 and 400 local fits (`v0_injection.csv`).
- **Completeness therefore uses 3%,** not the 2% stated in B2.

**C3. S5/S6 completeness, end to end** (`s5_mc.csv`).
- **Method:** synthetic cold companions at random positions in each stratum, with the bluest or the median model
  colour. F087/F062 members are drawn from the leave-one-out recovery curves, with the measured within-group scatter,
  and passed through the S5/S6 rule; the chance veto is included.
- **Pass rates:** 97–99% at F146 16–23.25 in every stratum (lowest: 96.8% at 5–10′, F146 23.25, bluest colour). The
  bias toward bright medians near the F087 limit costs at most about 2%.
- **What this shows:** the colour stage does not reject the bright tier wholesale, so the 0 bright-tier control
  survivors are not a pipeline artefact.

**C4. S2 fail fraction** (`s2_fail.csv`).
- **Gaia point sources:** 2–5% at F146 17–21 and 12.5% at 21–22 (2 of 16).
- **All groups:** 26–38% at 21–23, an upper bound for point sources because galaxies dominate faint groups.
- **Saturated sources:** at F146 < 16 nearly all fail S2 because they are marked extended. 100% at 14–15 and 40% at
  15–16.
  - The search therefore does not cover objects with F146 < 16: Teff ≳ 950 K, roughly > 25 M_Jup at 0.45 Gyr. These are
    above the planetary-mass range of this search, and that is stated as a limitation.
- **Phase E completeness uses:**
  - the Gaia-based fail fraction where n ≥ 50 (F146 ≤ 21);
  - for 21–23.3, a range bounded by the Gaia-based value (lower) and the all-groups fraction (upper).

**C5. Correction to B2.** For faint-tier objects at F146 22.0–22.5 (predicted W2 16.09), V0 can exclude a companion in
3% of the area at 3–5′, 27% at 5–7.5′ and 60% at 7.5–10′ (`unwise_depthmap.csv`, column f_thr_gt_16p09).

### Amendment 4 (2026-12-12): the Spitzer IRAC rung of the ladder, written before any IRAC photometry

**State before this amendment:**
- V0–V2 are done. The primary-zone survivors are V01, V02 and V03; the control survivor is V05. V04 was rejected as
  extended (`outputs/phaseD/vetting/verdicts.md`).
- The archive has 21 IRAC ch2 post-BCD mosaics (`maic`/`mcov`, 2004–2016; sha256 in
  `data/spitzer/SHA256SUMS_mos`).
- `tools/irac_geom.py`, which computes coverage only, shows coverage at V01's comoving position in 10 mosaics. V02,
  V03 and V05 have none, so they stay unconfirmed: no archive reaches them.
- Janson et al. 2015 analysed these Vega data only at 12–45″, so V01's position (3.2′) was never searched.

**Rule** (`tools/irac_check.py`):
- **Photometry:** aperture radius 2.4″ on the mosaics, background as the median in a 6–12″ annulus, ch2 aperture
  correction 1.23. The zero point is 179.7 Jy, with the mosaics in MJy/sr and 0.6″ pixels.
- **Positions:**
  - At each mosaic epoch t, the comoving position is the Roman position − μ_Vega (2026.93 − t); the stationary position
    is the Roman position.
  - Only mosaics with ≥ 10 frames at the position are used.
  - The epochs are combined into an inverse-variance weighted mean, with per-epoch σ from the noise below.
- **Noise:** 300 offsets (15–60″) are drawn once, the same set for every epoch. Each is applied to the comoving
  positions and combined in the same way, which gives the empirical distribution of the combined flux of blank
  positions. Offsets landing within 3″ of a Roman F146 < 21 source are redrawn.
- **Prediction:** a cold companion with V01's F146 would have [4.5] = W2_pred + 0.2 = 15.53, using V0's faintest
  empirical W2 (15.33) and a 0.2 mag allowance for [4.5] − W2.
- **Verdicts:**
  - **Excluded:** (combined comoving flux − predicted flux) is below the 2nd percentile of the blank distribution.
  - **Comoving:** detected at the comoving positions at > 5σ, and at the stationary position at < 3σ in the epochs
    where the two are more than 2″ apart.
  - **Background:** detected at the stationary position at > 5σ.
  - **Unconfirmed:** none of the above.
- **Controls:**
  - **Injection:** Gaussian PSFs at [4.5] = 15.53 are injected at the comoving positions, with total flux scaled so
    their aperture flux matches a real PSF. They must come out as not excluded.
  - **Motion:** Gaia stars with PM > 100 mas/yr (or the highest available, ≥ 30) inside the mosaics must give a higher
    combined S/N at their PM-propagated positions than at positions fixed at their 2026.93 places.

### Amendment 5 (2026-12-12): post-hoc checks after review
E1 and E4 were logged here before they were run. E2 and E3 record checks already made when they were written.

**E1. V04.** V04 was rejected at V2 as extended, but `tools/vet_shape.py`, the shape metric behind that rejection, was
written after V04 had been viewed, and its neighbour 0.8″ away could inflate FWHM and psf_gof.
- V04 is therefore also run through the amendment 4 IRAC rule. It has ≥ 10 frames at its comoving position in 7
  mosaics.
- The predicted W2 for V04 and V01 is now read from `unwise_survivors_primary.csv` (W2_pred_faintest) instead of a
  hard-coded value. The value is the same for V01 (15.33).
- If IRAC excludes V04, the V2 outcome stands with an independent reason. If IRAC leaves it unconfirmed, V04 is listed
  with V02 and V03 as "unconfirmed, possibly extended".

**E2. V01's IRAC epoch AOR 46504960 (2012.87).**
- Both of V01's apertures lie on a diffuse stray-light streak from Vega, at the mosaic edge (12 frames;
  `outputs/phaseD/irac_V01_epochs.png`).
- Leaving that epoch out, the combined comoving flux is −0.1 µJy, with a median of −5.3 µJy over epochs, against
  110 µJy predicted.
- The verdict is unchanged. Both numbers are reported.

**E3. Gaia completeness check.** Gaia sources with an astrometric solution inside the effective area pass S1+S2 at
0.98 in every ring for G 16–21 (`gaia_completeness*.csv`). The lower rates in `dev_gaia_selection.csv` came from a
sample without those two restrictions; the two filters were applied together, so their separate effects are not
known. Gaia stars test only F146 ≲ 19.6.

**E4. Forced aperture colours of V02 and V03 (logged before running).** V02 passed S5 on its F087 PSF magnitude
(28.5, S/N 0.2), though a catalogue source sits within 0.4″ in 14 of 15 F087 exposures with failed-fit flags; its
Kron colour, Kron F087 − Kron F146, is 1.30, below the cut.
- **Measurement:** `tools/forced_ap.py`.
  - In every covering F146, F087 and F062 exposure: the same circular aperture (radius 3 px), a local sky annulus,
    and the noise from blank apertures in the same strip.
  - Calibration per exposure: catalogue PSF magnitudes of unsaturated point sources nearby, measured in the same
    aperture.
  - Combination: inverse-variance mean per filter.
  - Positive control: V05, whose F087 PSF magnitude is 24.29.
  - Neighbours: any F146 or F087 group within 1.5″ is listed.
- **Rule:**
  - If the aperture F087 − F146 is < 1.5 at ≥ 2σ, the object is reported as "unconfirmed; F087 colour bluer than any
    model, probably background".
  - If F062 is detected at ≥ 3σ with F062 − F146 < 4, it is reported as "probably background".
  - Otherwise the object stays unconfirmed.
  - The frozen selection is not changed.
- **Result** (`outputs/phaseD/forced_ap.txt`; positive control V05, F087 24.38 forced against 24.29 from the catalogue):
  - **V02:** F087 − F146 = 1.04 ± 0.08 (2σ red bound 1.25), so it is "unconfirmed; F087 colour bluer than any model,
    probably background". F062 is detected at 2.8σ (F062 − F146 = 2.7), below the 3σ rule. No neighbour lies within
    1.5″.
  - **V03:** F087 − F146 = 1.90 ± 0.12; F062 is detected at 1.5σ. V03 stays unconfirmed.
