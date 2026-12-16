# Pre-registration: independent GALAH re-test of the Track A1 rare-earth Ap stars of `bps-cs-22959-0126-and-ree-ap-r2-survey`

Written 2026-12-15 before any GALAH spectrum of a target was downloaded or read. The GALAH DR4 allspec catalogue (and
the targets' catalogue parameters in it) may be read to build ensembles; no line is measured before the stage-1 gate
below passes. Machine-readable rules: `RULES_B.json` (sha256 in the commit message).

## What is tested
Skydex entry `bps-cs-22959-0126-and-ree-ap-r2-survey` (PR #1694, @woshuajolk, 2026-12-15) reports 11 "previously
uncatalogued" rare-earth-strong Ap stars in GALAH DR4 ("Track A1"), led by BPS CS 22959-0126, "confirmed cool roAp /
Przybylski-analog", with the "strongest rare-earth spectrum in the 104-star GALAH DR4 sample", exceeding the known
roAp HD 69013. Its main null test shifts the star's own spectrum 100 times; it shows the lines are present, not that
they are unusual for an Ap star. Tracks A2 (APOGEE Ce III) and B (r-II/CEMP), the UVES spectra and the TESS
pulsation analysis are not re-tested here except as stated in "Optional".

## Method: frozen, not re-tuned
Exactly the A3 rules of run `galah-przybylski-analogs-retest`, published as Skydex follow-ups
`galah-dr4-four-przybylski-star-analogs/independent-galah-retest` and `galah-dr4-seven-.../independent-galah-retest`
(#1769): the same features, windows, residual shift, three continua (C1_p90, C2_p80, C3_lin), matched 30-star narrow
and 100-star broad ensembles from the same pool rules, the same line rule (z >= 5 narrow and broad, 99.5th percentile,
centroid within 0.15 A), the same star rule, the same fixed reference set (Renson 19140 = HD 69013, Renson 28270,
Renson 14110, Renson 45500 = HD 161459), the same "extreme" test and labels, and the same stage-1 gate (HD 69013
reproduced under all three continua; null stars reproduced under any continuum <= 1%). The only changes are the
targets (the 11 Track A1 GALAH sobject_ids from the entry's `catalog.csv`) and the absence of claimed twins (this entry
names none); the code is copied unchanged except two guards for a missing twin. The pool excludes the 11 targets, so
control ensembles can differ slightly from run A3's; stage 1 is therefore re-run and must pass again.

## Pre-registered outcomes and wording
Per star (as in #1769): **robust** (reproduced under all three continua), **partial** (1-2), **not reproduced** (0;
worded "not reproduced by our rule": the entry gives raw EWs, not excesses over normal stars, so the #1769
sensitivity label cannot be applied). Label for reproduced stars: **analog_extreme**
(extreme under all three continua), **comparable_to_strong_REE_Ap** (under none), **mixed** (otherwise).

Claim wording, chosen by outcome:
1. Flagship analog_extreme: "BPS CS 22959-0126 passes the independent extreme test (stronger than every REE-strong
   catalogued Ap reference star in Nd III 5852 and a Pr III line under all three continua): an independent
   confirmation of an exceptional REE spectrum."
2. Flagship reproduced but not extreme: "The REE excess of BPS CS 22959-0126 is confirmed independently, but it is
   not stronger than the REE-strong catalogued Ap stars in GALAH by our test: the 'strongest' / 'Przybylski analog'
   wording is not supported." Plus, line by line, in which REE features its excess exceeds HD 69013's (reported per
   continuum, see below).
3. Flagship not reproduced: "Not reproduced by an independent test."
4. For the 11: "REE excess reproduced robustly in N of 11 (partial in M)", with each star's label.

Also reported for every target (not gating): the per-feature excess minus the maximum reference excess, per
continuum; for the flagship, its excess minus HD 69013's for each REE feature, per continuum ("exceeds HD 69013 in k of
8 REE features under all three continua"); K1 repeats; K2 binarity flags (Gaia DR3); Ba II and O I z.

## "Previously uncatalogued"
A full live prior-claim check (separate agent) for all 11 across aliases: SIMBAD, Renson III/260, LAMOST CP lists,
Balona 2022 and Holdsworth roAp lists, GALAH DR3 (J/MNRAS/506/150) abundances with their flags, Skydex, arXiv, Zenodo.
Wording: a star is "already published as REE-rich" if GALAH DR3 gives [Eu/Fe], [Nd/Fe], [La/Fe] or [Ce/Fe] >= +1.0
with flag 0, or any catalogue lists it as Ap/CP/roAp; otherwise "no earlier REE or Ap record found".

## Optional (only if MAST answers; else "not checked")
Independent TESS check of the 129.1738 d^-1 signal of BPS CS 22959-0126: Lomb-Scargle of each public 200-s
light curve (TESS-SPOC or QLP FFI products), 50-300 d^-1; detected in a sector if the highest peak within +-0.05 d^-1
of 129.1738 has amplitude S/N >= 4 against the median amplitude in +-5 d^-1 (peak excluded). Positive control: the
same procedure on HD 69013 at 125.195 d^-1 where 200-s data exist. Null: the same window at 10 random frequencies in
50-300 d^-1 per sector (rate of S/N >= 4 reported).

## Stop rules
Stage-1 gate fails: stop, no target read, note to the operator. Any later deviation: amendment logged here first.

## Amendments
**B1 (2026-12-15 22:03 UTC (commit time; first written as "~22:15" by mistake), after build_sets.py, before any target spectrum was downloaded or read).** Gap in the
rules: TYC 5607-741-1's narrow ensemble has 14 stars after the one widening (RULES require >= 15; the rules define
what happens to a control below the minimum, A1 "not measurable", but not to a target). Fixed now: a target with
< 15 narrow stars after widening is still measured with the same rules and reported, but it is labelled "ensemble
below minimum" and is not counted in "N of 11"; the summary states N of 10 measurable plus this star separately.
Also noted: the stage-1 control ensembles are rebuilt with the 11 new targets excluded from the pool, so stage 1 is
re-run (pre-registered); TYC 6808-1379-1 (16 narrow, 92 broad) and HD 161707 (16) are above the minimum.

**B2 (2026-12-15 22:05 UTC (commit cb96378b; first written as "22:10" by mistake), before any TESS pixel or light curve was downloaded or read; only the TESScut sector
list was read).** MAST answers, so the optional TESS check runs, made more independent than written above: instead of
the QLP/SPOC light curves the entry used, our own aperture photometry from TESScut cutouts of the SPOC-calibrated FFIs.
- Sectors: every 200-s sector TESScut lists for the star: 66, 67, 93, 94, 101, 102, 103, 104 (the entry used seven;
  S102 is not among them; S13 is 30-min and not used). Positive control HD 69013 (Renson 19140): sectors 61, 88, 111.
- Cutout 15 x 15 px. Cadences with QUALITY != 0 or non-finite flux dropped. Background per cadence = median of the
  pixels whose time-median flux is below the cutout's 30th percentile. Aperture = 3 x 3 px centred on the pixel holding
  the star's Gaia DR3 position (cutout WCS). Detrend: divide by a 0.5-d running median; clip 5 sigma once.
- Amplitude spectrum: Lomb-Scargle amplitude, 50-300 d^-1, step 0.002 d^-1. Detection per sector exactly as written
  above (peak within +-0.05 d^-1 of 129.1738, S/N >= 4 against the median amplitude in +-5 d^-1, +-0.1 d^-1 around the
  peak excluded). Null: 10 random frequencies per sector in 50-300 d^-1, avoiding +-1 d^-1 around 129.17 and 125.20.
- Localisation (added): for each sector with a detection, the same amplitude at the detected frequency for every
  single pixel's light curve; the signal is "on the star" if the highest-amplitude pixel lies within 1 px of the
  star's pixel. Gaia DR3 neighbours with G < 16 within 60" are listed (reported only).
- Verdict: "pulsation reproduced in our own photometry" if detected in >= 4 of the 8 sectors, on the star, and HD
  69013 detected in >= 1 of its sectors; "not reproduced" if detected in <= 1 sector while HD 69013 is detected;
  "uninformative" otherwise (including HD 69013 not detected).
- Not tested: whether the true frequency is 129.17 d^-1 or its super-Nyquist alias 302.82 d^-1 (the entry's
  barycentric test is not repeated).

**B3 (2026-12-15 ~22:10 UTC, after the cutouts were downloaded and inspected for star position and flux level, before
any light curve or amplitude spectrum was computed).** The S102 cutout holds no usable flux: every pixel's median is
0.2-0.6 e-/s (other sectors: star pixel 286-381 e-/s), i.e. the calibrated FFI pixels are empty there. Rule added: a
sector whose cutout median flux is below 1 e-/s is reported as "no usable flux" and not measured; the 4-of-8 threshold
becomes 4 of the measurable sectors (7). Code fix (no rule change): detrend() ignores cadences whose running median is
<= 0. The S111 cutout of HD 69013 is short (2,945 cadences) but measured as is.

**B4 (2026-12-15 ~23:45 UTC, after stage 2; description only, no rule or code change).** The "Method" paragraph above describes
the line rule as "z >= 5 narrow and broad, 99.5th percentile, centroid within 0.15 A". The frozen A3 rule
(RULES_B.json `star_reproduced_A3`, i.e. the A2 line rule, as used in #1769) has no 99.5th-percentile condition:
z >= 5 against the narrow ensemble, z >= 5 against the broad ensemble, and the centroid test. The code applied the
RULES_B.json rule throughout; the sentence above was a mis-description.
