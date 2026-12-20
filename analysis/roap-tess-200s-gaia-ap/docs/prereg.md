# Pre-registration: roAp stars among Gaia-selected Ap candidates in 200-s TESS data

Written before any light curve of a target was downloaded or read. Seen beforehand: target and sector lists, published spectral types (types.py),
Gaia photometry and spectra, and all results of our earlier search of Renson Ap stars (Skydex roap-tess-200s-renson), whose pipeline is reused unchanged.

## Question
Which Gaia-selected Ap star candidates outside the Renson & Manfroid (2009) catalogue, with 200-s full-frame data (sectors 56-111) and no
2-min or 20-s TESS data, show rapid pulsation?

## Sample (frozen: types.json, 264 stars)
Gaia DR4 variability class ACV, CP or SXARI; G < 13; not in Renson (10 arcsec), not in the LAMOST DR4 magnetic-star list (5 arcsec); no TESS 2-min or 20-s
target within 15 arcsec; BP-RP 0.17-0.5; 5200 A depression index more than 10 mmag above the locus of normal stars, from Gaia DR3 XP spectra; Gaia
temperature below 8800 K or missing. SIMBAD answered for all 264: 17 have a peculiar (Ap/Bp-like) type, 4 Am, 155 an ordinary type, 88 none. None is in our list
of 892 known roAp and roAp-like stars. The sample is photometric: normal stars scatter by 5.9 mmag in the index, so some targets are not Ap stars.

## Search and gates
search.py and classify.py as used for the Renson stars, cuts unchanged: a peak at 60-216 /d with summed-power p < 1e-8; repeat without the best sector
p < 1e-3 (class A); one sector or no repeat is class B, reported but not claimed; the same rejections (instrumental, combinations, below 80 /d with stronger slow
pulsation).
1. Positive control: the same code on the same archive recovered 28 of 32 testable known roAp stars on 2026-12-20. Repeated here on 10 of those control
   stars, downloaded again (the 10 lowest TIC numbers among the testable controls, latest 2 sectors each): at least 6 of 10 recovered within 0.1 /d.
2. Null: target fluxes permuted, 2 seeds: at most 1 detection per pass.
3. Completeness: one injected sine of 40, 80 and 160 ppm per target.

## Extra rule for this sample (delta Scuti stars)
These stars lie in the delta Scuti strip and their Ap class is not secure. A class A peak is claimed only if it is at 100 /d or above, or if the star has no
significant peak at 10-60 /d. Others are listed as "fast pulsation, probably delta Scuti".

## Tests of every class A star (frozen)
- Own photometry from TESScut pixels in at least two sectors, repeat at p < 1e-3.
- Position rule: the combined signal position within 21 arcsec of the target, and no brighter or equally close Gaia source able to make the signal with a
  variation below 100%. Applied in code, with the outcome listed for every star and frequency before any draft. A star is claimed only if at least one of its
  frequencies passes.
- Alias: f and 432 - f are both stated unless the time stamps decide.
- Rotational side lobes and triplets: reported whatever the result, as exploratory.
- If a star has sectors not used by the search, its frequencies are predicted in a commit before those data are opened.

## How the Ap class is stated (fixed now)
- "Ap star": only with a published spectral type showing Si, Sr, Cr, Eu or p (SIMBAD, Skiff, LAMOST or GALAH, read for every class A star).
- Otherwise "photometric Ap candidate", with its index value, the 5.9 mmag scatter and any published ordinary type stated in the claim itself.
- A fast peak is not used as evidence for the Ap class.

## Prior claims
Full check for every class A star: Skydex with open PRs, SIMBAD references, VizieR, VSX, arXiv, Zenodo (including the magnetic-star lists 25099199 and
24984021), GitHub.

## Wording and outcomes, fixed now
- Passing everything, with a published peculiar type: "new candidate roAp star". Without one: "rapidly pulsating photometric Ap candidate".
- Already reported: "independent recovery".
- Nothing claimed: null result with the measured completeness. No page unless the limit on the roAp fraction is below the published 5.5%.
- "Confirmed" is not used.

## Amendments
A1 (after the target search, before any pixel data or any unsearched sector was opened): results/prediction.json lists, for five stars, sectors with no QLP file that
the search did not use. Prediction: each listed frequency is found within 0.05 /d in the combined power of those sectors (own pixel photometry) with p < 1e-3. Every outcome is
reported. A class A star that fails on all its frequencies is removed. HD 293920 (TIC 248996398) was searched in one sector only (class B); if its frequency is found in
sector 110, that counts as its second sector and it is treated as class A from then on. This upgrade rule was written after seeing the class B list. Pixel data: the two latest searched
sectors plus at most three unsearched ones per star, to limit the download. The search found 11 class A stars where 0.5-6 were expected.
A2 (after the prediction test of A1 was run and seen): four of the nine unsearched sectors contain no starlight (median flux of the star's 3x3 pixels below 10 e/s, against 13,000-27,000 e/s
in good sectors), because the star falls off the light-sensitive part of the detector: TIC 233611254 sectors 56 and 75, HD 293920 sector 110, TIC 363650701 sector 100. New rule for every star,
based on brightness only: a sector with median flux below 100 e/s is not an observation. Effect: TIC 363650701 has no unsearched data, so its prediction cannot be tested, and it is not
removed, although A1 read literally would remove it. HD 293920 stays class B and is not claimed. Unaffected: TIC 358406226 passes; TIC 233611254 passes on sector 74; HD 239278 (TIC 233273543)
fails in three good sectors and is removed.
A3 (after all detections; exploratory): followup.py lists further peaks, the alias test, the rotation period and side lobes. The first version of the alias test used a window of 0.03 /d, narrower than
the shift of the alias by the barycentric time stamps (up to 0.04 /d); it is now 0.1 /d, which changed the values little. The alias counts as decided only if the star's value lies in the range of one kind
of planted signal and outside the other. For TIC 82682307 and TIC 363650701 the value favours f by more than any planted signal does; their close extra peaks, which the planted single sines do not have, are the
likely but untested reason. Both count as undecided, and both frequencies are stated. (The commit message of the first A3 text blames the window alone; that was wrong.)
A4 (after red team r1; exploratory): the A3 alias test was miscalibrated, because its statistic depends on frequency and the planted sets were 4-30 /d away; the reason given in A3 for the
two undecided stars was wrong. alias2.py removes each star's frequencies per sector and plants the same amplitudes back at the same frequencies or at 432 minus them, 20 sets of each, with
the A3 decision rule. Result (results/alias2.json): f for all seven; for five the two planted ranges overlap, so the verdict is called weak. Both periods stay in the table.
A5 (after red team r1): the frozen offsets were measured from the median of planted signals, which differs from the star-image centroid by a few arcsec, and their errors were too small.
pos2.py measures from the star-image centroid and adds a per-axis error floor that gives reduced chi-square 1 for known roAp stars (gate 1 controls with the largest expected amplitude:
TESScut pixels of four stars, six sectors, downloaded for this). The 21-arcsec and rival rules were re-applied with that floor, with 3 arcsec and with twice the floor
(results/pos2.json). Every claimed frequency passes all three; no outcome changes. The claim still follows the frozen rules.
A6 (after red team r1): recall.py gives the recall with the repeat test of class A, besides single detections; the page now quotes the repeat-test recall. Text changes after r1: the claim
states that several stars may be non-roAp fast pulsators and that the lead has a 48-day orbit; the shuffled-data test is said not to test instrumental signals; Zenodo and GitHub name searches
are called weak; the VSX and Gaia DR3 classes of HD 65240 are quoted literally; the 0.54 /d steps of BD+35 4696 are attributed to its 3.71-day orbit; side-lobe chances are called biased low.
A7 (after final review r1; text only): the expected count "0.5-6" (first written in A1, with no script behind it) is no longer quoted on the page; Rolo et al. (2026) are credited for their
search of about 2,700 LAMOST Ap stars in the same 200-s images, which may have included TIC 82682307; the VSX type of HD 65240 is quoted on the page; BD+35 4696: one step of 0.54 /d and a
candidate orbit; details.md notes the unexplained positive alias-true values and the 132.30/132.28 /d frequency shared by two stars.
A8 (after final review r2; text only): the A7 commit also removed from the claim, without logging it, the published ordinary types and "(measured in our target selection)", against the
wording fixed above ("How the Ap class is stated"). Both are restored, and verify.py now checks them. details.md lists A7 and the further peaks of TIC 363650701 near 132.30 /d (followup.py).
A9 (after final review r3): the full text of Rolo et al. (2026, arXiv 2604.19255) was fetched and searched (rolo_search.py): none of the seven stars and none of their frequencies; no target
list. Their sample is the LAMOST Ap stars of Huemmerich et al. 2020 (removed by our selection) and Shi et al. 2020 (not checked against the lead). Page text follows that; details.md lists
every full text read, gives the source of the 5.9 mmag scatter, and lists A8 and A9.
A10 (before final review r4): SIMBAD reference lists, retried with simbad_refs.py (control 3C 273 first): the control and the lead TYC 1881-72-1 came back complete (3 papers, none on
pulsation or variability by title); the other six timed out and the CfA mirror was dropped for 6 h (the CDS server answered 404). make_page.py gains a third SIMBAD mode, "partial", that
states this in the claim and body; verify.py checks the reference counts in simbad_refs.json. No cut, rule or result changed.
A11 (after final review r4; text only): the claim's sentence "SIMBAD's reference lists ..." put an unescaped apostrophe inside the single-quoted YAML claim (also in
the earlier "could not be read" wording), so the front matter did not parse. Reworded to "The reference lists in SIMBAD ..."; verify.py now fails on any unescaped quote in a
single-quoted front-matter value. No number, cut or result changed.
