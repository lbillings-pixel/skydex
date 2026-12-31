---
parent: roman-1400-xmm-lss-tnos
id: two-season-orbits
title: "Orbits for {n} of the 164 distant candidates, from ground-based images of 2024 and 2025"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-30"
summary: "{n} of {t} candidates brighter than AB 25 are also in public DECam images of 2024 and 2025. Orbits: a {amin}-{amax} au. {weak} ({d31a}) hold only under the laxer of two limits. {c23}, the only ones with images in 2023, are there too."
evidence:
- label: Linked in both seasons
  value: "{n} of {t} candidates brighter than AB 25; {both} of them under both limits. {ntest} had enough images to be tested."
- label: False links expected
  value: "At most {fl} over all {t} (95 per cent limit): none in {ns} searches on shifted paths and {nsh} with the 2025 nights shuffled. Without our last rule (A19) at most {fl0}."
- label: Controls
  value: "S084 and 2025 VG39, recovered from the Roman positions alone, lie within {ctl} arcsec (median) of their published places."
- label: Test in a third season (2023)
  value: "{c23}, the only ones with images then, were seen again within {reg} arcsec of the predicted place: scores {s23}. The highest of 90 shifted paths: {h23}."
- label: Known objects
  value: "None of the {n} is in the Minor Planet Center's orbit files (29 December 2026) or its Isolated Tracklet File (30 December). The control 2025 VG39 is found at {vg} arcsec."
reproduce:
  command: python3 findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/verify.py findings/followups/roman-1400-xmm-lss-tnos/two-season-orbits.md
  data_inputs: "Public DECam images from the NOIRLab Astro Data Archive; public Roman WFI program 1400 detector catalogues from MAST; Minor Planet Center files of 29 and 30 December 2026"
  files:
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/verify.py
    label: Recomputes the links, limits, orbits and this page's numbers from the tables (Python 3, no packages)
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/orbits.csv
    label: The 10 orbits: state vectors with covariance
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/ranges.csv
    label: Ranges of a, e, i and q from the fit and from test objects
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/nights.csv
    label: The orbits with one night left out at a time
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/searches.csv
    label: Every chance search with its best 2025 score
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/peaks.csv
    label: The ten paths of each target, and every chance path that reaches 8.0 in 2024
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/test2023.csv
    label: The 2023 test: own, shifted and planted scores
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/two-season-orbits/prereg.md
    label: Plan written before the search, with all later amendments and notes
---

## Result
We looked for the {t} candidates of the main page brighter than AB 25 in public images of the Dark Energy Camera (DECam). Each is too faint for single images, so the images were added along every orbit that the Roman positions allow, first in June 2025 to February 2026. The ten best paths of each were then tested in June 2024 to February 2025, images that had no part in finding them. {ntest} candidates had images on enough nights in both seasons; **{n} are linked**.

| Object | AB | Distance (au) | a (au) | e | i (deg) | q (au) | Score 2025, 2024 | 2023 |
|---|---|---|---|---|---|---|---|---|
{rows}

Ranges in brackets. Distances, a, e and q are measured from the Solar System's barycentre, on {epoch}. The score is the added signal divided by its noise. † Linked only under the laxer of the two limits (below). D021 here is R1400-D021 on the main page.

- **Possible, not claimed:** {poss}. Its 2024 match passes, but its 2025 match is no better than chance often gives.
- **Not found, and not excluded:** {nl_ids}. Our test objects show that the images would often miss them.
- **Not testable:** {notest} candidates with images on fewer than 5 nights in a season.

## How sure the links are
- **Chance.** No false link passed all rules in {ns} searches along shifted paths and {nsh} with the 2025 nights in shuffled order. That allows at most {fl} false links over all {t} candidates.
- **Why the last rule (A19) matters.** Without it, {fs} of the shuffled searches count as false links and the limit is {fl0}. All {fs} end within {fd} arcsec of the target's own path in 2024: a meaningless 2025 path is often drawn to the real object. A link therefore has to beat chance in 2025 as well.
- **2025 on its own.** Of the {nc} chance searches for each target, none scores as high in 2025 as the link itself, except for {weak25}.
- **Controls.** S084 and 2025 VG39 were linked from the Roman positions alone before their published places were opened. This tests the method; both links were first published by @VictorLiwentao.
- **Test objects.** Of {pl} put into the images, {pr} came back on their own orbit and {pw} on a wrong one. None of those 0.5 mag fainter than expected came back. The real links are {bmin} to {bmax} times brighter in these images than Roman's infrared brightness suggests, so the test objects understate what we can find.
- **One orbit for both seasons.** Adding 2024 to a fit moves its path in 2025 by {mv} arcsec at most, so the 2025 signal stays on the path.
- **2023.** The orbits were fixed before any 2023 image was opened. Only {c23} have images then, and all three were seen again: scores {s23}, where their brightness in 2024 and 2025 predicts {e23}. The search was limited to the place the orbit predicts, {reg} arcsec at most. D044 was brighter than before ({a44} times what Roman's brightness suggests, {f44} in 2024 and 2025); we don't know why.
- **{d31} is a candidate only.** It would be an extreme orbit (a {d31a}, q {d31q}). It passes one of the two limits, was partly seen before its test, sets that limit itself, and has no images in 2023.

## Orbits
Each range covers the fit's own 95 per cent, every fit with one night left out, and the errors found with test objects. **It says how well the orbit is fixed if the link is right, not whether it is.** With the limits of Gladman et al. (2008), applied to today's orbit without a long integration:

{classes}

No range of a contains the exact place of a resonance with Neptune, but some come close: {res}. Resonances have a width, so whether these objects are in one is open. All inclinations are {imin} degrees or more because the field lies far from the ecliptic.

## What changed after images were opened
The rules were written first (prereg.md), but some changed after we had seen part of the data. No target's own path in 2024 had been scored at any of these points.
- **Rules.** All ten 2025 paths go on to 2024, not only the strongest (A4). Paths that end on the same orbit count once (A6), and two that pass on one 2024 path are settled by their scores (A7). A cut that was never registered was removed (A8).
- **The limit.** Shifts below 40 arcsec were replaced (A17), because a slightly shifted path can meet the object itself. We found this from a high score of R1400-D030 (9.91 at a shift of 15 arcsec), so D030 was partly seen. The change lowers the limit from {tr} to {ta} and makes links easier. {weak} depend on it.
- **A stricter rule.** A link must also beat chance in 2025 on its own (A19). It was added after a test object had come back on a wrong orbit, and removed {a19} from the links.
- **What we had read.** Up to 28 December we read Skydex pages about the same candidates for another task, and @VictorLiwentao's pages on the two controls. We have not reopened them to see whether they name any of these {ntest} (A14).

## Left out
- **No positions for single nights.** The signals are sums over many nights, so we have nothing in the form the Minor Planet Center usually takes, and sent it nothing.
- Weak 2025 paths do not repeat exactly from run to run (A16). The committed ones are used.
- **Known objects.** We compared {nk} orbits beyond 25 au and {nt} million isolated positions. The first rule missed the control 2025 VG39, whose published orbit rests on {arc} and is {off} arcsec off a year later. We then also compared each orbit on the dates of its own observations (A25). That finds the control and still none of the {n}. Isolated positions were tested with made-up entries only.
- @@ earlier claims, code line
