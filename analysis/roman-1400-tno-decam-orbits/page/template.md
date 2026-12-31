---
parent: four-distant-worlds-roman-1400-orbits
id: orbits-d026-d044-and-check
title: "Orbits for D026 (a {a26} au), D044 (a {a44o} au) and three more candidates, and an independent check of five published ones"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-30"
summary: "A separate search of DECam images of 2024 to 2026 gives five more candidates an orbit and finds five of the main page's again, with semi-major axes within {damax} au. D026 passes only the looser of two limits; D026 and S126 have no test in 2023."
images:
  figure: findings/followups/four-distant-worlds-roman-1400-orbits/assets/orbits-d026-d044-and-check/stacks.webp
  figure_caption: "The five new orbits. Top: DECam signal-to-noise maps of both seasons added along each orbit. Bottom: the same images along a path 20 arcsec further east. Each panel is 12 arcsec wide; north is up, east is left. The orbits were fitted to these images, so the pictures are not a separate test."
evidence:
- label: New orbits (semi-major axis)
  value: "{newa}"
- label: Orbits of the main page checked
  value: "{chk}: semi-major axes within {damax} au. {dis} differs by more than our formal errors, by {disap} arcsec at most in the images."
- label: Chance
  value: "At most {fl} false links expected over all {t} candidates searched (95 per cent limit). {n44} of {nc} chance searches reach D044's score of 2025."
- label: Test in a third season (2023)
  value: "{c23} were seen again within {reg} arcsec of the predicted place: scores {s23}; the highest of 90 shifted paths {h23}. D026 and S126 have no images then."
- label: Two limits
  value: "{weak} pass only the looser one ({ta}); the other {both} also pass the one set beforehand ({tr})."
- label: Known objects
  value: "None of the {n} is in the Minor Planet Center's orbit files (29 December 2026) or its Isolated Tracklet File (30 December)."
reproduce:
  command: python3 findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/verify.py findings/followups/four-distant-worlds-roman-1400-orbits/orbits-d026-d044-and-check.md
  data_inputs: "Public DECam images from the NOIRLab Astro Data Archive; public Roman WFI program 1400 detector catalogues from MAST; JPL Horizons vectors; Minor Planet Center files of 29 and 30 December 2026; orbits.csv and the image tables of the parent page"
  files:
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/verify.py
    label: "Recomputes the links, limits, orbits and this page's numbers from the tables (Python 3, no packages)"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/orbits.csv
    label: "Our 10 orbits and S084's: state vectors with covariance"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/ranges.csv
    label: "Ranges of a, e, i and q from the fit and from test objects"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/nights.csv
    label: "The orbits with one night left out at a time"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/parent_compare.json
    label: "Our orbits against those of the parent page"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/searches.csv
    label: "Every chance search with its best score in 2025"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/peaks.csv
    label: "The ten paths of each candidate, and every chance path that reaches 8.0 in 2024"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/test2023.csv
    label: "The 2023 test: own, shifted and planted scores"
  - path: findings/followups/four-distant-worlds-roman-1400-orbits/code/orbits-d026-d044-and-check/prereg.md
    label: "Plan written before the search, with all later amendments and notes"
---

## Credit and what is new
James Guillochon (@guillochon) published the orbits on the main page first, that of S084 after Wentao Li (@VictorLiwentao). We searched the same public archive with our own code, starting from the Roman positions alone, for the {t} candidates of [our first list](https://skydex.org/roman-1400-xmm-lss-tnos) brighter than AB 25. The analysis did not read the main page until all its results were committed.

## Five new orbits
Each object is too faint for single images. We added the images along every orbit that the Roman positions allow, first in June 2025 to February 2026. The ten best paths were then tested in June 2024 to February 2025, images that had no part in finding them.

| Object | AB | Distance (au) | a (au) | e | i (deg) | q (au) | Score 2025, 2024 | 2023 |
|---|---|---|---|---|---|---|---|---|
{rows}

Ranges in brackets. All values are barycentric, for {epoch}. The score is the added signal divided by its noise. † Passes only the looser of our two limits (below). Each range covers the fit's own 95 per cent, every fit with one night left out, and the errors found with test objects. **It says how well the orbit is fixed if the link is right, not whether it is.**

- **D026** passes only the looser limit and has no 2023 test, so it is the least certain of the five. @devanshi-s04 searched DECam images of September 2025 to February 2026 for it and [did not find it](https://skydex.org/roman-xmm-lss-nine-distant#followup-rxl0204-12-year-orbit) (#5671), with a search that recovers few objects of its brightness and so, as that page says, does not count against it.
- **D044** has the weakest match of 2025: {n44} of {nc} chance searches score as high. For the other four none does. But D044 was seen again in 2023, at {t44} against {h44} on the best shifted path. It was brighter then ({a44} times what Roman's brightness suggests, {f44} in 2024 and 2025); we don't know why.
- **S126** has no 2023 test either, but passes both limits.
- **{c23}** were seen again in 2023. Their orbits were fixed before any 2023 image was opened. They score {s23}, where their earlier brightness predicts {e23}.

By the limits of Gladman et al. (2008), applied to today's orbits without a long integration, {main5} are in the main classical belt. {scat5} are scattering or detached, which we can't tell apart. No range of a holds the exact place of a resonance with Neptune, but some come close ({res5}), and resonances have a width.

## Check of five orbits of the main page

| Object | a, ours (au) | a, main page (au) | e, ours | e, main page | Score 2025, 2024 | Apart in our images | Apart before June 2024 |
|---|---|---|---|---|---|---|---|
{rows2}

Last two columns in arcsec: the largest distance between the two orbits, and the median distance of our prediction from the main page's places in older images.

- **{agr}** agree with the main page within our formal errors.
- **{dis}** is the same object, but the orbits differ by more than our formal errors (chi-squared {dischi} for six parameters). The main page's values lie inside our ranges, and its orbit is the better one, with an arc of {arc21} years.
- **D031** passes only our looser limit. From our images alone it would stay a candidate; the main page's images back to 2014 are the stronger evidence. @AMongolNamedFrank also has it in [five single images of September 2014](https://skydex.org/dso0764-extreme-orbit-r1400-d031-2014).
- **What the agreement tests.** {shlo} to {shhi} per cent of our exposures of the five are also in the main page's lists, so it tests the searches and the fits, not the sky twice. Our orbits also predict the main page's places of {y0} to {y1}, which we never used, within {sigmax} of our standard errors ({siglo} to {sighi} arcsec that far back).
- **S084** is a side fit. It was one of our two controls, and its link was already published.
- **S068 was seen but fell below our limit.** Our best path for it is the main page's object, within {s68d} arcsec in every image. It scores {s68a} in 2025 and {s68b} in 2024, where we asked for {ta}. We do not count it as found.
- **{unt}** had images on fewer than 5 nights in one of our seasons.

## How sure the links are
- **Chance.** No false link passed all rules in {ns} searches along shifted paths and {nsh} with the 2025 nights in shuffled order. The searches share images, so they are not fully independent.
- **Beating chance in 2025 too.** Without this last rule, {fs} of the shuffled searches count as false links and the limit is {fl0} instead of {fl}. All end within {fd} arcsec of the target's own path in 2024: a meaningless 2025 path is often drawn to the real object.
- **Test objects.** Of {pl} put into the images, {pr} came back on their own orbit and {pw} on a wrong one. None 0.5 mag fainter than expected came back. The real links are {bmin} to {bmax} times brighter than Roman's infrared brightness suggests.
- **Controls.** S084 and 2025 VG39, found from the Roman positions alone, lie within {ctl} arcsec (median) of the places published by @VictorLiwentao.

## What changed after images were opened
The rules were written first; prereg.md has every change with its reason. Those listed here came before any target's own path in 2024 was scored.
- All ten 2025 paths go on to 2024, not only those above a minimum (A4). Three further changes (A6 to A8) made it easier for the controls to pass.
- **The looser limit (A17).** A slightly shifted path can meet the object itself, so shifts below 40 arcsec were replaced. We saw this from a high score of D030 (9.91), so D030 was partly seen. The limit fell from {tr} to {ta}; {weak} depend on it. D031 was partly seen too: chance searches had met it in 2024.
- **A stricter rule (A19).** A link must also beat chance in 2025 on its own. It was added after a test object came back on a wrong orbit.
- **Not blind to everything.** A17 and A19 date from 29 and 30 December, after the main page had appeared. The analysis had not read it, but our own [follow-up on D031](https://skydex.org/four-distant-worlds-roman-1400-orbits#followup-d031-billion-years), made separately, had used its orbit on 29 December.

## Left out
- **Possible, not claimed:** {poss}. Its 2024 match passes, but its 2025 match is no better than chance often gives.
- **Not found, and not excluded:** {nl_ids}. Our test objects show that the images would often miss them. {notest} of the {t} could not be tested.
- **No positions for single nights.** The signals are sums over many nights. We sent nothing to the Minor Planet Center.
- **Known objects.** We compared {nk} orbits beyond 25 au and {nt} million isolated positions. Our first rule missed the control 2025 VG39, whose published orbit rests on {arc}; a second one finds it (A25). Isolated positions were tested with made-up entries only.
- @@ earlier claims
- @@ code line
