---
id: roman-1400-t-dwarfs-proper-motion
name: '{n} T-dwarf candidates with measured motions in Roman images of the XMM-LSS field'
batch_count: {n}
short_description: '{n} T-dwarf candidates in the Roman XMM-LSS field, all seen to move since VISTA images; no spectra'
claim: '{n} point sources in Roman program 1400 (XMM-LSS field) have the colours of T4 and later dwarfs and moved since the VISTA VIDEO images taken 10 to 17 years earlier. They are candidates: none has a spectrum. J is {jlo} to {jhi} (Vega), the motions are {pmlo} to {pmhi} mas/yr. All cuts were fixed before any candidate was seen; about {leak} ordinary stars are expected to pass them. One object, {v23}, was already called a likely brown dwarf from its colours (Varadaraj+2023), and {gold} was listed as a very distant galaxy candidate (GOLDRUSH). SIMBAD did not answer and was not checked for any of the {n}. Four are weaker than the rest: for {unsure} the image check could not tell whether it moved, {w_a} and {w_b} are at the faint limit, and {w_t2} has colours nearer T2.'
claim_type: candidate-detection
status: candidate
kind: brown-dwarf-candidates
moving: true
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-27'
viewer: figure
images:
  figure: findings/assets/roman-1400-t-dwarfs-proper-motion/figure.webp
  figure_caption: 'Top: the brightest candidate and the one of median J, in VISTA J and Roman F129 (6 arcsec wide, north up, east left; blue: old place, red: new place). Bottom left: Roman colours; dashed lines: two of the cuts. Bottom right: motions, and the drift expected of old-disc stars'
coords:
  ra_deg: 35.5
  dec_deg: -4.8
identifiers:
- '{n} objects, see candidates.csv'
summary_rows:
- label: Candidates
  value: '{n}, no spectra; two were in earlier lists'
  dim: '{v23} as a likely brown dwarf, {gold} as a distant-galaxy candidate; SIMBAD not checked'
- label: Weaker ones
  value: '4 of the {n}'
  dim: '{unsure} (image check undecided), {w_a} and {w_b} (5.3 sigma, faint limit), {w_t2} (colours nearer T2)'
- label: Ordinary stars expected to pass
  value: '{leak} (95 per cent upper bound {leaku})'
  dim: 'late M, L, thick-disc and halo stars; image faults and rare types not included; limit set in advance: 2.0'
- label: False motions
  value: '{fmn} of {fmt} compact galaxies ({fm} per cent)'
  dim: 'galaxies cannot move; measured once, on sky not used for tuning'
- label: T4 to T9 dwarfs expected
  value: '{exp4} by the forecast before correction, {exp6} after ({e6lo} to {e6hi})'
  dim: 'corrected after the {n} were known, so the agreement is not a test'
- label: Blind image check (AI reviewers)
  value: '{moved} of {n} judged to have moved, 1 undecided'
  dim: 'controls: {mcok} of {nmc} moving stars and {scbad} of {nsc} still stars judged to have moved'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic), on the public source catalogues'
  observed_by: 'Nancy Grace Roman Space Telescope, Wide Field Instrument, program 1400; VISTA VIDEO survey (ESO)'
data:
  survey: Roman WFI program 1400 (F087, F106, F129, F146, F213); VISTA VIDEO XMM tiles
  release: 'MAST public detector catalogues as of 2026-12-27; VIDEO DR5 at ESO'
known_check:
  date: '2026-12-27'
  sources: [Skydex and its open PRs, NED, DES Y3 and Y6 dwarf lists, UltracoolSheet, VizieR (part), arXiv sources, Zenodo, GitHub, Hugging Face]
  result: 'One already called a likely brown dwarf (Varadaraj+2023), one listed as a distant-galaxy candidate (GOLDRUSH); no claim found for the other {nother}. SIMBAD failed on every try and is not checked. A restricted T and Y candidate list (Zenodo 25670802) names no field and may overlap'
reproduce:
  command: python3 findings/code/roman-1400-t-dwarfs-proper-motion/verify.py findings/code/roman-1400-t-dwarfs-proper-motion findings/roman-1400-t-dwarfs-proper-motion.md
  files:
  - path: findings/code/roman-1400-t-dwarfs-proper-motion/verify.py
    label: Recompute the numbers on this page from the tables (Python 3, no packages)
  - path: findings/code/roman-1400-t-dwarfs-proper-motion/candidates.csv
    label: All candidates, with places, motions, magnitudes, image verdicts and flags
  - path: findings/code/roman-1400-t-dwarfs-proper-motion/prereg_motion.md
    label: Motion test, written before use, with amendments A1 and A2
  - path: findings/code/roman-1400-t-dwarfs-proper-motion/prereg_colour.md
    label: Colour cuts and star-leak limit, written before any colour was seen
  - path: findings/code/roman-1400-t-dwarfs-proper-motion/leak_notes.md
    label: Star leak and forecast, with amendments A4 and A6
---

## Result
T dwarfs are cool brown dwarfs. Late ones have Roman colours that ordinary stars lack, and the near ones drift across the sky. We looked for point sources in the area shared by Roman program 1400 and the deep VISTA VIDEO survey ({area} sq deg, bad areas taken out) that show both.

| Candidate | J (Vega) | F129 (AB) | F106-F129 | F129-F146 | RA motion | Dec motion | Error | Years | Sigma |
|---|---|---|---|---|---|---|---|---|---|
{table}

Motions are in mas/yr; "sigma" is the size of the J shift over its error. Names give the place in Roman's images (2026.95). If they are single T4 to T7 dwarfs, the brightest is about {dn} pc away and the faintest about {df} pc.

**Four weaker ones.** {unsure}: the second image reviewer could not tell whether it moved. {w_a} and {w_b}: at the faint limit, 5.3 sigma where 5 is required. {w_t2}: just inside the colour cuts, with colours nearer T2 than T4.

## How they were chosen
**Colours.** F129-F146 below -0.10, F106-F129 above 0.38, F087-F129 above 2.0, F129-F213 below 0.05 and VIDEO J-H not red, with allowance for errors. The cuts come from published spectra only. T0 to T3 dwarfs are lost by design.

**Motion.** A shift of at least 0.30 arcsec and 5 sigma in J, the same shift in every one of H and Y that has a position, no blend, and nothing else at the old or the new place. Positions are tied to galaxies within 3 arcmin.

**Order of work.** Motion test written (commit {h_motion}), changed after tuning (A2, {h_a2}), then measured once ({h_eval}). Colour cuts and star limit fixed ({h_colour}) before any Roman colour in this field was formed. Selection script committed ({h_select}), then run once.

## Tests
**False motions.** On sky not used for tuning, {fmn} of {fmt} compact galaxies seem to move ({fm} per cent, below {fmu} at 95 per cent).

**Ordinary stars.** From real star colours, repeated exposures, published densities and velocities we expect {leak} stars to pass both steps, against a limit of 2.0 set in advance. None of {ngal} compact galaxies passes the colour cuts. As a check of the model, {real} real stars on the red side, which cannot be T dwarfs, pass the motion test; the model gives {model}, so it errs on the safe side.

**Planted T dwarfs.** {surv} per cent of T4 to T9 dwarfs with J in reach survive both steps. This was done in the catalogues, not in the images.

**A known dwarf.** SHELLQs J022144.40-053008.6 (T2) moved by {t2off} arcsec in our data and fails the colour cuts, as a T2 should. No published T4 or later dwarf in the field is bright enough to test the whole search.

**Images.** AI reviewers judged numbered pictures without knowing which were candidates. In the first round {mcok} of {nmc} moving controls and {scbad} of {nsc} still controls were judged to have moved; only {bigm} of the moving ones had shifts above 0.5 arcsec. One candidate had been drawn from an empty part of an image. After a fix (A5) a second reviewer judged it again with the two least certain ones and {nmc2} moving and {nsc2} still controls, all judged correctly. In the end {moved} of {n} moved and 1 is undecided.

**Direction.** {along} of the {n} move the way nearby stars should drift, {against} do not. This was looked at afterwards.

## Expected number
| VIDEO tile | Years to Roman | Expected (corrected) | Found |
|---|---|---|---|
| West | 10.8 | {xw} | {tw} |
| Centre | 14.2 | {xc} | {tc} |
| East | 16.6 | {xe} | {te} |
| All | | {exp6} | {n} |

Tiles are split half-way between their centres; one candidate counted as "centre" was measured on the west tile's image.

The forecast changed twice after the {n} were known. The first was {exp0}, with one mean time gap for all tiles; with the true dates it became {exp4} (A4). It also used the wrong band for VIDEO's detection rate and left out the Sun's motion and the thick disc; correcting these gives {s1}, {s2} and finally {exp6} (A6). Other published densities and disc heights give {e6lo} to {e6hi}. The number found is therefore plausible, but it does not confirm the sample. Cuts and list were not touched.

## Caveats
- **No spectra.** Colour and motion make other classes unlikely; they do not prove a T dwarf.
- **Not in the star estimate:** faults that only images show, and rare types without a template spectrum.
- **Changes on the way.** A2 lowered the 5-sigma limit in arcsec by a better error curve, although the plan allowed only raising it; the minimum shift was doubled to 0.30 arcsec in return, before the final measurement. The star-leak code was first tried on about half of the F213 catalogues, with counts only; the cuts did not change.
- **Missing data.** MAST refused one of the 2,014 catalogues fetched for F213 and F106.
- **Blue filter.** The faintest ones are not detected in F087; there the cut rests on the detection limit.

## Prior work
- **{v23}** is in Varadaraj+2023 (arXiv 2304.02494, section 4.1), who preferred a brown dwarf to a galaxy at redshift 7 from its colours. Before that it was a distant-galaxy candidate in GOLDRUSH (Harikane+2022, Zenodo 5512721). The motion and the Roman colours are new here.
- **{gold}** is a distant-galaxy candidate in the same GOLDRUSH release. Its motion speaks against that.
- For the other {nother} we found no claim, but several are anonymous entries in survey catalogues. **SIMBAD was not checked:** it failed on every try. Only part of VizieR was searched, and the other objects that Varadaraj+2023 rejected as dwarfs are not published.
- A restricted list of T and Y candidates from public space-telescope data was posted on 26 December 2026 (Zenodo 25670802). Its field is not stated; it may overlap.
- An earlier colour search for late T dwarfs in part of this field reached J of about 20 and found none (Lodieu+2009). roman-wfi-t-dwarf-candidates on Skydex (@pmcao) covers other Roman fields.

## What would settle it
Near-infrared spectra, first of the brightest ones. A second Roman epoch would settle the motion of the weak ones.

## Reproduce
verify.py reapplies the colour cuts and the main motion rules to candidates.csv. The full plan, with every change, is in prereg_motion.md, prereg_colour.md, prereg_images.md and leak_notes.md. Hashes quoted inside those files are from the private copy of the history.

Code and history: https://github.com/lbillings-pixel/skydex/tree/{pub_tip}/analysis/roman-1400-t-dwarfs-proper-motion
