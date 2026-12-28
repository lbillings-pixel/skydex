---
parent: roman-1400-xmm-lss-tnos
id: longer-roman-arcs
title: "Later Roman images show {seen} of the {acc} distant candidates again, with distances typically good to {hw1s} au"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "{date}"
summary: "{seen} of {acc} candidates reappear in later Roman images where their first detections predict. Not confirmed by our rule: {nc_ids}; {nt} not testable. Typical arc {arc1} days (was {arc0}), typical 95 per cent distance range ±{hw1s} au (was ±{hw0s}). No orbits."
plot:
  mode: scatter
  x_label: "Distance from the Sun (au)"
  y_label: "Half width of the 95 per cent distance range (au)"
  y_log: true
  series:
  - label: "First detections only"
    color: "#94a3b8"
    style: points
    points: {plot0}
  - label: "With the later images"
    color: "#1d4ed8"
    style: points
    points: {plot1}
evidence:
- label: Verdicts by the rule fixed beforehand
  value: "{acc} candidates: {seen} seen again, {nc} not confirmed, {nt} not testable. {prov} provisional objects: {pseen} seen again, {pnc} not confirmed ({pnc_ids}), {pnt} not testable."
- label: Images the main page had not used
  value: "{new_once} of {new_n} candidates found at least once in passes 63, 75 and 76 alone; chance would give {new_chance}."
- label: False matches
  value: "0 of {shifted} shifted paths pass the same rule."
- label: Distances
  value: "Typical 95 per cent range ±{hw0} au from the first detections, ±{hw1} au now. The {kn_dist} known objects with a known distance come out within {kn_pct} per cent."
- label: Known objects
  value: "None of the {all} matches a body in JPL or SkyBoT on 28 December. Minor Planet Center files were not read again."
reproduce:
  command: python3 findings/followups/roman-1400-xmm-lss-tnos/code/longer-roman-arcs/verify.py findings/followups/roman-1400-xmm-lss-tnos/code/longer-roman-arcs findings/followups/roman-1400-xmm-lss-tnos/longer-roman-arcs.md
  data_inputs: "Public Roman WFI program 1400 detector catalogues from MAST (exposure names in positions.csv and exposures.csv)"
  files:
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/longer-roman-arcs/verify.py
    label: Recomputes verdicts, orbit fits and this page's numbers from the tables (Python 3, no packages)
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/longer-roman-arcs/objects.csv
    label: All {all} objects with verdict, arc, distance on the page and now
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/longer-roman-arcs/positions.csv
    label: Every position used, first and later, with time, error, brightness and exposure
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/longer-roman-arcs/exposures.csv
    label: Every later exposure that covers an object, with the chance to detect it there
  - path: findings/followups/roman-1400-xmm-lss-tnos/code/longer-roman-arcs/prereg.md
    label: Plan written before the later catalogues were opened, with all later notes
---

## Result
We looked for the {acc} candidates and {prov} provisional objects of the main page in the catalogues of later exposures of the same Roman program: late F106 images of pass 72, then passes 73, 75, 76 and 63, up to 27 December 2026. The rules were fixed first and the {all} objects opened once (prereg.md). S035 here is R1400-S035 there.

| Verdict | Candidates | Brighter than AB 25 | AB 25-26 | AB 26 and fainter | Provisional |
|---|---|---|---|---|---|
| **Seen again** | {seen} | {seen_b} | {seen_m} | {seen_f} | {pseen} |
| **Not confirmed** | {nc} | {nc_b} | {nc_m} | {nc_f} | {pnc} |
| **Not testable** | {nt} | {nt_b} | {nt_m} | {nt_f} | {pnt} |

- *Seen again*: matches in at least 2 groups of exposures, with less than 1 chance in 10,000 that all of them are false.
- *Not confirmed*: at least 3 detections expected, and less than 1 chance in 100 to see as few as were seen. These are {nc_ids}, and the provisional {pnc_ids}.
- *Not testable*: all others. {nt_zero} of the {nt} candidates are on no later image that could be expected to show them ({nt_zero_ids}); the other {nt_some} have 1 to {nt_some_max} matches, too few for the rule ({nt_some_ids}).

The provisional objects stay provisional.

**Images the main page had not used.** The main page had already tested candidates on the F106 images of pass 72 and part of pass 73. In passes 63, 75 and 76 alone, {new_once} of the {new_n} candidates covered at least twice are found at least once, and {new_twice} at least twice; chance would give {new_chance}. We had already seen {early_acc} of the {acc} in these passes, in unpublished work; without those it is {newx_once} of {newx_n}. Most of this comes from pass 63 (F146): {p63_once} of {p63_n}. The F213 images of passes 75 and 76 are too shallow for most objects ({f213_once} of {f213_n}).

**Controls.** None of {shifted} paths shifted by 60 arcsec is "seen again". All {kn_n} known objects of the main page are, and the {kn_dist} with a known distance come out within {kn_pct} per cent. For two candidates @VictorLiwentao has proposed far longer arcs: {o84_pub} au for S084 (DECam) and {o107_pub} au for S107 (Webb), both provisional and measured from the barycentre. Ours are {o84} ± {o84_s} and {o107} ± {o107_s} au; S107 has only {o107_m} later matches and counts as not testable.

## Distances
The typical arc grows from {arc0} to {arc1} days (medians of the {seen}), and the typical 95 per cent range shrinks from ±{hw0} au (the same fit to the first detections alone) to ±{hw1} au. A range given here is the formal one or, if that is larger, the spread when any one pass is left out. The distances moved by {mv_rms} times the expected change (rms), none by more than 3 sigma. {out_ids} now lie just outside the 3-sigma ranges on the main page. {far_n} candidates lie beyond 60 au:

| Object | AB | Main page, 3 sigma (au) | Now (au) | 95 per cent (au) | Perihelion above (au) | The same, any one pass left out |
|---|---|---|---|---|---|---|
{far_rows}

The perihelion limits (97.5 per cent) hold only if the object is bound. We give no semimajor axes and no classes: {arc1} days cannot carry them.

## Found after the opening
All of this was worked out after the results were known. It changes no verdict above.

- **Some failures are expected.** With a limit of 1 per cent, one or two of the {tested} candidates tested would be "not confirmed" by chance (at most {ch_max}). The test is harsher than that: {low_n} candidates that were clearly seen again ({low_ids}) also have fewer matches than the 1 per cent limit allows. It takes the chance of a detection from stars without close neighbours and treats misses minutes apart as independent. So "not confirmed" does not mean "not there".
- **S035 and S060 are probably there.** All {s35_m} misses of S035 and {s60_b} of the {s60_m} of S060 in F106, F129 and F146 fall within {nb_far} arcsec of a source at least 3 mag brighter. Each has two matches elsewhere, too few for the rule.
- **S049 is probably there.** A source of its brightness runs beside the predicted path, {s49_73} arcsec away in {s49_73n} exposures of pass 73 and {s49_63} arcsec away in all {s49_63n} of pass 63 (s049.csv). One of its {s49_n0} first detections, that of pass 72, is probably another source: without it the other {s49_n1} positions fit well (chi2 {s49_c} for {s49_d}) at {s49_dist} ± {s49_sig} au. The main page has {s49_best} au ({s49_lo}-{s49_hi}).
- **S120 is open.** It has two matches in pass 63, but {s120_e} more detections were expected away from brighter sources. The main page's image test did find S120 and S125.
- **S125 is hardly tested.** {s125_b} of its {s125_m} misses lie beside a brighter source.
- **S104 and P007 are the doubtful ones.** Neither shows anything where {s104_e} and {p7_e} detections were expected away from brighter sources. The main page's image test left S104 undecided.
- **Poor fits.** {poor_n} of the {seen_all} objects seen again fit badly ({poor_ids}). In each, one position (two for S156) lies {po_min}-{po_max} arcsec, about half a pixel, off the path, {ps_min}-{ps_max} times its formal error. Leaving it out moves no distance by more than {po_shift} au, so these are not wrong objects. S053, P005 and S025 are among the five fastest of all and trail by {trail_min}-{trail_max} arcsec during an exposure, which a point-source fit does not allow for. For the other three we have no cause beyond formal errors that are sometimes too small: {b35} of all {npos} positions lie beyond 3.5 sigma, where {b35e} would be expected.

## Caveats
- **Candidates, not orbits.** Same telescope, same kind of catalogue, and the first detections are part of every fit: the arcs are longer, not independent. The ranges rest on formal errors and on bound motion.
- **Known objects.** JPL and SkyBoT were asked again on 28 December for the new places. Minor Planet Center files were not read again since the main page's check of 26 December.
- MAST refused {refused} of the {planned} catalogues planned; they count as not covering.

## Earlier work
@WoshuaJolk was the first to publish later Roman detections of S059, on 28 December ([98au-object](https://skydex.org/98au-object)), with 98.5 au (likely 97-101). We opened that table only after our own matches were committed. Our {s59_n} later positions agree with it to {s59_max} arcsec; both come from the same catalogue entries. We find {s59_d} au ({s59_lo}-{s59_hi}).

{prior}

Nothing was sent to the Minor Planet Center.

{code_line}
