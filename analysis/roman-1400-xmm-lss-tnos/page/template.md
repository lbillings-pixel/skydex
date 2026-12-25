---
id: roman-1400-xmm-lss-tnos
name: '{n_new} candidate distant Solar System objects in Roman images of the XMM-LSS field'
batch_count: {n_new}
short_description: '{n_new} candidate distant Solar System objects at {dmin}-{dmax} au in Roman images of December 2026; no orbits'
claim: '{n_new} candidate distant Solar System objects in Roman survey images of the XMM-LSS field from 23-25 December 2026 (program 1400). None matches a known object in the sources we checked, but the services of the Minor Planet Center were not checked. Each was followed over {arc0}-{arc1} days, in {three_word} cases in only 3 epochs and otherwise in 4 to 6. Distances from Roman are {dmin}-{dmax} au, mostly 30-50 au, typically known to about {hw} per cent if the motion is that of a bound object; there are no orbits and no orbit classes. Typical brightness AB {mmed}, the median over up to four filters. In exposures not used for the search, {hn_seen} of the {hn_n} that could be tested were found at least once where predicted{hn_tag}; the {three_word} with only 3 epochs were not. Only {rev_new} of the {n_new}, chosen mostly at random, were checked in the images, by an AI reviewer.'
claim_type: candidate-detection
status: candidate
kind: Solar System moving-object candidate
moving: true
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '{today}'
viewer: figure
images:
  figure: findings/assets/roman-1400-xmm-lss-tnos/figure.webp
  figure_caption: 'Top: {ex_id}, a candidate of typical brightness, in three exposures, and its first place at the time of the third (4 arcsec wide, detector orientation). Bottom: places and distances of all candidates'
coords:
  ra_deg: 35.65
  dec_deg: -4.85
  epoch_mjd: 61398.2
identifiers:
- R1400-S001 to R1400-S{n_new} (own labels, see objects.csv)
summary_rows:
- label: Candidates
  value: '{n_new} in {area_s} sq deg (area with 2 or more exposures in at least 3 epochs)'
  dim: '{n_dev} more in the strip where the search was tuned, listed apart; Minor Planet Center services not checked'
- label: Known objects
  value: '{k_found} found, a 7th (2025 VG39) probably'
  dim: 'of {k_n} on the images searched whose place is predicted well enough to test; 2025 VG39 is {vg} arcsec off'
- label: False links
  value: '{c_acc} in {c_n} searches of scrambled data'
- label: Planted objects
  value: '{p_ok} per cent accepted at F087 AB 22.5-26.5, {p_faint} per cent at 26.5-27, if covered twice in 4 or more epochs'
  dim: '{pa_ok} and {pa_faint} per cent of all planted; planted in the catalogues, not in the images'
- label: Unused exposures{hn_tag}
  value: '{hs_seen} of {hs_n} found at least once where predicted; brighter than AB 26: {hs_bseen} of {hs_b}'
  dim: 'AB 26 and fainter: {hs_fseen} of {hs_f}; with 3 or 4 epochs: {hw_seen} of {hw_n}; {hf_seen} detections at {hf_n} false places'
- label: Checked in the images (AI reviewer)
  value: '{rev_real} of the {rule_s} accepted: all judged to be moving'
  dim: '{rev_new} of them among the {n_new}; judged blind among {rev_dec} decoys; a first round was void'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic), on the public source catalogues'
  observed_by: 'Nancy Grace Roman Space Telescope, Wide Field Instrument, program 1400 (High Latitude Wide Area Survey)'
data:
  survey: Roman WFI program 1400, passes 61, 62, 72 (search) and 72, 73 (test)
  release: 'MAST public detector catalogues, pipeline 1.2.0, as of {today}'
known_check:
  date: '{today}'
  sources: {kc_sources}
  result: '{kc_result}'
reproduce:
  command: python3 findings/code/roman-1400-xmm-lss-tnos/verify.py findings/code/roman-1400-xmm-lss-tnos findings/roman-1400-xmm-lss-tnos.md
  files:
  - path: findings/code/roman-1400-xmm-lss-tnos/verify.py
    label: Recompute the numbers on this page from the tables (Python 3, no packages)
  - path: findings/code/roman-1400-xmm-lss-tnos/objects.csv
    label: All objects, with places, motions, distance ranges, magnitudes and tests
  - path: findings/code/roman-1400-xmm-lss-tnos/detections.csv
    label: Every single detection with time, place and brightness
  - path: findings/code/roman-1400-xmm-lss-tnos/prereg.md
    label: Plan written before the search, with all later changes
---

## Result
Roman images the same field again and again: a point is seen 2-3 times within minutes, then again about 9 hours later in another filter. We linked detections that have no counterpart at the same place in any other epoch, allowing only paths of bound objects at 8-300 au and using Roman's own position. All cuts were fixed on a strip of {area_d} sq deg (RA above 36.6) before the rest of the field was opened.

| | Search field | Tuning strip |
|---|---|---|
| Accepted by the fixed rule | {rule_s} | {rule_d} |
| Known, or possibly known | {kn_s} | {kn_d} |
| Failed the leave-one-epoch-out test | {fail_s} | {fail_d} |
| **New candidates** | **{n_new}** | **{n_dev}** |
| Provisional (weaker, not counted) | {prov_s} | {prov_d} |

The rule: at least 6 detections in at least 3 epochs, a good fit, no allowed distance below 8 au, and either 4 epochs or 8 detections. Half of the {n_new} have {ndet_med} or more detections. For {o10} of them the distance is uncertain by more than 10 per cent, for {o20} by more than 20. {b50} lie beyond 50 au over their whole allowed range; the two farthest are {far1} ({far1_lo}-{far1_hi} au, AB {far1_m}) and {far2} ({far2_lo}-{far2_hi} au, AB {far2_m}).

## Tests
**Known objects.** Three were in JPL's catalogue, four on Skydex. Every distance from an orbit lies inside the range we fitted.

| Object | Offset (arcsec) | Distance from its orbit (au) | Our range (au) |
|---|---|---|---|
| XMM35B = GCT0191 | {xb_o} | {xb_d} | {xb_r} |
| XMM38A = GCT0209 | {xa_o} | {xa_d} | {xa_r} |
| XMM40D = GCT0427 | {xd_o} | {xd_d} | {xd_r} |
| 2015 TP362 | {tp_o} | {tp_d} | {tp_r} |
| 2017 RZ137 (tuning strip) | {rz_o} | {rz_d} | {rz_r} |
| J022540.9-044643 | found | one night only | {jo_r} |
| 2025 VG39 | {vg} | {vg_d} | {vg_r} |

2025 VG39 moves almost exactly like one of our objects but lies {vg} arcsec from it. Our limit, set beforehand, was 30 arcsec. Its published orbit rests on {vg_nobs} observations over {vg_arc} days, so they are probably the same; we do not count it as new.

Other known objects could not test the search. {near_none} are near the field but on none of the images searched; {near_73} is only on pass 73, which was not searched. {n_gone} objects that others found here in images of 2013-2016 have since moved {gone_min} degrees or more away (all in nearby.csv). SkyBoT also places the Centaur 2017 SN403 in the field, and we see nothing there. Its orbit rests on {sn_nobs} observations over {sn_arc} days: seen from Roman, JPL puts it {sn_sep} degrees away with a 3-sigma error of {sn_err} degrees, so its true place is unknown.

**Unused exposures.** We predicted where each accepted object should be in exposures that the search never used, and looked there and at 8 false places around it. Objects count if 2 or more such exposures cover them, and are found if at least one of these holds a matching detection within the predicted error.

| Exposures | Search field | Brighter than AB 26 | AB 26 and fainter | Tuning strip | Brighter than AB 26 | AB 26 and fainter |
|---|---|---|---|---|---|---|
| F106 of pass 72 (late arrivals) | {hF_s} | {hF_sb} | {hF_sf} | {hF_d} | {hF_db} | {hF_df} |
| F129 of pass 73 | {hP_s} | {hP_sb} | {hP_sf} | {hP_d} | {hP_db} | {hP_df} |
| Together | {hA_s} | {hA_sb} | {hA_sf} | {hA_d} | {hA_db} | {hA_df} |

{n_faint} of the {n_new} new candidates are AB 26 or fainter, where the test is weaker. In the search field {h_every} of the {hs_n} were found in every exposure that covered them; {h_hit} of {h_cov} exposures held a match.

Objects with few epochs did worse: {hw_seen} of {hw_n} with 3 or 4 epochs were found, against {hg_seen} of {hg_n} with 5 or 6. Not found: {h_missed}. The plan removes objects brighter than AB 25.5 that are covered at least twice and not found. None was, but {nm_id} (AB {nm_mag}, 0 of {nm_n}) escapes by less than 0.01 mag; in all {nm_n} exposures a source of AB {nm_lo}-{nm_hi} lies within 0.1 arcsec of its predicted place, too bright to count as a match (perhaps the object blended with a faint galaxy). {id3} have only 3 epochs and are the least certain of the list. {n_weak} of the {n_new} have 3 or 4 epochs.

{h_note} A reviewer had run the same test shortly before it, so its outcome was already known (prereg.md).

**False links.** {c_n} searches with the epochs shifted against each other, or the sky mirrored, gave {c_acc} accepted objects.

**Asteroids.** Near their turning points asteroids can look as slow as distant objects. We planted {a_n} slow ones of F087 magnitude 22.5-26 in the search field. {a_n3} of them had detections in 3 or more epochs, and {a_acc} was accepted, with detections in 3 epochs only. In the tuning strip, {ad_acc} of {ad_n} with detections in 3 or more epochs were accepted. Because {n_faint} of our candidates are fainter, the review of this page led to a later test with 4,000 more at 26-27.5: {af_acc} of the {af_n3} with detections in 3 or more epochs were accepted. This is the result of a test with invented orbits, not a guarantee.

**Planted distant objects.** Near ones do worse than the rates in the table at the top: at 10-15 au {p_near} per cent of those brighter than 26.5 and covered twice in 4 or more epochs were accepted. The condition that no allowed distance is below 8 au was not applied to them.

**Detector and colour.** The {nd_acc} detections of accepted objects never repeat a detector place, carry no warning flag, and never follow a source brighter than AB 18 on the same pixels within the hour. No colour is more than 4 sigma from the median, allowing 0.15 mag for rotation.

**Images.** A fresh AI reviewer who did not know which pictures were real judged {rev_real} accepted objects and {rev_dec} different decoys: it judged all {rev_real} to be moving and no decoy. This was the second round; the first is void because its decoys could be recognised (image_review.md). The other {rev_rest} accepted objects of the search field were not looked at.

## Caveats
- **Candidates only.** {arc0}-{arc1} days fix the distance roughly and the orbit hardly at all. Some may be known objects whose published data are too few to predict a place.
- **Follow-up is hard.** At AB {mmed} few telescopes besides Roman can see them, and we give no predictions beyond the exposures used here.
- **No numbers per square degree are claimed.** Our planted objects test the linking, not how well Roman's pipeline finds moving sources in the images.
- **Missing data.** {f_link} of the {f_list} F106 catalogues listed when the search began were used, because our downloader stopped at its own limit; the rest joined the unused exposures. {f_miss} catalogues of the other filters were refused or missing at MAST.
- **The acceptance rule was tightened once**, before the search field was opened: our first version let 54 of {ad_n} planted asteroids through (prereg.md, A2).

{prior}

## What would settle it
Roman images of the field weeks later, or deep images from a large telescope for the {n24} candidates brighter than AB 24.5. Nothing was sent to the Minor Planet Center.

## Reproduce
findings/code/roman-1400-xmm-lss-tnos/prereg.md holds the plan (commit {c_plan}) and all changes; the search field was opened after commit {c_open}.

{code_line}
