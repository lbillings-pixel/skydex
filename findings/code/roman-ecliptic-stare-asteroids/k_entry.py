"""Write the Skydex entry (markdown, assets, code folder) from the pipeline outputs.

Usage: python -I k_entry.py <repo_root>
Every number in the text comes from k/out2/summary.json or k/final2_full.parquet.
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import yaml

ID = "roman-ecliptic-stare-asteroids"
root = sys.argv[1]
S = json.load(open("k/out2/summary.json"))
C = pd.read_parquet("k/final2_full.parquet")
ok = C[C.confirmed]
u = ok[ok.status == "unmatched"]
kn = ok[ok.status != "unmatched"]
N, NK = len(u), len(kn)
assert N == S["status_confirmed"]["unmatched"] and len(ok) == S["n_confirmed"]
st = S["status_confirmed"]
rec = S["known_recovery"]
ctl = S["control_time_shuffle_objects"]
tim = S["timing_check"]
vo = S["V_minus_mag_known"]
pn = S["pix_nonmember"]
pc = S["pixel_controls"]
rc = S["refused_tracklet_control"]
nm = S["nonmember_test"]
tj = S["timing_check_jpl"]
offs = [o[2] for o in S["offset_matches"]]

# ---- size scale if the unmatched objects sit where the matched ones do (assumption, used in "Inferred" only)
r_h, d_g, R = S["known_helio_au"]["0.5"], S["known_geo_au"]["0.5"], 1.01
alpha = np.arccos((r_h ** 2 + d_g ** 2 - R ** 2) / (2 * r_h * d_g))
phi1, phi2 = np.exp(-3.33 * np.tan(alpha / 2) ** 0.63), np.exp(-1.87 * np.tan(alpha / 2) ** 1.22)
dist_mod = 5 * np.log10(r_h * d_g) - 2.5 * np.log10(0.85 * phi1 + 0.15 * phi2)
H = lambda V: V - dist_mod
D = lambda V, p: 1329 / np.sqrt(p) * 10 ** (-H(V) / 5)
Vq = S["V_est_unmatched_confirmed"]

fl = u.sort_values("mag_mean").iloc[0]          # brightest unmatched object: used for the cutouts
assert fl.oid == "K0087"
mjd0 = pd.Timestamp("2026-09-30T16:20:28.491").to_julian_date() - 2400000.5
pts = lambda g: [[round(float(r.rate), 2), round(float(r.mag_mean), 2), round(float(r.magerr_mean), 2)] for r in g.sort_values("rate").itertuples() if np.isfinite(r.mag_mean)]
code = f"findings/code/{ID}"
assets = f"findings/assets/{ID}"
scripts = [("fetch_kcat.py", "Download the 2,160 L4 source catalogues"), ("k_orphans.py", "Stage 1: remove stationary sources"),
           ("k_link.py", "Stage 2: link tracklets within each filter block (and the time-shuffle control)"), ("k_join.py", "Stage 3: acceptance rule and join across blocks"),
           ("hz.py", "JPL Horizons vectors for the Roman spacecraft"), ("k_known.py", "JPL SB Identification queries from Roman's position"),
           ("k_match.py", "Match tracks to JPL predictions; known-object recovery"), ("k_skybot.py", "IMCCE SkyBoT cross-check with parallax shift"),
           ("k_vmatch.py", "Velocity-led match for known objects with offset orbits"), ("fetch_cal.py", "Download L2 images"),
           ("k_phot2.py", "Difference-image forced photometry and empty-sky controls"), ("k_conf.py", "Pixel-confirmation rule and per-filter fluxes"),
           ("k_final2.py", "Final catalogue and every quoted number"), ("k_cutout.py", "North-up cutouts"), ("k_entry.py", "Writes this entry from the outputs"),
           ("inventory.py", "List the public Roman bucket"), ("exposures.py", "Read exposure headers"),
           ("itf_field.py", "Added 2026-12-10: extract MPC Isolated Tracklet File observations near the field"),
           ("itf_match.py", "Added 2026-12-10: match every track to every ITF tracklet over Roman-observatory distance"),
           ("itf_k0087.py", "Added 2026-12-10: K0087 vs Pan-STARRS tracklet P22qzt7, with chance rates"),
           ("k_mpcheck3.py", "Added 2026-12-10: MPChecker objects missing from the JPL list, projected into Roman's view")]
outputs = [("itf_field.csv", "Added 2026-12-10: the 4 ITF tracklets near the field (MPC 80-column fields)"),
           ("itf_k0087.txt", "Added 2026-12-10: output of itf_k0087.py (every K0087/P22qzt7 number quoted)"),
           ("mpcheck_missing_onfield.csv", "Added 2026-12-10: output of k_mpcheck3.py")]

meta = {
    "id": ID,
    "name": f"{N} Faint Asteroid Candidates in a Roman Ecliptic Stare",
    "batch_count": int(N),
    "short_description": f"{N} faint asteroid candidates with no catalogue match, tracked for hours in one Roman Space Telescope stare",
    "claim": (f"{N} candidate asteroids with no match in JPL SB Identification or IMCCE SkyBoT, each tracked for {S['span_h_unmatched']['0']:.1f}-{S['span_h_unmatched']['1']:.1f} h "
              f"and seen as a moving source in difference images, in the Roman WFI ecliptic stare of 2026-09-30 (program 1083); {NK} further tracks match known asteroids. "
              "These are single-night arcs: no orbits, no designations, and most are too faint to follow up."),
    "claim_type": "new discovery",
    "status": "candidate",
    "kind": "asteroid-candidates",
    "moving": True,
    "discoverer": "@lbillings-pixel with Claude (Anthropic)",
    "discovered_date": "2026-12-10",
    "viewer": "data-plot",
    "images": {
        "cutouts": [{"src": f"{assets}/epoch{k}.webp", "label": f"Roman WFI F146 · 2026-09-30 {t} UTC · {fl.oid} marked"} for k, t in ((1, "16:38"), (2, "17:25"), (3, "18:06"))],
        "cutout_label": f"Roman WFI F146, data + dumo (N up, E left) · {fl.oid}, the brightest unmatched object",
        "fov_arcsec": 56,
        "scale_label": f'56" field; {fl.oid} moves {fl.rate:.1f}"/h',
    },
    "coords": {"ra_deg": 303.122787, "dec_deg": -19.925675, "epoch_mjd": round(float(mjd0 + 6.9 / 24), 4)},
    "identifiers": ["Roman program 1083, visits r0108301001001001001 / r0108301002001001001 / r0108301003001001001", "STScI commissioning dataset K (CAR-916.1, CAR-916.2, CAR-916.3)"],
    "summary_rows": [
        {"label": "tracks", "value": f"{len(ok)} moving objects confirmed in pixels", "dim": f"{len(C)} linked · {len(C) - len(ok)} rejected as a static diffraction spike"},
        {"label": "no match", "value": f"{N} candidates", "dim": f"JPL SB Ident + IMCCE SkyBoT, from Roman's position · {NK} others are known asteroids"},
        {"label": "brightness", "value": f"{S['mag_mean_unmatched_confirmed']['0']:.1f}-{S['mag_mean_unmatched_confirmed']['1']:.1f} AB (median {S['mag_mean_unmatched_confirmed']['0.5']:.1f})",
         "dim": f"matched known asteroids: {S['mag_mean_known']['0']:.1f}-{S['mag_mean_known']['1']:.1f} (median {S['mag_mean_known']['0.5']:.1f})"},
        {"label": "motion", "value": f"{S['rate_unmatched_confirmed']['0']:.1f}-{S['rate_unmatched_confirmed']['1']:.1f} arcsec/h", "dim": "search covered 1-60 arcsec/h; poor above about 30"},
        {"label": "arcs", "value": f"{S['span_h_unmatched']['0']:.1f}-{S['span_h_unmatched']['1']:.1f} h (median {S['span_h_unmatched']['0.5']:.1f})",
         "dim": f"{S['n_det_unmatched']['0']:.0f}-{S['n_det_unmatched']['1']:.0f} detections each · {S['unmatched_confirmed_multiblock']} of {N} seen in two or three filters"},
        {"label": "controls", "value": f"{ctl['shuf1']}, {ctl['shuf2']}, {ctl['shuf3']} tracks in three time-shuffled runs", "dim": f"against {len(C)} in the real data · 0 tracks moving west"},
        {"label": "field", "value": "RA 303.12° · Dec -19.93°", "dim": "ecliptic latitude 0° · 0.28 deg² · 120 x 294 s over 13.8 h · no dithers"},
    ],
    "viewer_data": {
        "export_pill": f"{len(ok)} movers in one 13.8 h Roman stare · {N} unmatched",
        "plot": {
            "mode": "scatter", "x_label": "Sky motion (arcsec per hour)", "y_label": "AB magnitude (mean of F146 / F106 / F158 difference-image fluxes)", "invert_y": True,
            "series": [{"label": f"No catalogue match ({N})", "color": "#d97706", "style": "points", "points": pts(u)},
                       {"label": f"Known asteroids ({NK})", "color": "#2563eb", "style": "points", "points": pts(kn)}],
        },
    },
    "reproduce": {
        "command": f"python3 {code}/k_final2.py k/p2 k/out2   # after the stages listed in {code}/README.md",
        "files": [{"path": f"{code}/README.md", "label": "Pipeline order, inputs and commands"},
                  {"path": f"{code}/catalog.csv", "label": f"All {len(C)} tracks: status, positions, motion, magnitudes, pixel-confirmation statistic"},
                  {"path": f"{code}/detections_unmatched.csv", "label": f"Every detection (UTC mid-time, RA, Dec, filter, detector) of the {N} unmatched objects"},
                  {"path": f"{code}/detections_known.csv", "label": f"Every detection of the {NK} objects matched to known asteroids"},
                  {"path": f"{code}/summary.json", "label": "Every number quoted in this entry"}]
                 + [{"path": f"{code}/{f}", "label": lab} for f, lab in scripts]
                 + [{"path": f"{code}/{f}", "label": lab} for f, lab in outputs],
        "repo": None,
        "data_inputs": f"Public Roman data at s3://stpubdata/roman/public/1083/ (anonymous): L4 *_cat.parquet for all 2,160 detector-exposures of the three visits (7.8 GB) and {S['n_images']} L2 *_cal.asdf images (about 82 GB; the exposure and detector of each is in README.md); JPL SB Identification, JPL Horizons and IMCCE SkyBoT web services; the MPC Isolated Tracklet File (itf.txt.gz, downloaded 2026-12-10) and MPChecker.",
    },
    "credit": {
        "observed_by": "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1083 (CAR-916, PI Hedges)",
        "measured_by": "Roman Science Operations Center pipeline at STScI (L2 images, L4 source catalogues); linking, known-object matching and difference-image photometry by Claude (Anthropic)",
        "found_by": "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel",
    },
    "data": {
        "survey": "Roman WFI commissioning, program 1083, STScI dataset K (ecliptic field)",
        "release": "Public release of 2026-12-08 on the STScI/AWS open-data bucket (L2 and L4 products as served on 2026-12-09)",
        "usage_rules": "Public, no proprietary period. STScI describes these as commissioning data taken before final focus, with catalogue parameters not tuned for flight data.",
    },
    "known_check": {
        "date": "2026-12-10",
        "sources": [
            "JPL Small-Body Identification API, two-pass, observer placed at Roman's heliocentric position (JPL Horizons, spacecraft -211), three epochs (2026-09-30 16:23, 23:14 and 2026-10-01 06:08 UTC), box +/-0.8 x 0.6 deg, no magnitude limit",
            "IMCCE SkyBoT cone search, 1 deg radius, geocentric, same three epochs, each position shifted by the Earth-to-Roman parallax (SkyBoT does not accept Roman as an observer)",
            "Velocity-led search of the same JPL lists for known objects up to 20 arcmin from their predicted place",
            "Added 2026-12-10: MPC Isolated Tracklet File (downloaded 2026-12-10), every observation within about 4 deg of the field from 2026-09-15 to 10-15, compared with every track for Roman-observatory distances 0.2-8 au (from the geocentre; the observing site's position was added for the K0087 match): 4 tracklets, all Pan-STARRS (F52) on 2026-10-01; no observations from Roman (code 289) anywhere in the file",
            "Added 2026-12-10: MPC MPChecker, 50 arcmin radius, 2026-09-30.97 UT, code 289 (MPChecker returns geocentric positions for it, so each object was projected into Roman's view for distances 1.2-5 au): of the objects not in the JPL list, three can fall on the footprint; one is 2021 QS12 (already matched, via SkyBoT) and two are lost objects with 3- and 4-day arcs (2018 BM128, 2014 HM323), each similar in motion to several unmatched tracks",
            "NOT checked: no search of other telescopes' archives for the same objects. Lost objects with short arcs cannot be excluded by position, so the two above are examples, not a complete list",
        ],
        "result": (f"{st['known']} tracks match a known asteroid within 5 arcsec and 1 arcsec/h (median separation {S['known_sep']['0.5']:.2f} arcsec); "
                   f"{st.get('known, orbit offset', 0)} match a known short-arc asteroid in motion but {min(offs):.0f}-{max(offs):.0f} arcsec from its predicted place; {st.get('possibly known', 0)} is a possible match; "
                   f"{N} have no known object within 60 arcsec moving at a similar rate. One of the {N}, K0087, is the unlinked Pan-STARRS tracklet P22qzt7 in the MPC Isolated Tracklet File (an independent detection, not a known orbit)."),
    },
    "reported_to": "not yet",
}

V1, V5, V9 = Vq["0"], Vq["0.5"], Vq["1"]
missed_fast = [m for m in rec["missed"] if m[2] >= 30]
body = f"""
## Evidence

Roman stared at one ecliptic field (latitude 0°, 114° from the Sun) for 13.8 hours on 2026-09-30 without moving: 24 exposures in F146, then 48 in F106, then 48 in F158, 294 s each. Because the pointing never changed, anything that moves stands out, and one exposure can be subtracted from another pixel for pixel.

- **Search.** From the 17.6 million sources in the pipeline's per-exposure catalogues, the ones that sit still were removed ({S['n_orphans']:,} left). The rest were linked into straight-line tracklets inside each filter block, then joined across blocks. The acceptance rule was set from the control below, before any candidate was looked at: fit scatter at most 0.20″, and at least 8 detections filling half the arc (10 detections and 70% for motion slower than 3″/h).
- **Control: shuffled time.** The same search on the same detections with the exposure times shuffled inside each block gives {ctl['shuf1']}, {ctl['shuf2']} and {ctl['shuf3']} tracks in three runs. The real data give {len(C)}.
- **Control: direction.** All {len(C)} tracks move toward position angles {S['pa_range_all'][0]:.0f}°-{S['pa_range_all'][1]:.0f}° (east through north or south). None moves west, though the search had no preferred direction.
- **Known asteroids recovered blind.** Of {rec['predicted']} known asteroids that JPL predicts on a detector at mid-stare, {rec['matched_within_5arcsec']} were found within 5″ of the predicted place (median offset {S['known_sep']['0.5']:.2f}″ across all matches) and {rec['matched_at_offset']} more lie within 60″ of a track (one with matching motion, one a possible match). Among those moving slower than 30″/h, {rec['slow_found']} of {rec['slow_predicted']} were found, down to predicted V = {rec['slow_found_faintest_V']:.1f}.
- **Pixels: not a static feature.** Each track was measured on difference images (exposure minus another exposure of the same detector and filter) at the position the track predicts, using data + dumo. {len(ok)} of {len(C)} tracks pass the rule (stacked signal at least 5σ with at least two separate epochs above 2σ; median {S['pix_epochs']['0.5']:.0f} epochs per object). The one failure, K0182, has the same flux at the same pixels in the reference exposures: a diffraction spike, not a mover. It is listed as rejected. Changes made after the first run are logged in the README: the rule's cosmic-ray clip was revised twice, and 13 marginal tracks were given more exposures.
- **Pixel control on empty sky.** The same measurement at 8 empty positions 24 px from every track passes the rule for {pc['control_tracks_passing']} of {pc['control_tracks']:,} control tracks ({100 * pc['control_tracks_passing'] / pc['control_tracks']:.1f}%).
- **Pixel control on refused tracklets.** The same rule applied to a random sample of tracklets (300 drawn, {rc['sampled']} measured on two or more epochs) that the linker made but the acceptance rule refused fails {rc['sample_failing']} of them. In {rc['failing_static_frac_gt_5']} of those the reference exposures, taken when the tracklet says the object was elsewhere, show flux at the same place above 5σ ({rc['failing_static_frac_gt_2']} above 2σ): something that does not move. The {rc['sample_passing_pixel_rule']} that pass look like real movers the acceptance rule was too strict for (see Left out).
- **Prediction test.** A stricter check uses only exposures in which the catalogue did not detect the object, so the track alone predicts where to look. {nm['all']['with_2_epochs']} of {len(ok)} objects have at least two such exposures measured, and all {nm['all']['Z_ge3']} show flux there above 3σ (lowest {nm['all']['lowest_Z']:.1f}σ; {nm['all']['Z_ge5']} above 5σ). For the unmatched objects this is {nm['unmatched']['Z_ge3']} of {N} ({nm['unmatched_single_block']['Z_ge3']} of the {nm['unmatched_single_block']['n']} single-block ones). The other {N - nm['unmatched']['with_2_epochs']} unmatched objects had fewer than two such exposures to test. Of the exposures used here, 110 were downloaded after the first run specifically for this test, for the 50 unmatched objects that had fewer than two.
- **Hide the middle.** For the {S['hide_middle']['n']} objects seen in all three blocks, the first and last block ({S['block_gap_first_to_last_h']:.1f} h apart) were joined ignoring the middle one. {S['hide_middle']['n_below_1']} agree within 1″ and the other within {S['hide_middle']['max_m_arcsec']:.1f}″.
- **Independent detection of K0087 (added 2026-12-10).** The MPC's Isolated Tracklet File holds four tracklets within about 4° of the field in the month around the stare, all from Pan-STARRS (F52) on 2026-10-01 between 05:54 and 06:46 UTC. One of them, P22qzt7 (w = 22.2), is K0087 (V = 22.4), the brightest unmatched object and the one in the cutouts. With the Earth-to-Roman parallax and the observatory's position included, its three positions lie 0.49, 0.62 and 0.82″ from K0087's track for a distance of 1.79 AU from Roman. Its motion agrees too: 19.63″/h at position angle 85.1°, against 19.91″/h at 85.6°. It is the only track-tracklet pair of 4 × 187 that agrees in rate within 0.5″/h and direction within 2°, and 0 of 3,000 randomly shifted copies of the tracklets give such a match (rms under 1″ with rate and direction). The other three tracklets match no track. This tests the positions, times and parallax handling end to end. K0087 has no orbit and stays in the {N}; it is the only unmatched object clearly bright enough for Pan-STARRS (next: K0078, V = 22.9).

## Measured

- {len(ok)} moving objects: {st['known']} known ({int(((ok.status == 'known') & (ok.known_source == 'JPL')).sum())} in both JPL and SkyBoT; K0101 = 2021 QS12 in SkyBoT only), {st.get('known, orbit offset', 0)} known with offset orbits (2020 BS153, 2021 RB235, 2021 QK52), {st.get('possibly known', 0)} possibly known (2022 QE120, {[o for o in S['offset_matches'] if o[0] == 'K0187'][0][2]:.0f}″ away, rate differs by {[o for o in S['offset_matches'] if o[0] == 'K0187'][0][3]:.1f}″/h), {N} unmatched.
- Unmatched objects: {S['n_det_unmatched']['0']:.0f}-{S['n_det_unmatched']['1']:.0f} detections (median {S['n_det_unmatched']['0.5']:.0f}), arcs {S['span_h_unmatched']['0']:.1f}-{S['span_h_unmatched']['1']:.1f} h (median {S['span_h_unmatched']['0.5']:.1f} h), motion {S['rate_unmatched_confirmed']['0']:.1f}-{S['rate_unmatched_confirmed']['1']:.1f}″/h (median {S['rate_unmatched_confirmed']['0.5']:.1f}). {S['unmatched_confirmed_multiblock']} were seen in two or three filter blocks, {S['single_block_unmatched']} in one block only.
- Track fit scatter: median {S['fit_rms']['0.5']:.2f}″, 90% below {S['fit_rms']['0.9']:.2f}″ (catalogue centroids on Roman's own astrometric solution).
- Brightness (AB, mean of available filters, difference-image capsule apertures scaled to the catalogue's Kron scale with stars): unmatched {S['mag_mean_unmatched_confirmed']['0']:.1f}-{S['mag_mean_unmatched_confirmed']['1']:.1f}, median {S['mag_mean_unmatched_confirmed']['0.5']:.1f}; matched known {S['mag_mean_known']['0']:.1f}-{S['mag_mean_known']['1']:.1f}, median {S['mag_mean_known']['0.5']:.1f}. Per-filter values and errors are in `catalog.csv`. {S['phot_flag_unmatched_confirmed'].get('one filter', 0)} unmatched objects have one filter only; {S['phot_flag_unmatched_confirmed'].get('varies between blocks', 0)} differ by more than 0.6 mag between blocks (the filters were taken hours apart, so this may be rotation).
- Colours of objects measured consistently in several filters: F106 - F158 median {S['color_f106_minus_f158']['0.5']:+.2f}, F146 - F158 median {S['color_f146_minus_f158']['0.5']:+.2f} (not simultaneous).
- Timing: for {tim['n']} numbered asteroids the track sits {tim['along_med_arcsec']:.2f}″ ahead of the prediction along the direction of motion (scatter {tim['along_scatter']:.2f}″) and {tim['cross_med_arcsec']:+.2f}″ across it. That is equivalent to {tim['implied_time_offset_s']:.0f} s, using SkyBoT positions shifted to Roman by hand. Against JPL's Roman-centred predictions ({tj['n']} numbered asteroids) the offsets are {tj['along_med_arcsec']:+.2f}″ along and {tj['cross_med_arcsec']:+.2f}″ across (scatter {tj['along_scatter']:.2f}″ and {tj['cross_scatter']:.2f}″). Nothing is corrected; treat 0.05″ as the systematic floor of the positions.
- **The pipeline catalogue fluxes of movers are too low.** The ramp fit treats a moving source as a jump and moves its flux from `data` to `dumo`. Difference-image flux divided by catalogue Kron flux is {S['cat_bias_by_trail']['(0, 5]']:.1f} for trails under 5 px, {S['cat_bias_by_trail']['(8, 12]']:.1f} at 8-12 px, {S['cat_bias_by_trail']['(12, 20]']:.1f} at 12-20 px and {S['cat_bias_by_trail']['(20, 40]']:.1f} above 20 px. Adding `dumo` back also adds cosmic rays: {100 * pc['control_capsules_frac_beyond_5sigma']:.0f}% of {pc['control_capsules']:,} empty control apertures are more than 5σ from zero, so every flux here is a median over epochs.

## Inferred

- **Predicted V.** The matched objects give V(JPL) - AB = {vo['f146']['offset']:+.2f} (F146), {vo['f106']['offset']:+.2f} (F106), {vo['f158']['offset']:+.2f} (F158), scatter about {vo['f146']['scatter']:.1f} mag. On that scale the unmatched objects are V = {V1:.1f}-{V9:.1f}, median {V5:.1f}; the faintest matched known asteroid is V = {S['V_est_known']['1']:.1f}.
- **Where they are (assumption).** The motion is what main-belt asteroids show at this elongation, and the {st['known']} matched objects are at {S['known_helio_au']['0']:.1f}-{S['known_helio_au']['1']:.1f} AU from the Sun. A 14-hour arc does not give a distance, so nothing here says an individual unmatched object is in the main belt.
- **Size (assumption).** If an unmatched object sits at the median distance of the matched ones ({r_h:.2f} AU from the Sun, {d_g:.2f} AU from Roman, phase angle {np.degrees(alpha):.0f}°, G = 0.15), V = {V5:.1f} means H = {H(V5):.1f}, or about {1000 * D(V5, 0.15):.0f} m across for albedo 0.15 and {1000 * D(V5, 0.05):.0f} m for 0.05. The full range V = {V1:.1f}-{V9:.1f} is H = {H(V1):.1f}-{H(V9):.1f}.
- **Sky density.** {len(ok)} movers in 0.28 deg² is about {len(ok) / 0.281:.0f} per deg² on the ecliptic at this depth. This is a raw count: completeness was not measured, and fast movers are under-counted.

## Confidence

- That the {len(ok)} tracks are real moving sources: high, and computed. The shuffled-time control predicts about {(ctl['shuf1'] + ctl['shuf2'] + ctl['shuf3']) / 3:.1f} chance track among {len(C)}; one was found and rejected in the pixels. We expect at most about one false track among the remaining {len(ok)}.
- That the {N} are not known objects: this is "no match in two catalogues", not "new". Short-arc known asteroids can be off their predicted place by more than the 60″ searched; three were found that way at {min(offs):.0f}-{max(offs):.0f}″. MPChecker adds no well-determined object, but lost objects with arcs of a few days cannot be excluded by position: two of them (2018 BM128 and 2014 HM323) could be on the field. One unmatched object, K0087, was also recorded by Pan-STARRS as an unlinked tracklet.
- The {S['single_block_unmatched']} single-block objects (arcs of 0.8-4 h) rest on one filter and fewer detections. All pass the pixel rule and {nm['unmatched_single_block']['Z_ge3']} pass the prediction test, but they are the weakest part of the list.
- Magnitudes: the statistical errors in the catalogue are from empty-sky scatter. A systematic of about 0.1 mag from the aperture scaling is a judgment call. The V scale carries the {vo['f146']['scatter']:.1f} mag scatter of the known-object comparison.

## Left out

- **Fast movers.** Above about 30″/h the search mostly fails: of {rec['fast_predicted']} known asteroids predicted at 30-45″/h, {rec['fast_found']} was linked (V = {rec['fast_found_V'][0]:.1f}). The other {len(missed_fast)} ({', '.join(m[0].strip('()') for m in missed_fast)}; V = {min(m[1] for m in missed_fast):.1f}-{max(m[1] for m in missed_fast):.1f}) are plainly visible as 30-40 px trails at the predicted places.
- **Real movers refused by the acceptance rule.** In the sample of {rc['sampled']} refused tracklets (of {rc['refused_tracklets_n_ge_8']:,} with at least 8 detections), {rc['sample_passing_pixel_rule']} pass the pixel rule. Their median motion is {rc['passing_speed_median']:.0f}″/h and {rc['passing_rms_gt_0p20']} have fit scatter above the 0.20″ limit, which long trails exceed. Scaled up, roughly {round(rc['sample_passing_pixel_rule'] / rc['sampled'] * rc['refused_tracklets_n_ge_8'], -1):.0f} real tracklets (fewer objects, since one object can leave several) are not in this catalogue. They were not matched against known asteroids.
- **Slow movers.** Anything slower than about 1″/h is removed with the stationary sources; the ceiling of the search was 60″/h.
- K0182, rejected as a static feature (kept in `catalog.csv`, flagged).
- {S['n_tracklets_not_in_objects']:,} of {S['n_tracklets']:,} tracklets are not part of an accepted track and were not examined one by one. Of eight looked at, six lay on diffraction spikes of bright stars.
- Sources within 12 px of a detector edge, and the gaps between the 18 detectors.
- No orbit fits, and no report to the Minor Planet Center.

## Open questions

- Do any of the {N} appear in other deep imaging of this field within a few days of 2026-09-30? That is the only way to turn a 14-hour arc into an orbit. The MPC's isolated-tracklet file gives one (K0087, above). At V = 25-26.6 most are beyond ground-based surveys; the {S['n_unmatched_V_lt_24']} brighter than V = 24 are the ones worth trying.
- May observations measured by a third party from public Roman data be reported to the MPC under Roman's observatory code (289)? The MPC documents found do not say, and the MPC's records hold no code-289 observations yet.
- A second pass that accepts tracklets on the pixel test instead of the fit scatter should recover the fast movers; how many of those are unknown?
- An independent linker run on the same catalogues should reproduce the {len(ok)} tracks.

## Reproduce

Code, the full catalogue and every detection are in `{code}/`; `README.md` there gives the order of the stages and the commands. Inputs are the public Roman products for program 1083 (three visits), fetched anonymously over HTTPS, plus the JPL and IMCCE web services queried on 2026-12-09/10. `summary.json`, written by `k_final2.py`, holds the numbers quoted above, with these exceptions: the 17.6 million source count is printed by `k_orphans.py`; the cutout times come from the exposure table; "six of eight" is from looking at the cutouts; and the counts of exposures added after the first run (13 tracks, 110 exposures for 50 objects, 300 tracklets drawn) are from the download log described in the README. The numbers added on 2026-12-10 (ITF, MPChecker, K0087) come from the scripts and outputs under "Checks added 2026-12-10" in the README, not from `summary.json`.

## Corrections

- 2026-12-10: `data_inputs` showed an unfilled placeholder in place of the number of L2 images ({S['n_images']}); fixed. Added the MPC Isolated Tracklet File and MPChecker checks to the known-object check, with the independent Pan-STARRS detection of K0087 (Evidence) and the lost-object caveat (Confidence); updated Open questions to match. Scripts and outputs for these checks are in the code folder (README, "Checks added 2026-12-10"). The count of {N} is unchanged.
- 2026-12-10 (second update): `known_check` said the comparison of every track with the ITF tracklets included the observing site's position; only the K0087 match did, and the all-track comparison was made from the geocentre. The code README named `k_known.py` as the writer of `k/jpl_roman.csv`; it is `k_match.py`. No number changed.
"""
os.makedirs(os.path.join(root, code), exist_ok=True)
os.makedirs(os.path.join(root, assets), exist_ok=True)
with open(os.path.join(root, "findings", ID + ".md"), "w", encoding="utf-8", newline="\n") as f:
    f.write("---\n" + yaml.safe_dump(meta, sort_keys=False, allow_unicode=True, width=1000) + "---\n" + body)
for k in (1, 2, 3):
    shutil.copy(f"k/cut_{fl.oid}/epoch{k}.webp", os.path.join(root, assets, f"epoch{k}.webp"))
for f in ("catalog.csv", "detections_unmatched.csv", "detections_known.csv", "summary.json"):
    shutil.copy(os.path.join("k/out2", f), os.path.join(root, code, f))
for f, _ in scripts:
    shutil.copy(os.path.join("tools", f), os.path.join(root, code, f))
for f, _ in outputs:
    shutil.copy(os.path.join("k", f), os.path.join(root, code, f))
shutil.copy("tools/README_entry.md", os.path.join(root, code, "README.md"))
print("written", ID, "| unmatched", N, "| known", NK, "| short_description chars", len(meta["short_description"]))
