"""Write the Skydex entry (markdown, assets, code folder) from the pipeline outputs.

Usage: python -I k_entry.py <repo_root> [claim_type]
Every number in the text comes from k/out2/summary.json, k/final2_full.parquet or, since the correction of 2026-12-14,
crossmatch_hf.csv (already in the entry's code folder) and the three tables in k/xl written by k_xlists.py and k_shufsum.py.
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
           ("k_mpcheck3.py", "Added 2026-12-10: MPChecker objects missing from the JPL list, projected into Roman's view"),
           ("k_xlists.py", "Added 2026-12-14: compare the unmatched tracks with every other public list of movers in this stare"),
           ("k_shufsum.py", "Added 2026-12-14: time-shuffled control over 11 seeds")]
kept = [("hf_fast_pixcheck.py", "Added 2026-12-12: pixel check of rpinho1's fast movers ROMAN-1083E-097 and -098 (rule fixed before running)"),
        ("hf_fast_pixcheck.csv", "Added 2026-12-12: output of hf_fast_pixcheck.py (object and 12 control tracks each)"),
        ("crossmatch_hf.csv", "Added 2026-12-12: every track matched against rpinho1's Hugging Face release (revision 07a344509baf)")]
xl = [("only_here.csv", "Added 2026-12-14: the 42 unmatched tracks that are in no other list"),
      ("xlists_match.csv", "Added 2026-12-14: output of k_xlists.py, one row per other list"),
      ("shuffle_runs.csv", "Added 2026-12-14: output of k_shufsum.py"),
      ("prediction_test_42.csv", "Added 2026-12-14: for each of the 42, exposures without a catalogue detection, the signal there, and whether it got more exposures after the first run"),
      ("verify.py", "Added 2026-12-14: checks the numbers on this page against the attached files (standard library only)")]
outputs = [("itf_field.csv", "Added 2026-12-10: the 4 ITF tracklets near the field (MPC 80-column fields)"),
           ("itf_k0087.txt", "Added 2026-12-10: output of itf_k0087.py (every K0087/P22qzt7 number quoted)"),
           ("mpcheck_missing_onfield.csv", "Added 2026-12-10: output of k_mpcheck3.py")]

# ---- correction of 2026-12-14: which unmatched tracks are in no other list
HF = pd.read_csv(os.path.join(root, code, "crossmatch_hf.csv"))
inhf = set(HF[HF.hf_id.notna()].oid)
only = u[~u.oid.isin(inhf)]
rec91 = u[u.oid.isin(inhf)]
N42, N91 = len(only), len(rec91)
assert N42 + N91 == N and len(inhf) == 141
XL = pd.read_csv("k/xl/xlists_match.csv")
OH = pd.read_csv("k/xl/only_here.csv")
SH = pd.read_csv("k/xl/shuffle_runs.csv")
assert set(OH.oid) == set(only.oid) and int(XL.of_which_only_here.sum()) == 0 and int(XL.of_which_same_object.sum()) == 0
assert int(SH.slow_sources_in_rpinho1_list.sum()) == int(SH.slow_real_sources.sum())
xfar = XL.sort_values("separation_arcsec_2").iloc[0]
few = only[only.n <= 9]
assert int(XL.set_index("list").unmatched_tracks_on_its_objects["Pinho"]) == N91
nb = only.nblocks.value_counts()
one = only[only.nblocks == 1]
weak = only.sort_values("Z").iloc[0]
short = u[(u.nblocks == 1) & (u.n <= 13)]
assert set(short.oid) <= set(only.oid)
xmin = XL.sort_values("separation_arcsec").iloc[0]
slow_lists = XL[XL.rate_max_arcsec_h < S["rate_unmatched_confirmed"]["0"]]
hfk = HF[(HF.status != "unmatched") & (HF.catalog_status == "uncataloged_roman_discovery")]
assert sorted(hfk.oid) == ["K0058", "K0101"]
k6 = C[C.oid == "K0006"].iloc[0]
assert "K0006" in inhf
k49 = C[C.oid == "K0049"].iloc[0]
pa_ok = (float(ok.pa.min()), float(ok.pa.max()))
n_test42 = int((only.n_nonmember >= 2).sum())
assert int(((only.n_nonmember >= 2) & (only.Z_nonmember >= 3)).sum()) == n_test42
AREA = 0.281
# the four of the 42 outside the prediction test, and the tracks given more exposures after the first run (README, step 3)
MORE13 = ["K0001", "K0023", "K0034", "K0055", "K0115", "K0132", "K0147", "K0164", "K0174", "K0176", "K0178", "K0181", "K0182"]
notest = only[only.n_nonmember < 2].sort_values("oid")
more42 = sorted(set(MORE13) & set(only.oid))
assert weak.oid in set(notest.oid) and int(weak.n_nonmember) == 1 and len(notest) == N42 - n_test42
PT = pd.DataFrame({"oid": only.oid, "exposures_without_catalogue_detection": only.n_nonmember.astype(int),
                   "signal_there_sigma": only.Z_nonmember.round(2), "in_prediction_test": (only.n_nonmember >= 2).map({True: "yes", False: "no"}),
                   "more_exposures_after_first_run": only.oid.isin(MORE13).map({True: "yes", False: "no"})}).sort_values("oid")
PT.to_csv("k/xl/prediction_test_42.csv", index=False, lineterminator="\n")
V42 = float(only.V_est.median())
MEN = "10.5281/zenodo.25025693"

CLAIM_TYPE = sys.argv[2] if len(sys.argv) > 2 else f"new discovery ({N42} candidates) and independent recovery ({N91})"
meta = {
    "id": ID,
    "name": f"{N42} Faint Asteroid Candidates in a Roman Ecliptic Stare",
    "batch_count": int(N42),
    "short_description": f"{N42} faint asteroid candidates in neither of two catalogues nor {len(XL)} other lists, plus {N91} independent recoveries, Roman stare",
    "claim": (f"{N42} candidate asteroids with no match in JPL SB Identification or IMCCE SkyBoT (queried 2026-12-09/10) and in none of {len(XL)} other public lists of movers in these data compared on 2026-12-14, "
              f"each tracked for {only.span.min():.1f}-{only.span.max():.1f} h ({int(nb[1])} of them in one filter block only, median arc {one.span.median():.1f} h) and seen as a moving source in difference images, "
              f"in the Roman WFI ecliptic stare of 2026-09-30 (program 1083). The same search independently recovers {N91} uncatalogued objects first released by rpinho1 on 2026-12-09, and {NK} known asteroids. "
              "Single-night arcs: no orbits, no designations, and most are too faint to follow up."),
    "claim_type": CLAIM_TYPE,
    "status": "candidate",
    "kind": "asteroid-candidates",
    "moving": True,
    "discoverer": "@lbillings-pixel with Claude (Anthropic)",
    "discovered_date": "2026-12-10",
    "viewer": "data-plot",
    "images": {
        "cutouts": [{"src": f"{assets}/epoch{k}.webp", "label": f"Roman WFI F146 · 2026-09-30 {t} UTC · {fl.oid} marked"} for k, t in ((1, "16:38"), (2, "17:25"), (3, "18:06"))],
        "cutout_label": f"Roman WFI F146, data + dumo (N up, E left) · {fl.oid}, the brightest unmatched object (also in rpinho1's release)",
        "fov_arcsec": 56,
        "scale_label": f'56" field; {fl.oid} moves {fl.rate:.1f}"/h',
    },
    "coords": {"ra_deg": 303.122787, "dec_deg": -19.925675, "epoch_mjd": round(float(mjd0 + 6.9 / 24), 4)},
    "identifiers": ["Roman program 1083, visits r0108301001001001001 / r0108301002001001001 / r0108301003001001001", "STScI commissioning dataset K (CAR-916.1, CAR-916.2, CAR-916.3)"],
    "summary_rows": [
        {"label": "tracks", "value": f"{len(ok)} moving objects confirmed in pixels", "dim": f"{len(C)} linked · {len(C) - len(ok)} rejected as a static diffraction spike"},
        {"label": "in no other list", "value": f"{N42} candidates", "dim": f"no match in JPL SB Ident or IMCCE SkyBoT, and not in {len(XL)} other lists of movers in this stare"},
        {"label": "recovered", "value": f"{N91} uncatalogued objects released first by rpinho1", "dim": f"and {NK} known asteroids"},
        {"label": f"the {N42}", "value": f"{only.mag_mean.min():.1f}-{only.mag_mean.max():.1f} AB (median {only.mag_mean.median():.1f})",
         "dim": f"{only.rate.min():.1f}-{only.rate.max():.1f} arcsec/h · {int(nb[1])} seen in one filter block only (median arc {one.span.median():.1f} h)"},
        {"label": "controls", "value": f"{int(SH.tracks.sum())} tracks in {len(SH)} time-shuffled runs, {int(SH.slow_real_sources.sum())} of them slow real objects and {int(SH.chance_tracks.sum())} chance ({SH.chance_tracks.sum() / len(SH):.1f} per run)", "dim": f"against {len(C)} in the real data · 0 tracks moving west"},
        {"label": "field", "value": "RA 303.12° · Dec -19.93°", "dim": "ecliptic latitude 0° · 0.28 deg² · 120 x 294 s over 13.8 h · no dithers"},
    ],
    "viewer_data": {
        "export_pill": f"{len(ok)} movers in one 13.8 h Roman stare · {N42} in no other list",
        "plot": {
            "mode": "scatter", "x_label": "Sky motion (arcsec per hour)", "y_label": "AB magnitude (mean of F146 / F106 / F158 difference-image fluxes)", "invert_y": True,
            "series": [{"label": f"In no other list ({N42})", "color": "#d97706", "style": "points", "points": pts(only)},
                       {"label": f"Unmatched, released first by rpinho1 ({N91})", "color": "#6b7280", "style": "points", "points": pts(rec91)},
                       {"label": f"Known asteroids ({NK})", "color": "#2563eb", "style": "points", "points": pts(kn)}],
        },
    },
    "reproduce": {
        "command": f"python3 {code}/verify.py {code} findings/{ID}.md   # checks this page; the pipeline order is in {code}/README.md",
        "files": [{"path": f"{code}/README.md", "label": "Pipeline order, inputs and commands"},
                  {"path": f"{code}/catalog.csv", "label": f"All {len(C)} tracks: status, positions, motion, magnitudes, pixel-confirmation statistic"},
                  {"path": f"{code}/detections_unmatched.csv", "label": f"Every detection (UTC mid-time, RA, Dec, filter, detector) of the {N} unmatched objects"},
                  {"path": f"{code}/detections_known.csv", "label": f"Every detection of the {NK} objects matched to known asteroids"},
                  {"path": f"{code}/summary.json", "label": "Numbers from the pipeline (k_final2.py)"}]
                 + [{"path": f"{code}/{f}", "label": lab} for f, lab in scripts]
                 + [{"path": f"{code}/{f}", "label": lab} for f, lab in outputs + kept + xl],
        "repo": None,
        "data_inputs": f"Public Roman data at s3://stpubdata/roman/public/1083/ (anonymous): L4 *_cat.parquet for all 2,160 detector-exposures of the three visits (7.8 GB) and {S['n_images']} L2 *_cal.asdf images (about 82 GB; the exposure and detector of each is in README.md); JPL SB Identification, JPL Horizons and IMCCE SkyBoT web services; the MPC Isolated Tracklet File (itf.txt.gz, downloaded 2026-12-10) and MPChecker; for the comparison with other lists, Zenodo records 25075226, 25105944, 25090987 and 25047554 and the attachments of five Skydex entries (named in xlists_match.csv).",
    },
    "credit": {
        "observed_by": "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1083 (CAR-916, PI Hedges)",
        "measured_by": "Roman Science Operations Center pipeline at STScI (L2 images, L4 source catalogues); linking, known-object matching and difference-image photometry by Claude (Anthropic)",
        "found_by": f"The {N42}: Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel. The {N91}: first released by rpinho1 (Hugging Face rpinho1/roman-1083-ecl-moving-objects, 2026-12-09; Zenodo 10.5281/zenodo.25075226), found here independently",
    },
    "data": {
        "survey": "Roman WFI commissioning, program 1083, STScI dataset K (ecliptic field)",
        "release": "Public release of 2026-12-08 on the STScI/AWS open-data bucket (L2 and L4 products as served on 2026-12-09)",
        "usage_rules": "Public, no proprietary period. STScI describes these as commissioning data taken before final focus, with catalogue parameters not tuned for flight data.",
    },
    "known_check": {
        "date": "2026-12-14",
        "sources": [
            "JPL Small-Body Identification API, two-pass, observer placed at Roman's heliocentric position (JPL Horizons, spacecraft -211), three epochs (2026-09-30 16:23, 23:14 and 2026-10-01 06:08 UTC), box +/-0.8 x 0.6 deg, no magnitude limit (queried 2026-12-09/10)",
            "IMCCE SkyBoT cone search, 1 deg radius, geocentric, same three epochs, each position shifted by the Earth-to-Roman parallax (SkyBoT does not accept Roman as an observer) (queried 2026-12-09/10)",
            "Velocity-led search of the same JPL lists (as queried 2026-12-09/10) for known objects up to 20 arcmin from their predicted place",
            "MPC Isolated Tracklet File (downloaded 2026-12-10), every observation within about 4 deg of the field from 2026-09-15 to 10-15, compared with every track for Roman-observatory distances 0.2-8 au (from the geocentre; the observing site's position was added for the K0087 match): 4 tracklets, all Pan-STARRS (F52) on 2026-10-01. Re-checked 2026-12-14 with the MPC observation-status service: all four, including P22qzt7 (= K0087), are still unlinked",
            "MPC MPChecker (queried 2026-12-10), 50 arcmin radius, 2026-09-30.97 UT, code 289 (MPChecker returns geocentric positions for it, so each object was projected into Roman's view for distances 1.2-5 au): of the objects not in the JPL list, three can fall on the footprint; one is 2021 QS12 (already matched, via SkyBoT) and two are lost objects with 3- and 4-day arcs (2018 BM128, 2014 HM323), each similar in motion to several unmatched tracks",
            f"Other lists of movers in this stare, compared position by position on 2026-12-14 (xlists_match.csv): rpinho1 (Hugging Face 2026-12-09 19:45 UTC; Zenodo 10.5281/zenodo.25075226) holds {N91} of the {N} unmatched tracks; Meneguzzo (Zenodo {MEN}, version 1, created 2026-12-09 23:02 UTC, after rpinho1's release and before this entry's first posting on 2026-12-10 07:48 UTC; compared using the text of version 2, 10.5281/zenodo.25047554) holds one of those {N91}, K0006; Mathur (10.5281/zenodo.25105944), Prakash (10.5281/zenodo.25090987) and the Skydex entries roman-1083-12-unlisted-movers, roman-1083-deep-stack-tno-candidates, roman-1083-13-ultrafaint-tnos, roman-1083-tnos-mpc-2026-12-10 and roman-1083-orion-capricornus-tracklets hold none",
            "MPC published observations of 15 of the known objects, queried 2026-12-14: no line from Roman (code 289)",
            "NOT checked: no search of other telescopes' archives for the same objects. Lost objects with short arcs cannot be excluded by position, so the two above are examples, not a complete list",
        ],
        "result": (f"{st['known']} tracks match a known asteroid within 5 arcsec and 1 arcsec/h (median separation {S['known_sep']['0.5']:.2f} arcsec); "
                   f"{st.get('known, orbit offset', 0)} match a known short-arc asteroid in motion but {min(offs):.0f}-{max(offs):.0f} arcsec from its predicted place; {st.get('possibly known', 0)} is a possible match; "
                   f"{N} have no known object within 60 arcsec moving at a similar rate. Of those {N}, {N91} were released first by rpinho1 and {N42} are in no other list found. "
                   f"One of the {N91}, K0087, is the unlinked Pan-STARRS tracklet P22qzt7 in the MPC Isolated Tracklet File (an independent detection, not a known orbit)."),
    },
    "reported_to": "not yet",
}

V1, V5, V9 = Vq["0"], Vq["0.5"], Vq["1"]
missed_fast = [m for m in rec["missed"] if m[2] >= 30]
body = f"""
## Summary

Roman stared at one ecliptic field for 13.8 hours on 2026-09-30. A search of the pipeline's source catalogues finds {len(ok)} moving objects, each confirmed in difference images: {NK} known asteroids and {N} that match no known object.

- **{N91} of the {N} were released first by rpinho1** (Hugging Face, 2026-12-09 19:45 UTC; Zenodo 10.5281/zenodo.25075226), before this entry (2026-12-10 07:48 UTC). They are independent recoveries here, not discoveries.
- **{N42} are in no other public list** found ({len(XL)} compared on 2026-12-14). They are the fainter, shorter tracks: {int(nb[1])} were seen in one filter block only (median arc {one.span.median():.1f} h), {int(nb[2])} in two and {int(nb[3])} in three.

All are single-night arcs with no orbits and no designations.

## Evidence

- **Search.** Stationary sources were removed from the catalogues ({S['n_orphans']:,} detections left). The rest were linked into tracklets inside each filter block, then joined across blocks. Acceptance rule, set from the first shuffled-time runs before any candidate was viewed: fit scatter at most 0.20″ and at least 8 detections filling half the arc (10 and 70% below 3″/h).
- **Control: shuffled time.** The same search with exposure times shuffled inside each block was run with {len(SH)} seeds and gives {', '.join(str(x) for x in SH.tracks)} tracks. {int(SH.slow_real_sources.sum())} of those {int(SH.tracks.sum())} are slow objects (about 0.8″/h) that survive the shuffle; all {int(SH.slow_sources_in_rpinho1_list.sum())} are in rpinho1's list. The other {int(SH.chance_tracks.sum())} are chance: {SH.chance_tracks.sum() / len(SH):.1f} per run, each with {int(SH.max_detections_of_chance_tracks[SH.chance_tracks > 0].min())}-{int(SH.max_detections_of_chance_tracks.max())} detections in one block. The real data give {len(C)}.
- **Control: direction.** All {len(ok)} confirmed tracks move toward position angles {pa_ok[0]:.0f}°-{pa_ok[1]:.0f}°. None moves west, though the search had no preferred direction.
- **Known asteroids recovered blind.** Of {rec['slow_predicted']} known asteroids predicted on a detector and moving slower than 30″/h, {rec['slow_found']} were found, down to V = {rec['slow_found_faintest_V']:.1f} (median offset {S['known_sep']['0.5']:.2f}″).
- **Pixels.** Each track was measured on difference images at the predicted position. {len(ok)} of {len(C)} pass the rule (stacked signal at least 5σ, at least two epochs above 2σ). The one failure, K0182, is a diffraction spike. The same measurement on empty sky passes for {pc['control_tracks_passing']} of {pc['control_tracks']:,} control tracks. After the first run the rule's cosmic-ray clip was revised twice and {len(MORE13)} marginal tracks were given more exposures (`README.md`); {len(more42)} of the {len(MORE13)} are among the {N42} ({", ".join(more42)}).
- **Prediction test.** In exposures where the catalogue did not detect the object, the track alone says where to look. All {nm['unmatched']['Z_ge3']} unmatched objects with two or more such exposures show flux there above 3σ, including {n_test42} of the {N42} (`prediction_test_42.csv`).
- **Independent release.** rpinho1's list of {int(XL.set_index('list').objects['Pinho'])} objects, made from the same catalogues, matches 141 of the {len(ok)} tracks: 50 known and {N91} unmatched (`crossmatch_hf.csv`). It labels two of our known matches, K0058 (2021 RB235) and K0101 (2021 QS12), as uncatalogued.
- **Other lists.** K0006, one of the {N91}, is also the "fast find" of Meneguzzo (Zenodo {MEN}, version 1, created 2026-12-09 23:02 UTC: after rpinho1's release, before this entry), who reports sending positions to the Minor Planet Center on 2026-12-09. We compared the text of version 2 (10.5281/zenodo.25047554), which has the same abstract. No object of {len(XL)} lists sits on any of the {N42}; the nearest position is {xmin.separation_arcsec:.0f}″ away. Extrapolating each track over the whole stare to list objects with the same motion ({int(XL.same_motion_pairs_whole_stare.sum())} pairs) gives none closer than {xfar.separation_arcsec_2:.0f}″ (`xlists_match.csv`).

## Measured

- **The {N42}:** {int(only.n.min())}-{int(only.n.max())} detections (median {only.n.median():.0f}), arcs {only.span.min():.1f}-{only.span.max():.1f} h (median {only.span.median():.1f}), motion {only.rate.min():.1f}-{only.rate.max():.1f}″/h, AB {only.mag_mean.min():.1f}-{only.mag_mean.max():.1f} (median {only.mag_mean.median():.1f}). Listed in `only_here.csv`.
- **The {N91}:** median {rec91.n.median():.0f} detections, median arc {rec91.span.median():.1f} h, AB {rec91.mag_mean.min():.1f}-{rec91.mag_mean.max():.1f} (median {rec91.mag_mean.median():.1f}).
- **Fit scatter:** median {S['fit_rms']['0.5']:.2f}″ for polynomial fits of degree 1 to 3, by arc length. A straight line gives 0.23″, because long arcs curve. K0049 has the largest scatter ({k49.rms:.2f}″) and one detection {k49.maxres:.1f}″ off its track.
- **Catalogue fluxes of movers are too low.** Difference-image flux over catalogue flux is {S['cat_bias_by_trail']['(0, 5]']:.1f} for trails under 5 px and {S['cat_bias_by_trail']['(20, 40]']:.1f} above 20 px.

## Inferred

- **Predicted V** of the {N} unmatched objects: {V1:.1f}-{V9:.1f} (median {V5:.1f}; the {N42} alone: median {V42:.1f}), from V - AB of the matched asteroids (scatter about {vo['f146']['scatter']:.1f} mag).
- **Size (assumption).** At the median distance of the matched objects ({r_h:.2f} au from the Sun), V = {V5:.1f} means H = {H(V5):.1f}, about {1000 * D(V5, 0.15):.0f} m across for albedo 0.15. A 14-hour arc gives no distance.
- **Sky density.** {len(ok)} movers in {AREA} deg² is about {round(len(ok) / AREA, -1):.0f} per deg², at solar elongation 113°. Completeness was not measured.

## Confidence

- **That the tracks are real movers:** high for tracks with many detections. The shuffled runs predict about one chance track of 8-9 detections among the {len(C)}. {len(few)} of the {N42} ({", ".join(few.oid)}) have 9 or fewer detections and rest on the pixel check. {len(short)} unmatched tracks have 13 or fewer detections in a single block, and all are among the {N42}.
- **Weakest track:** {weak.oid} ({int(weak.n)} detections over {weak.span:.2f} h, pixel signal {weak.Z:.1f}σ in {int(weak.n_epochs)} epochs). It is one of {len(notest)} of the {N42} not covered by the prediction test (one such exposure, {weak.Z_nonmember:.1f}σ); the others are {", ".join(o for o in notest.oid if o != weak.oid)}.
- **"In no other list" is not "new".** Lost objects with arcs of a few days cannot be excluded by position; two (2018 BM128, 2014 HM323) could be on the field.

## Left out

- **Fast movers.** Above about 30″/h the search mostly fails: {rec['fast_found']} of {rec['fast_predicted']} known asteroids at 30-45″/h was linked. It also missed two movers in rpinho1's list, ROMAN-1083E-097 (22.4″/h) and -098 (23.3″/h); our pixel check shows -097 but not, by our rule, -098 (`hf_fast_pixcheck.csv`).
- **Movers refused by the acceptance rule.** {rc['sample_passing_pixel_rule']} of {rc['sampled']} sampled refused tracklets pass the pixel rule, so roughly {round(rc['sample_passing_pixel_rule'] / rc['sampled'] * rc['refused_tracklets_n_ge_8'], -1):.0f} real tracklets are not in the catalogue.
- **Slow movers.** Anything slower than about 1″/h is removed with the stationary sources.
- No report to the Minor Planet Center has been made.

## Reproduce

`verify.py` checks the numbers on this page against the attached files. `README.md` gives the pipeline order. Rotation periods for some of these tracks are in skydex.org/roman-ecliptic-stare-rotation.

## Corrections

- 2026-12-10 (twice): added the MPC Isolated Tracklet File and MPChecker checks and K0087's Pan-STARRS detection; fixed a placeholder and two statements.
- 2026-12-12: acknowledged rpinho1's earlier release and added a pixel check of its two fast movers.
- 2026-12-14: after an audit with an independent reviewer, the headline, claim and count now say {N42} candidates in no other list plus {N91} independent recoveries, in place of "{N} candidates". Also corrected: the shuffled-time control was too optimistic (three runs gave {ctl['shuf1']}, {ctl['shuf2']}, {ctl['shuf3']} tracks; {len(SH)} runs give {SH.chance_tracks.sum() / len(SH):.1f} chance tracks per run); the fit scatter is for curved fits; solar elongation is 113°, not 114°; the direction range no longer includes the rejected K0182; the sky density uses 0.281 deg² (about 670 per deg², was 665). Added: the comparison with {len(XL)} other lists, Meneguzzo's report of K0006 (after rpinho1's release, before this entry), K0049's stray detection, the weakest track and `verify.py`. Text shortened.
"""
os.makedirs(os.path.join(root, code), exist_ok=True)
os.makedirs(os.path.join(root, assets), exist_ok=True)
with open(os.path.join(root, "findings", ID + ".md"), "w", encoding="utf-8", newline="\r\n") as f:   # the page is stored with CRLF in the repository
    f.write("---\n" + yaml.safe_dump(meta, sort_keys=False, allow_unicode=True, width=1000) + "---\n" + body)
for k in (1, 2, 3):
    shutil.copy(f"k/cut_{fl.oid}/epoch{k}.webp", os.path.join(root, assets, f"epoch{k}.webp"))
for f in ("catalog.csv", "detections_unmatched.csv", "detections_known.csv", "summary.json"):
    shutil.copy(os.path.join("k/out2", f), os.path.join(root, code, f))
for f, _ in scripts:
    shutil.copy(os.path.join("tools", f), os.path.join(root, code, f))
for f, _ in outputs:
    shutil.copy(os.path.join("k", f), os.path.join(root, code, f))
for f in ("only_here.csv", "xlists_match.csv", "shuffle_runs.csv", "prediction_test_42.csv"):
    shutil.copy(os.path.join("k/xl", f), os.path.join(root, code, f))
shutil.copy("tools/verify_asteroids.py", os.path.join(root, code, "verify.py"))
for f, _ in kept:
    assert os.path.exists(os.path.join(root, code, f)), f   # added by hand on 2026-12-12; already in the repo
shutil.copy("tools/README_entry.md", os.path.join(root, code, "README.md"))
# the repository stores these attachments with LF line ends; local copies made on Windows may carry CRLF
for f in ["catalog.csv", "detections_unmatched.csv", "detections_known.csv", "summary.json", "README.md", "verify.py",
          "only_here.csv", "xlists_match.csv", "shuffle_runs.csv", "prediction_test_42.csv"] + [f for f, _ in scripts + outputs]:
    q = os.path.join(root, code, f)
    b = open(q, "rb").read()
    if b"\r\n" in b:
        open(q, "wb").write(b.replace(b"\r\n", b"\n"))
print("written", ID, "| unmatched", N, "| known", NK, "| short_description chars", len(meta["short_description"]))
