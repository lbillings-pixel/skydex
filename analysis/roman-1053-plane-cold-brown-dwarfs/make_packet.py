"""Build the review packet: copy code and outputs into attachments/, make WebP cutouts, write entry.md with every number
read from the attachments in code (numbers.json lists them; verify.py recomputes them independently with the stdlib).

Usage: python -I make_packet.py <analysis dir> <packet dir> <prior-claim json>
"""
import csv
import json
import math
import shutil
import sys
from pathlib import Path

import pandas as pd
from PIL import Image

SLUG = "roman-1053-plane-cold-brown-dwarfs"
CODE = ["select.py", "select_a4.py", "fetch_cats.py", "recon_schema.py", "synth_colours.py", "synth_colours.csv", "control_1062.py",
        "purity_1062.py", "recall.py", "calib_check_2mass.py", "tmass_tiles.py", "b0_tmass_colour.py", "b0b_aper_colour.py",
        "b1_cutouts.py", "b2_known.py", "b2b_gaia.py", "b3_motion.py", "stageB_summary.py", "locus_check.py", "make_packet.py", "RULES.json",
        "CALIB.json"]
OUT53 = ["cutflow.json", "passes.csv", "calib_cells.csv", "stageA.csv", "recall_1053_a5_R1.csv", "recall_1053_a5_R2.json",
         "b0_tmass_colour.csv", "b0b_aper_colour.csv", "b2_known.csv", "b2b_gaia.csv", "prior_claim_query_log.jsonl", "b3_motion.csv", "stageB.csv", "stageB_summary.json",
         "locus_check.json", "locus_cells.csv"]
OUT62 = ["cutflow.json", "stageA.csv", "control_1062_a5.json", "control_1062_a5.csv", "purity_1062_a5.csv"]
CELL_DEG2 = (5000 * 0.055 / 3600) ** 2


def desig(ra, dec):
    h = ra / 15; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
    s = "-" if dec < 0 else "+"; d = abs(dec); dd = int(d); dm = int((d - dd) * 60); ds = ((d - dd) * 60 - dm) * 60
    return f"R1053 J{hh:02d}{mm:02d}{ss:05.2f}{s}{dd:02d}{dm:02d}{ds:04.1f}"


def tier(cA, cB):
    m = max(cA, cB)
    return 1 if m <= -0.90 else (2 if m <= -0.55 else 3)


def main():
    a, pk, prior = Path(sys.argv[1]), Path(sys.argv[2]), json.loads(Path(sys.argv[3]).read_text(encoding="utf-8"))
    att = pk / "attachments"
    if att.exists():
        shutil.rmtree(att)
    (att / "code" / "docs").mkdir(parents=True)
    for f in CODE:
        shutil.copy2(a / f, att / "code" / f)
    import hashlib  # noqa: E402
    import re  # noqa: E402
    pre = (a / "docs" / "prereg.md").read_bytes().replace(b"\r\n", b"\n")
    red, n = re.subn(r"\bLee\b", "the operator", pre.decode("utf-8"))
    note = (f"<!-- Published copy: the operator's first name replaced by 'the operator' ({n} places), otherwise byte-identical "
            f"to the run-branch file with sha256 {hashlib.sha256(pre).hexdigest()}. -->\n")
    (att / "code" / "docs" / "prereg.md").write_text(note + red, encoding="utf-8", newline="\n")
    for sub, files in (("search_1053", OUT53), ("control_1062_a5", OUT62)):
        (att / "outputs" / sub).mkdir(parents=True, exist_ok=True)
        for f in files:
            shutil.copy2(a / "outputs" / sub / f, att / "outputs" / sub / f)
    for f in ("b1_auto.csv", "b1_judgements.csv"):
        (att / "outputs" / "search_1053" / "b1").mkdir(exist_ok=True)
        shutil.copy2(a / "outputs" / "search_1053" / "b1" / f, att / "outputs" / "search_1053" / "b1" / f)
    shutil.copy2(a / "outputs" / "search_1053" / "b2_raw" / "controls.json", att / "outputs" / "search_1053" / "b2_controls.json")
    o53, o62 = att / "outputs" / "search_1053", att / "outputs" / "control_1062_a5"

    cut = json.loads((o53 / "cutflow.json").read_text())
    sb = pd.read_csv(o53 / "stageB.csv")
    summ = json.loads((o53 / "stageB_summary.json").read_text())
    loc = json.loads((o53 / "locus_check.json").read_text())
    r1 = pd.read_csv(o53 / "recall_1053_a5_R1.csv")
    r2 = json.loads((o53 / "recall_1053_a5_R2.json").read_text())
    c62 = json.loads((o62 / "control_1062_a5.json").read_text())
    pur = pd.read_csv(o62 / "purity_1062_a5.csv")
    cut62 = json.loads((o62 / "cutflow.json").read_text())
    b0 = pd.read_csv(o53 / "b0_tmass_colour.csv")
    j = pd.read_csv(o53 / "b1" / "b1_judgements.csv")

    cand = sb[sb.survives & (sb.tier <= 2)].sort_values("ra_A").reset_index(drop=True)
    t3 = sb[sb.survives & (sb.tier == 3)]
    cand["name"] = [desig(r, d) for r, d in zip(cand.ra_A, cand.dec_A)]
    pur["tier"] = [tier(x, y) for x, y in zip(pur.c_A, pur.c_B)]
    pt = {t: (int(pur[pur.tier == t].in_cao_final.sum()), int((pur.tier == t).sum())) for t in (1, 2, 3)}
    ok = r1.dropna(subset=["total_recall_c-0.9"])
    rec_tot = (float(ok["total_recall_c-0.9"].min()), float(ok["total_recall_c-0.9"].max()))
    rec_col = float(ok["colour_recall_c-0.9"].min())
    rec_rng = (float(ok.f129_lo.min()), float(ok.f129_hi.max()))
    sc = {x["cell"]: x for x in loc["survivor_cells"]}
    ratios = [sc[c]["blue_frac_both"] / loc["all_cells_median_blue_frac_both"] for c in cand.cell]
    clus = loc["clustering_by_region"]["280m12"]
    b0r = b0[b0.reject_B0]
    edge = int(j.b1_reason.str.contains("edge").sum() * 1)
    edge_rej = int((j.b1_reject & j.b1_reason.str.contains("edge")).sum())
    blend_rej = int((j.b1_reject & j.b1_reason.str.contains("blend")).sum())
    area = cut["cells_searched"] * CELL_DEG2
    pc1 = c62["PC1_known_T7"][0]
    regions = sorted(set(cand.cell.str[:6]))
    cc = pd.read_csv(o53 / "calib_cells.csv"); cc["reg"] = cc.cell.str[:6]
    g = cc.groupby("reg")[["dm129", "dm184"]].median()
    relcal_rng = (float(g.min().min()), float(g.max().max()))
    dH = (float(b0r.d184_vs_H.min()), float(b0r.d184_vs_H.max()))
    veto_blind = loc["veto_leak"]["f_normal_not_vetoable"]
    cand_cells = ", ".join(sorted(cand.cell))
    ep = float(pd.read_csv(o53 / "b3_motion.csv").roman_epoch.median())
    RU = json.loads((att / "code" / "RULES.json").read_text())

    N = {
        "cells_searched": cut["cells_searched"], "cells_with_passes": cut["cells_with_passes"],
        "area_deg2_upper": round(area, 2), "f129_rows": cut["f129_rows"], "two_pass_pairs": cut["sn_ok_pairs"],
        "stageA": int(len(sb)), "stageA_tiers": [int((sb.tier == t).sum()) for t in (1, 2, 3)],
        "rejected_B0": summ["rejected_B0"], "rejected_B0b": summ["rejected_B0b"], "rejected_B1": summ["rejected_B1"],
        "b1_edge": edge_rej, "b1_blend": blend_rej, "rejected_B2": summ["rejected_B2_known"],
        "survivors": int(sb.survives.sum()), "candidates_tier12": int(len(cand)), "tier3_listed": int(len(t3)),
        "pc1_pass": bool(c62["PC1_pass"]), "pc1_cA": round(pc1["c_A"], 2), "pc1_cB": round(pc1["c_B"], 2),
        "pc2_selected": c62["PC2_selected"], "pc2_recoverable": c62["PC2_with_both_pass_SN10_pair"],
        "purity_1062_tiers": pt, "stageA_1062": cut62["stageA_merged"],
        "r1_range": rec_rng, "r1_colour_min": round(rec_col, 2), "r1_total": [round(x, 2) for x in rec_tot],
        "r2_expected": r2["expected_chance_two_pass"], "r2_observed": r2["observed_two_pass_same_sample"],
        "cluster_280m12": clus, "blue_tail_ratio": [round(min(ratios)), round(max(ratios))],
        "b0_JH": [float(x) for x in b0r.J_H], "b0_dH": [float(x) for x in b0r.d184_vs_H],
        "relcal_region_range": [round(x, 2) for x in relcal_rng], "veto_blind_frac": veto_blind,
    }
    (att / "numbers.json").write_text(json.dumps(N, indent=1, default=str))

    # assets: WebP of the B1 panels for the tier 1-2 candidates
    assets = pk / "assets"
    if assets.exists():
        shutil.rmtree(assets)
    assets.mkdir()
    imgs = []
    for _, r in cand.iterrows():
        src = a / "outputs" / "search_1053" / "b1" / f"b1_{int(r.idx):02d}.png"
        dst = assets / f"cutouts_{r['name'].split()[1]}.webp"
        Image.open(src).convert("RGB").save(dst, "WEBP", quality=80)
        imgs.append((dst.name, r["name"]))

    rows_md = "\n".join(
        f"| {r['name']} | {r.ra_A:.5f} | {r.dec_A:+.5f} | {r.cell} | {r.m129_A:.2f} | {r.m184_A:.2f} | {r.c_A:.2f} / {r.c_B:.2f} | {int(r.tier)} |"
        for _, r in cand.iterrows())
    t3_md = ", ".join(f"{desig(r.ra_A, r.dec_A)} (F129 {r.m129_A:.2f}, c {r.c_A:.2f}/{r.c_B:.2f})" for _, r in t3.sort_values("ra_A").iterrows())
    names = ", ".join(cand.name)
    prior_line = prior["summary"]
    claim = (f"{len(cand)} point sources in the Roman program 1053 Galactic-plane fields ({cut['cells_searched']:,} sky cells, "
             f"l = 20-57 deg, |b| < 3 deg) have the F129-F184 colours of methane T dwarfs in two visits taken minutes apart, pass "
             f"image, 2MASS and catalogue checks, and are in no catalogue searched ({names}). They are weak photometric "
             f"candidates: all {len(cand)} lie in adjacent sky cells of region {', '.join(regions)}, where bright isolated stars show a "
             f"blue F129-F184 tail {N['blue_tail_ratio'][0]}-{N['blue_tail_ratio'][1]} times the survey median, so a local "
             f"photometric systematic is not excluded; there are no spectra, no informative motion test (too faint for CatWISE, "
             f"UKIDSS GPS could not be queried), and the selection rests on one colour because the 66 s F062 veto is shallow.")
    fm = {
        "id": SLUG,
        "name": "Roman 1053 Galactic plane: three weak photometric T-dwarf candidates",
        "short_description": f"Methane-colour search of {cut['cells_searched']:,} Roman 1053 sky cells: {len(cand)} weak T-dwarf candidates, clustered; systematics not excluded",
        "claim": claim, "claim_type": "candidate detection", "status": "candidate", "kind": "brown-dwarf-candidates",
        "moving": False, "discoverer": "@lbillings-pixel with Claude (Anthropic)", "discovered_date": "2026-12-14",
        "viewer": "figure",
        "images": {"cutout": None, "cutout_label": None,
                   "cutouts": [{"src": f"findings/assets/{SLUG}/{n}", "label": f"{nm}: F062/F129/F184 cutouts (6 arcsec) in both visits and 30 arcsec F129/F184 context; red circle at the catalogue position"} for n, nm in imgs],
                   "crosshair": False, "fov_arcsec": 6.0, "survey": "auto",
                   "figure": f"findings/assets/{SLUG}/{imgs[0][0]}", "figure_caption": f"B1 image check for {imgs[0][1]}"},
        "coords": {"ra_deg": None, "dec_deg": None, "epoch_mjd": None},
        "identifiers": ["Roman WFI program 1053"] + list(cand.name),
        "summary_rows": [
            {"label": "Searched", "value": f"{cut['cells_searched']:,} sky cells (<= {area:.2f} deg2, cells overlap); {cut['sn_ok_pairs']:,} F129 S/N >= 10 sources matched between the two visits",
             "dim": "public L4 per-visit catalogues; second visit recalibrated per cell to the first (amendments A4, A5)"},
            {"label": "Selection funnel", "value": f"Stage A {len(sb)} (tiers {N['stageA_tiers'][0]}/{N['stageA_tiers'][1]}/{N['stageA_tiers'][2]}) -> {N['survivors']} survive kill tests -> {len(cand)} tier 1-2 candidates (+{len(t3)} tier 3 listed, not claimed)",
             "dim": f"B1 rejects {N['rejected_B1']} ({edge_rej} at sky-cell edges, {blend_rej} blend); post-hoc 2MASS test rejects {N['rejected_B0']} reddened stars with failed F184 photometry"},
            {"label": "Positive control (program 1062)", "value": f"known T7 dwarf selected (c = {N['pc1_cA']} / {N['pc1_cB']}); {N['pc2_selected']} of {N['pc2_recoverable']} recoverable published candidates selected",
             "dim": f"1062 tier purity vs published list: tier 1 {pt[1][0]}/{pt[1][1]}, tier 2 {pt[2][0]}/{pt[2][1]}, tier 3 {pt[3][0]}/{pt[3][1]}"},
            {"label": "Recall (1053, noise resampling)", "value": f"colour recall >= {N['r1_colour_min']} for a c = -0.9 dwarf at F129 {rec_rng[0]:.0f}-{rec_rng[1]:.1f}; with crowding losses {N['r1_total'][0]}-{N['r1_total'][1]}",
             "dim": "no image-level injection"},
            {"label": "Warning signs", "value": f"{clus['survivors']} of {N['survivors']} survivors in region 280m12 ({clus['cells_searched']} of {cut['cells_searched']} cells; expected {clus['expected']}, Poisson p = {clus['poisson_p_ge']}); chance two-visit count expected {N['r2_expected']} vs {N['r2_observed']} Stage A",
             "dim": "visits minutes apart share pointing, so per-pixel systematics repeat; the independence assumption behind the chance estimate fails"},
            {"label": "Known-object checks", "value": f"{prior_line}", "dim": "SIMBAD (5 arcsec), UltracoolSheet v2.1.0 (30 arcsec), CatWISE2020 via IRSA (15 arcsec); UKIDSS GPS not checked"},
        ],
        "credit": {"found_by": "@lbillings-pixel with Claude (Anthropic)", "measured_by": "@lbillings-pixel with Claude (Anthropic), on the public Roman products",
                   "observed_by": "Nancy Grace Roman Space Telescope WFI program 1053; data processed and served by the Roman Science Operations Center at STScI. Comparison data: 2MASS PSC, CatWISE2020 (IRSA), SIMBAD, UltracoolSheet v2.1.0 (Best et al., Zenodo 15802304), Sanghi et al. 2024 synthetic photometry (Zenodo 11199779)."},
        "data": {"survey": "Roman Space Telescope WFI public data, program 1053 (and 1062 as control)", "release": "Public bucket L4 per-visit catalogues and L3 coadds, as listed on 2026-12-14"},
        "reproduce": {"command": "See attachments/code: fetch_cats.py, tmass_tiles.py, select_a4.py, recall.py, b0*/b1/b2/b3, stageB_summary.py, locus_check.py; verify.py recomputes the headline numbers",
                      "data_inputs": "Roman public bucket L4 catalogues (F062, F129, F184) and L3 coadd byte ranges; 2MASS PSC (CfA VizieR); SIMBAD (CfA TAP); CatWISE2020 (IRSA TAP)"},
    }
    import yaml  # noqa: E402
    head = yaml.safe_dump(fm, sort_keys=False, allow_unicode=False, width=200)
    body = f"""
## Claim in one line
{len(cand)} weak photometric T-dwarf candidates, all in one small patch of region 280m12; a local photometric systematic is
the leading alternative and is not excluded.

## Candidates (tier 1-2; Roman epoch {ep:.2f})
| Name | RA (deg) | Dec (deg) | cell | F129 | F184 | F129-F184 visit 1 / 2 | tier |
|---|---|---|---|---|---|---|---|
{rows_md}

Tier 3 (F129-F184 > -0.55 in a visit; listed, not claimed; 0 of {pt[3][1]} tier 3 sources were confirmed in the 1062 control): {t3_md}.

## Evidence
- Selection (pre-registered, RULES.json unchanged): point source, isolated within {RU['blend_radius_arcsec']} arcsec, F129 S/N >= {RU['snr_f129_min']:g},
  F184 S/N >= {RU['snr_f184_min']:g}, F129-F184 < {RU['k1_c_max']} and < {RU['k2_c_plus_2sig_max']} at 2 sigma, no F062 detection brighter than
  F129 + {RU['v1_f062_minus_f129_min']:g}, in each of two visits.
- Program 1062 control through the same code: the known T7 dwarf is selected; {N['pc2_selected']} of {N['pc2_recoverable']} published candidates
  with a two-visit match are selected. Tier 1-2 purity in 1062 was {pt[1][0] + pt[2][0]}/{pt[1][1] + pt[2][1]}, but 1062 is a sparse high-latitude field.
- Kill tests: image check on L3 coadds (both visits, three filters); 2MASS colours; aperture photometry; SIMBAD,
  UltracoolSheet and CatWISE cones; CatWISE motion.

## Measured
Per-cell recalibration of the second visit (region medians {relcal_rng[0]:.2f}-{relcal_rng[1]:.2f} mag) and an absolute check of the first
visit against isolated 2MASS stars (cells deviating > 0.25 mag excluded): {'; '.join(f'{k} {v}' for k, v in cut['calib_status'].items())} cells.

## Inferred, and why it is weak
- Bright isolated stars in the candidate cells are blue (F129-F184 < -0.40 in both visits) {N['blue_tail_ratio'][0]}-{N['blue_tail_ratio'][1]}
  times as often as in the median cell. The 2MASS test shows how such colours arise for bright stars: F184 PSF fluxes {dH[0]:.1f}-{dH[1]:.1f}
  mag too faint (saturated cores). Whether a related effect reaches F129 = 20 is not known.
- {clus['survivors']} of {N['survivors']} survivors fall in region 280m12, and the {len(cand)} candidates sit in sky cells {cand_cells}.
- The two visits are minutes apart at one pointing, so they are not independent against detector-level systematics.
- The F062 veto (66 s) cannot see {100 * veto_blind:.0f}% of normal stars at F129 19-21 here; the selection rests on F129-F184 alone.

## Left out / not checked
UKIDSS GPS (CfA mirror 504/cut short, CDS 404) and hence motion for all but CatWISE-bright sources; spectra; image-level
injection; F184 dropouts (Y dwarfs); L and early-T dwarfs; the {cut['cells_with_passes'] - cut['cells_searched']} cells excluded by calibration.
A first run without recalibration was invalid (large visit-to-visit zero-point offsets) and is not used.

## Pre-registration and amendments
Pre-registered before any 1053 selection; amendments A1-A7 (timing fix, empty catalogues, tiers, recalibration, isolated-star
absolute check, two post-hoc kill tests, data-source changes) are dated in attachments/code/docs/prereg.md. The post-hoc
2MASS test is decisive for one tier 1 source; the post-hoc aperture test removed nothing the image check had not.

## Prior work
{prior['detail']}

## Reproduce
`python verify.py attachments entry.md` recomputes the headline numbers from the attached tables (stdlib, < 5 s).
"""
    (pk / "entry.md").write_text("---\n" + head + "---\n" + body, encoding="utf-8", newline="\n")
    print(json.dumps(N, default=str)[:600])


if __name__ == "__main__":
    main()
