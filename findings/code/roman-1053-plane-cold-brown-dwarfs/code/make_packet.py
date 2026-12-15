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
        "b1_cutouts.py", "b2_known.py", "b2b_gaia.py", "b3_motion.py", "b4_f184_morph.py", "b4_loss.py", "cell_lb.py", "stageB_summary.py", "locus_check.py", "make_packet.py", "RULES.json",
        "CALIB.json"]
OUT53 = ["cutflow.json", "passes.csv", "calib_cells.csv", "stageA.csv", "recall_1053_a5_R1.csv", "recall_1053_a5_R2.json",
         "b0_tmass_colour.csv", "b0b_aper_colour.csv", "b2_known.csv", "b2b_gaia.csv", "prior_claim_query_log.jsonl", "b3_motion.csv", "b4_f184_morph_1053.csv", "b4_loss_1053.json", "cell_lb.csv", "stageB.csv", "stageB_summary.json",
         "locus_check.json", "locus_cells.csv"]
OUT62 = ["cutflow.json", "stageA.csv", "b4_f184_morph_1062.csv", "control_1062_a5.json", "control_1062_a5.csv", "purity_1062_a5.csv"]
CELL_DEG2 = (5000 * 0.055 / 3600) ** 2


def desig(ra, dec):
    # IAU style: truncate, not round
    t = int(ra / 15 * 3600 * 100)  # hundredths of a second of time
    hh, mm, ss = t // 360000, (t // 6000) % 60, (t % 6000) / 100
    s = "-" if dec < 0 else "+"; u = int(abs(dec) * 3600 * 10)  # tenths of an arcsec
    dd, dm, ds = u // 36000, (u // 600) % 60, (u % 600) / 10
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
    import os  # noqa: E402
    import re  # noqa: E402
    names = [x for x in os.environ.get("SKYDEX_REDACT_NAMES", "").split(",") if x.strip()]
    if not names:
        sys.exit("set SKYDEX_REDACT_NAMES (comma-separated personal names to redact from the published prereg copy)")
    pre = (a / "docs" / "prereg.md").read_bytes().replace(b"\r\n", b"\n")
    red, n = re.subn(r"\b(" + "|".join(re.escape(x.strip()) for x in names) + r")\b", "the operator", pre.decode("utf-8"))
    note = (f"<!-- Published copy: a personal name replaced by 'the operator' ({n} places) and any run-branch commit hashes "
            f"replaced by their public-branch equivalents; otherwise identical to the run-branch file with sha256 "
            f"{hashlib.sha256(pre).hexdigest()}. The header time '~19:00' is wrong; amendment A1 "
            f"gives the real times (commit 18:22 UTC). SUP-001 is an internal period label. -->\n")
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
    bl = json.loads((o53 / "b4_loss_1053.json").read_text())
    clb = pd.read_csv(o53 / "cell_lb.csv")
    lr, br = (float(clb.l.min()), float(clb.l.max())), (float(clb.b.min()), float(clb.b.max()))
    def pct(d):
        f = [l / n for n, l in zip(d["n"], d["lost"]) if n]
        return 100 * min(f), 100 * max(f), 100 * sum(d["lost"]) / sum(d["n"])
    bla, blr = pct(bl["all_cells"]), pct(bl["region_294p21"])
    r1 = pd.read_csv(o53 / "recall_1053_a5_R1.csv")
    r2 = json.loads((o53 / "recall_1053_a5_R2.json").read_text())
    c62 = json.loads((o62 / "control_1062_a5.json").read_text())
    pur = pd.read_csv(o62 / "purity_1062_a5.csv")
    cut62 = json.loads((o62 / "cutflow.json").read_text())
    b0 = pd.read_csv(o53 / "b0_tmass_colour.csv")
    j = pd.read_csv(o53 / "b1" / "b1_judgements.csv")
    b4 = pd.read_csv(o53 / "b4_f184_morph_1053.csv")
    b462 = pd.read_csv(o62 / "b4_f184_morph_1062.csv")
    loc_v = loc["veto_leak"]
    sb["name"] = [desig(r, d) for r, d in zip(sb.ra_A, sb.dec_A)]
    pur["tier"] = [tier(x, y) for x, y in zip(pur.c_A, pur.c_B)]
    pt = {t: (int(pur[pur.tier == t].in_cao_final.sum()), int((pur.tier == t).sum())) for t in (1, 2, 3)}
    ok = r1.dropna(subset=["total_recall_c-0.9"])
    rec_tot = (float(ok["total_recall_c-0.9"].min()), float(ok["total_recall_c-0.9"].max()))
    rec_col = float(ok["colour_recall_c-0.9"].min())
    rec_rng = (float(ok.f129_lo.min()), float(ok.f129_hi.max()))
    edge_rej = int((j.b1_reject & j.b1_reason.str.contains("edge")).sum())
    blend_rej = int((j.b1_reject & j.b1_reason.str.contains("blend")).sum())
    area = cut["cells_searched"] * CELL_DEG2
    pc1 = c62["PC1_known_T7"][0]
    rj = b4[b4.reject_B4]
    sat = set(sb.idx[sb.reject_B0])
    rn, rs_ = rj[~rj.idx.isin(sat)], rj[rj.idx.isin(sat)]
    fw = pd.concat([rn.fwhm184_ratio_A, rn.fwhm184_ratio_B])
    fws = pd.concat([rs_.fwhm184_ratio_A, rs_.fwhm184_ratio_B])
    both = int((rj.ext184_A & rj.ext184_B).sum())
    ok4 = r1.dropna(subset=["total_recall_c-0.56"])
    t4 = (float(ok4["colour_recall_c-0.56"].min()), float(ok4["colour_recall_c-0.56"].max()),
          float(ok4["total_recall_c-0.56"].min()), float(ok4["total_recall_c-0.56"].max()))
    t7 = b462.loc[(b462.c_A.round(2) == round(pc1["c_A"], 2)) & (b462.c_B.round(2) == round(pc1["c_B"], 2))].iloc[0]
    b462["in_cao_final"] = pur.in_cao_final.values
    lost62 = int((b462.reject_B4 & b462.in_cao_final).sum())
    clus = loc["clustering_by_region"]["280m12"]
    ep = float(pd.read_csv(o53 / "b3_motion.csv").roman_epoch.median())
    RU = json.loads((att / "code" / "RULES.json").read_text())

    def reason(r):
        note = ""
        if isinstance(r.m062_A, float) and r.m062_A == r.m062_A:
            note = f"; F062 {r.m062_A - r.m129_A:.2f}"
        elif "F062" in str(r.b1_reason):
            note = "; F062 smudge (uncatalogued)"
        if r.b1_reject:
            b1 = r.b1_reason.split(";")[0].replace("at skycell edge", "edge").replace("near skycell edge", "near edge")
            b1 = b1.replace("close pair about 0.5 arcsec (blend), both passes", "blend (pair ~0.5 arcsec, both visits)")
            return "B1 " + b1 + note
        if r.reject_B4:
            extra = "; 2MASS: reddened star, F184 flux wrong" if r.reject_B0 else ""
            vis = "" if (r.ext184_A and r.ext184_B) else " (one visit)"
            return f"B4{vis} {r.fwhm184_ratio_A:.1f}x/{r.fwhm184_ratio_B:.1f}x{extra}{note}"
        return "survives"
    sb["why"] = sb.apply(reason, axis=1)
    n_pass = int(sb.survives.sum()); n_pass12 = int((sb.survives & (sb.tier <= 2)).sum())
    N = {
        "cells_searched": cut["cells_searched"], "cells_with_passes": cut["cells_with_passes"], "area_deg2_upper": round(area, 2),
        "two_pass_pairs": cut["sn_ok_pairs"], "stageA": int(len(sb)), "stageA_tiers": [int((sb.tier == t).sum()) for t in (1, 2, 3)],
        "b1_rejected": int(sb.b1_reject.sum()), "b1_edge": edge_rej, "b1_blend": blend_rej, "b4_rejected": int(sb.reject_B4.sum()),
        "b0_rejected": int(sb.reject_B0.sum()), "survivors_final": int(sb.survives_final.sum()),
        "b4_fwhm_ratio_range": [round(float(fw.min()), 2), round(float(fw.max()), 2)],
        "b4_fwhm_ratio_saturated": [round(float(fws.min()), 2), round(float(fws.max()), 2)], "b4_both_visits": both,
        "r1_t4": [round(x, 2) for x in t4],
        "pc1_pass": bool(c62["PC1_pass"]), "pc1_cA": round(pc1["c_A"], 2), "pc1_cB": round(pc1["c_B"], 2),
        "pc1_b4_kept": not bool(t7.reject_B4), "pc1_fwhm_ratio": [float(t7.fwhm184_ratio_A), float(t7.fwhm184_ratio_B)],
        "pc2_selected": c62["PC2_selected"], "pc2_recoverable": c62["PC2_with_both_pass_SN10_pair"],
        "b4_1062_rejected": int(b462.reject_B4.sum()), "b4_1062_lost_confirmed": lost62, "purity_1062_tiers": pt,
        "r1_range": rec_rng, "r1_colour_min": round(rec_col, 2), "r1_total": [round(x, 2) for x in rec_tot],
        "r2_expected": r2["expected_chance_two_pass"], "r2_observed": r2["observed_two_pass_same_sample"],
        "veto_blind_frac": loc_v["f_normal_not_vetoable"],
        "b4_point_loss_pct_all": [round(x, 1) for x in bla], "b4_point_loss_pct_294p21": [round(x, 1) for x in blr], "cluster_280m12": clus,
    }
    (att / "numbers.json").write_text(json.dumps(N, indent=1, default=str))

    assets = pk / "assets"
    if assets.exists():
        shutil.rmtree(assets)
    assets.mkdir()
    show = sb[sb.survives].sort_values("tier").head(3)
    imgs = []
    for _, r in show.iterrows():
        src = a / "outputs" / "search_1053" / "b1" / f"b1_{int(r.idx):02d}.png"
        dst = assets / f"rejected_{r['name'].split()[1]}.webp"
        Image.open(src).convert("RGB").save(dst, "WEBP", quality=80)
        imgs.append((dst.name, r["name"], r.why))

    tab = "\n".join(f"| {r['name'].split()[1]} | {r.cell} | {r.m129_A:.2f} | {r.c_A:.2f} / {r.c_B:.2f} | {int(r.tier)} | {r.why} |"
                    for _, r in sb.sort_values(["tier", "m129_A"]).iterrows())
    claim = (f"Null result: a search of {cut['cells_searched']:,} Roman program 1053 Galactic-plane sky cells (at most {area:.2f} deg2; "
             f"approximate cell centres (median source position) l = {lr[0]:.1f}-{lr[1]:.1f} deg, b = {br[0]:.1f} to {br[1]:+.1f} deg; {cut['sn_ok_pairs']:,} sources matched between two visits) "
             f"for methane T dwarfs by F129-F184 colour finds no credible candidate. All {len(sb)} two-visit colour selections were rejected: "
             f"{edge_rej} at sky-cell edges, {blend_rej} blend, and {N['b4_rejected']} flagged extended in the F184 catalogue in "
             f"{'both visits' if both == N['b4_rejected'] else 'at least one visit'} (catalogue FWHM {fw.min():.1f}-{fw.max():.1f} times "
             f"field stars, {fws.min():.1f}-{fws.max():.1f} for the {len(rs_)} bright stars rejected by the 2MASS test); the known T7 dwarf of the "
             f"program 1062 control is not flagged ({N['pc1_fwhm_ratio'][0]:.1f}x). The F184-flag rejection was added after the "
             f"results (logged). Colour recall for F129-F184 = -0.9 is at least {N['r1_colour_min']} at F129 "
             f"{rec_rng[0]:.0f}-{rec_rng[1]:.1f} but {N['r1_total'][0]}-{N['r1_total'][1]} after crowding losses; for a T4 colour (-0.56) colour recall is only "
             f"{t4[0]:.2f}-{t4[1]:.2f} ({t4[2]:.2f}-{t4[3]:.2f} with crowding). No image-level injection was run; what was not checked is listed under Caveats.")
    fm = {
        "id": SLUG,
        "name": "Roman 1053 Galactic plane: no methane T dwarfs found by F129-F184 colour",
        "short_description": f"Methane-colour T-dwarf search of {cut['cells_searched']:,} Roman 1053 plane sky cells: null; all {len(sb)} selections rejected",
        "claim": claim, "claim_type": "null-result", "status": "candidate", "kind": "brown-dwarf-search-limits",
        "moving": False, "discoverer": "@lbillings-pixel with Claude (Anthropic)", "discovered_date": "2026-12-14",
        "viewer": "figure",
        "images": {"cutout": None, "cutout_label": None,
                   "cutouts": [{"src": f"findings/assets/{SLUG}/{n}", "label": f"{nm} (rejected; {w})"} for n, nm, w in imgs],
                   "crosshair": False, "fov_arcsec": 6.0, "survey": "auto",
                   "figure": f"findings/assets/{SLUG}/{imgs[0][0]}", "figure_caption": f"{imgs[0][1]}: F062/F129/F184 6 arcsec cutouts in both visits and 30 arcsec context. It passed the image check; rejected because its F184 catalogue entry is flagged extended in both visits"},
        "coords": {"ra_deg": None, "dec_deg": None, "epoch_mjd": None},
        "identifiers": ["Roman WFI program 1053"],
        "summary_rows": [
            {"label": "Searched", "value": "program 1053 sky cells (cells overlap); F129 S/N >= 10 sources in two visits",
             "dim": "public L4 per-visit catalogues; second visit recalibrated per cell to the first, first checked against isolated 2MASS stars"},
            {"label": "Outcome", "value": f"Stage A {len(sb)} (tiers {N['stageA_tiers'][0]}/{N['stageA_tiers'][1]}/{N['stageA_tiers'][2]}); image check rejects {N['b1_rejected']} ({edge_rej} sky-cell edge, {blend_rej} blend); the F184 extended flag rejects the other {N['b4_rejected']}; survivors {N['survivors_final']}",
             "dim": "F184-flag test added after results (amendment A9)"},
            {"label": "Positive control (program 1062)", "value": f"known T7 selected (c = {N['pc1_cA']} / {N['pc1_cB']}), kept by the F184 test; {N['pc2_selected']} of {N['pc2_recoverable']} recoverable published candidates selected",
             "dim": f"tier purity vs published list: tier 1 {pt[1][0]}/{pt[1][1]}, tier 2 {pt[2][0]}/{pt[2][1]}, tier 3 {pt[3][0]}/{pt[3][1]}; the F184 test removes {N['b4_1062_rejected']} sources not in, and {lost62} in, the final candidate list of Cao et al."},
            {"label": "Recall (noise resampling)", "value": "see claim and Caveats",
             "dim": f"no image-level injection; edge losses not included; the F184 test removes a further {bla[0]:.1f}-{bla[1]:.1f}% of point sources ({blr[0]:.1f}-{blr[1]:.1f}% in 294p21)"},
            {"label": "Known objects and prior claims", "value": prior["summary"], "dim": f"for the {n_pass} sources that passed the image and 2MASS checks"},
        ],
        "credit": {"found_by": "@lbillings-pixel with Claude (Anthropic)", "measured_by": "@lbillings-pixel with Claude (Anthropic), on the public Roman products",
                   "observed_by": "Nancy Grace Roman Space Telescope WFI program 1053 (and 1062 as control); data processed and served by the Roman Science Operations Center at STScI. Comparison data: 2MASS PSC, CatWISE2020 (IRSA), Gaia DR3, SIMBAD, UltracoolSheet v2.1.0 (Zenodo 15802304), Sanghi et al. 2024 synthetic photometry (Zenodo 11199779)."},
        "data": {"survey": "Roman Space Telescope WFI public data, program 1053 (and 1062 as control)", "release": "Public bucket L4 per-visit catalogues and L3 coadds, as listed on 2026-12-14"},
        "reproduce": {"command": "See attachments/code (fetch_cats, tmass_tiles, select_a4, recall, b0-b4, stageB_summary, locus_check); verify.py recomputes the headline numbers",
                      "data_inputs": "Roman public bucket L4 catalogues (F062, F129, F184) and L3 coadd byte ranges; 2MASS PSC and Gaia DR3 (CfA VizieR); SIMBAD (CfA TAP); CatWISE2020 (IRSA TAP)"},
    }
    import yaml  # noqa: E402
    head = yaml.safe_dump(fm, sort_keys=False, allow_unicode=False, width=200)
    import os  # noqa: E402
    tip = os.environ.get("SKYDEX_PUB_TIP", "")  # public analysis-branch tip, known only after the run branch is final
    if tip and not re.fullmatch(r"[0-9a-f]{40}", tip):
        sys.exit("SKYDEX_PUB_TIP must be a full 40-character commit hash")
    code_line = (f"\nCode and history: https://github.com/lbillings-pixel/skydex/tree/{tip}/analysis/{SLUG}\n" if tip else "")
    body = f"""
## Result
No credible methane T dwarf; all {len(sb)} two-visit colour selections were rejected (table). A likely mechanism for the
F184-flagged ones, not demonstrated here: a broad F184 entry gets too little PSF flux, so F129-F184 looks methane-blue.

## All Stage A sources and why each was rejected (Roman epoch {ep:.2f})
Legend: B1 = image check (edge distance in coadd px); B4 = F184 catalogue flags extended in both visits, with catalogue
FWHM / field FWHM in visit 1/2; 2MASS = also failed the 2MASS test; F062 = F062-F129 where F062 is detected.

| R1053 | cell | F129 | F129-F184 visit 1 / 2 | tier | rejected by |
|---|---|---|---|---|---|
{tab}

## Evidence
- Pre-registered selection (RULES.json unchanged): F129 point source, isolated within {RU['blend_radius_arcsec']} arcsec, F129 S/N >= {RU['snr_f129_min']:g},
  F184 S/N >= {RU['snr_f184_min']:g}, F129-F184 < {RU['k1_c_max']} and < {RU['k2_c_plus_2sig_max']} at 2 sigma, no F062 detection brighter than F129 + {RU['v1_f062_minus_f129_min']:g}, in each of two visits.
- Program 1062 control, same code: the known T7 dwarf is selected (F184 catalogue FWHM {N['pc1_fwhm_ratio'][0]:.2f}x/{N['pc1_fwhm_ratio'][1]:.2f}x field, not flagged);
  {N['pc2_selected']} of {N['pc2_recoverable']} published candidates with a two-visit match are selected.
- Kill tests: image check on L3 coadds (both visits, three filters); F184 morphology; 2MASS colours; aperture photometry;
  SIMBAD, UltracoolSheet, CatWISE and Gaia DR3 cones; CatWISE motion.

## Caveats
- The F184-flag test (B4) was added after red-team review showed that every survivor shared the signature. It only
  removes sources and keeps the 1062 T7. Without it, {n_pass} colour sources would remain, {n_pass12} of them as blue as tier 1-2.
- Recall covers colour noise and crowding only; a real T dwarf blended in F184 would also be rejected. The B4 rule
  (reject if the F184 catalogue entry is flagged extended in either visit) also removes real point sources: of isolated,
  point-like F129 stars with S/N >= 10, it removes {bla[0]:.1f}-{bla[1]:.1f}% per F129 bin (1 mag; 21-22.5 last) over 16-22.5 across all {bl['cells_used']:,} cells, including the {cut['cells_with_passes'] - cut['cells_searched']} excluded by calibration
  ({bla[2]:.1f}% overall), and {blr[0]:.1f}-{blr[1]:.1f}% in the {bl['cells_294p21']} cells of region 294p21 ({blr[2]:.1f}% overall; b4_loss.py). Recall is lower by about that fraction.
- The two visits are minutes apart at one pointing: not independent against detector-level effects.
- The 66 s F062 veto cannot see {100 * N['veto_blind_frac']:.0f}% of normal stars at F129 19-21 here.
- {clus['survivors']} of the {n_pass} sources that passed the image and 2MASS checks were in region 280m12 ({clus['cells_searched']} of {cut['cells_searched']} cells; Poisson p = {clus['poisson_p_ge']}).
- **Not checked:** UKIDSS GPS (mirror failures), hence motion below CatWISE depth; unWISE, VVV (probably no coverage at
  l > 20 deg) and GitHub in the prior-claim check; spectra; image-level injection; F184 dropouts (Y dwarfs); L and early-T
  dwarfs; the {cut['cells_with_passes'] - cut['cells_searched']} cells excluded by calibration and the {cut['cells_skipped_no_visits']} without two visits; the absolute 2MASS check of the first
  visit in {cut['calib_status']['ok (abs unchecked)']} searched cells (too few isolated 2MASS stars). A first run without recalibration was invalid (large
  visit-to-visit zero-point offsets) and is not used.

## Pre-registration and amendments
Pre-registered in commit ac2192962d9e (Code and history link below) before any 1053 colour was formed. Amendments A1-A9
are dated in attachments/code/docs/prereg.md: A4-A5 (recalibration) after the first Stage A counts, A6 and A9 (2MASS,
aperture and F184-flag tests) after the Stage A table, A7-A8 (data sources, Gaia) after Stage B. The outcome label moved
from "candidate detection" to the pre-registered null result.

## Prior work
{prior['detail']}

## Reproduce
`python verify.py attachments entry.md` recomputes the headline numbers from the attached tables (stdlib, < 5 s).
{code_line}"""
    (pk / "entry.md").write_text("---\n" + head + "---\n" + body, encoding="utf-8", newline="\n")
    print(json.dumps(N, default=str)[:900])


if __name__ == "__main__":
    main()
