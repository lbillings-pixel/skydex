"""Build the Skydex entry `roman-ecliptic-stare-rotation` (findings/<id>.md + findings/code/<id>/) from the R6 outputs.

Every number in the entry is read from outputs/rotation_results/ or stated in docs/05_results_rotation.md.
Usage (from analyses/ecliptic-movers): python -I tools/rot_skydex_entry.py <skydex checkout> <commit to pin>

2026-12-14: correction after the audit (bad epoch of K0014/K0074/K0086, flags column, shorter text); see
docs/04_prereg_rotation.md section 11 and tools/rot_badepoch.py.
"""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

ID = "roman-ecliptic-stare-rotation"
HERE = Path(".")
OUT = HERE / "outputs" / "rotation_results"


def q(s):
    return json.dumps(s, ensure_ascii=False)


def main():
    repo = Path(sys.argv[1])
    pin = sys.argv[2]
    assert len(pin) == 40
    code = repo / "findings" / "code" / ID
    code.mkdir(parents=True, exist_ok=True)
    R = pd.read_csv(OUT / "rotation_objects.csv")
    P = R[R.label_B.isin(["U=2", "U=3"])].copy().sort_values("P_rot_h")
    assert len(P) == 18
    k = R.set_index("oid").loc["K0123"]
    cat_cols = ["oid", "status", "known_name", "label_B", "P_rot_h", "sig_P_rot_h", "amp_mag", "n_seg_sig", "P_or_halfP",
                "peaks_ambiguous", "peak_margin_sigma", "n_alias", "snr_tercile", "H", "D_km_p25", "D_km_p06",
                "col_F106_F146", "col_F158_F146", "dev", "sfr_candidate"]
    P["flags"] = [", ".join(x for x, on in (("h", bool(r.P_or_halfP)), ("m", bool(r.peaks_ambiguous)), ("a", r.n_alias > 0)) if on)
                  for r in P.itertuples()]
    assert (P["flags"][P.label_B == "U=2"] != "").all() and (P["flags"][P.label_B == "U=3"] == "").all()
    P[cat_cols + ["flags"]].to_csv(code / "catalog.csv", index=False, lineterminator="\n")
    files = [("catalog.csv", "The 18 rotation periods (U >= 2, headline scheme B): period, amplitude, flags, sizes, colours")]
    copies = [
        (OUT / "rotation_objects.csv", "rotation_objects.csv", "All 187 tracks: selection, labels under the three FAP schemes, H, sizes"),
        (OUT / "fast_fraction.csv", "fast_fraction.csv", "Fast-rotator fraction per size bin and scheme, with intervals"),
        (OUT / "k0123" / "k0123_lightcurve.csv", "k0123_lightcurve.csv", "K0123 = 805180 photometry: JD (UTC, mid-exposure), filter, AB mag, relative mag, phase"),
        (OUT / "hf_lightcurve_check.csv", "hf_lightcurve_check.csv", "Light-curve tests on the independent Hugging Face photometry"),
        (OUT / "crossmatch_report.txt", "crossmatch_report.txt", "Cross-match with the Hugging Face release and other Skydex 1083 entries"),
        (OUT / "bad_epochs.csv", "bad_epochs.csv", "Correction 2026-12-14: epochs with a displaced forced position (sweep of all 105 objects)"),
        (HERE / "tools" / "verify_rotation.py", "verify.py", "Check: recomputes the 805180 numbers and the table from the attached files (standard library only)"),
        (HERE / "docs" / "06_abstract.md", "abstract.md", "Abstract"),
        (HERE / "docs" / "04_prereg_rotation.md", "prereg_rotation.md", "Pre-registration, with the dated log of every deviation (section 11)"),
        (HERE / "docs" / "05_results_rotation.md", "results_rotation.md", "Results note (R6) and cross-match"),
    ]
    for t in ["rot_sample.py", "rot_controls.py", "rot_cutouts.py", "rot_phot.py", "rot_select.py", "rot_period.py",
              "rot_inject_params.py", "rot_eps.py", "rot_horizons.py", "rot_results.py", "rot_crossmatch.py",
              "rot_k0123_export.py", "rot_badepoch.py"]:
        copies.append((HERE / "tools" / t, t, "Pipeline: " + t))
    for src, name, label in copies:
        shutil.copyfile(src, code / name)
        files.append((name, label))
    plot = json.load(open(OUT / "k0123" / "k0123_phase_plot.json"))
    P_h, sP, amp = float(k.P_rot_h), float(k.sig_P_rot_h), float(k.amp_mag)
    ra, dec, mjd = 302.906403, -19.824477, 61313.9676       # mid-point of K0123's track (live entry catalog.csv)
    rows_md = "\n".join(
        f"| {r.oid} | {'' if pd.isna(r.known_name) else r.known_name} | {r.label_B[2:]} | {r.P_rot_h:.3f} ± {r.sig_P_rot_h:.3f} | "
        f"{r.amp_mag:.2f} | {r.D_km_p25:.2f}–{r.D_km_p06:.2f} | {fl} |" for r, fl in zip(P.itertuples(), P["flags"]))
    c74, c86 = P.set_index("oid").loc["K0074"], P.set_index("oid").loc["K0086"]
    Hj = float(k.H_sbdb)
    dj = [1329 / a ** 0.5 * 10 ** (-Hj / 5) for a in (0.25, 0.06)]
    fm = []
    fm.append("---")
    fm.append(f"id: {ID}")
    fm.append("name: 805180 (2016 CY371)")
    fm.append("batch_count: 18")
    fm.append(f"short_description: {q('Candidate super-fast-spinning asteroid (1.81 h) and 17 more spin periods from one Roman stare')}")
    fm.append("claim: " + q(
        f"Candidate super-fast rotator: main-belt asteroid 805180 (2016 CY371), about 0.6-1.7 km across, rotates in "
        f"{P_h:.3f} ± {sP:.3f} h with a {amp:.2f} mag double-peaked light curve, below the ~2.2 h spin barrier; significant in each of "
        f"the three filter segments of the 13.8 h Roman WFI ecliptic stare (program 1083) and found independently in two of them, with 17 further rotation periods (0.6-4.0 h) "
        f"for known and uncatalogued asteroids. Not independently confirmed."))
    fm.append("claim_type: new measurement (rotation periods; no prior period in JPL SBDB for any of the 15 known objects)")
    fm.append("status: candidate")
    fm.append("kind: asteroid-rotation")
    fm.append("moving: true")
    fm.append("discoverer: '@lbillings-pixel with Claude (Anthropic)'")
    fm.append("discovered_date: '2026-12-12'")
    fm.append("viewer: data-plot")
    fm.append("coords:")
    fm.append(f"  ra_deg: {ra}")
    fm.append(f"  dec_deg: {dec}")
    fm.append(f"  epoch_mjd: {mjd}")
    fm.append("identifiers:")
    fm.append("- 805180 (2016 CY371)")
    fm.append("- Roman program 1083, ecliptic stare 2026-09-30/10-01 (Dataset K)")
    fm.append("summary_rows:")
    for lab, val, dim in [
        ("lead object", f"805180 (2016 CY371): P = {P_h:.3f} ± {sP:.3f} h", f"{amp:.2f} mag · U = 3 · significant in all 3 filter segments (7.6 rotations)"),
        ("size", "0.81 km (albedo 0.25) to 1.65 km (0.06)", f"H = {float(k.H):.2f} from this photometry; JPL H = {Hj:.2f} gives {dj[0]:.2f} to {dj[1]:.2f} km"),
        ("weakest link", "peak count: 3.5σ margin (3σ rule of 2026-12-11)", "four peaks per turn would mean a normal 3.63 h rotator; four-peak test p = 0.35"),
        ("periods", "18 at U ≥ 2 (3 at U = 3)", "15 known asteroids, 3 uncatalogued · 105 of 187 tracks analysed"),
        ("fast fraction", "0.015 at ≥ 0.3 km (1 of 80)", "0.030 over all sizes (N = 102) · completeness-corrected"),
        ("controls", "2,923 injected constant trails · 1,050 variable", "false-alarm calibration failed its registered check; recalibrated (disclosed)"),
    ]:
        fm.append(f"- label: {q(lab)}")
        fm.append(f"  value: {q(val)}")
        fm.append(f"  dim: {q(dim)}")
    fm.append("viewer_data:")
    fm.append(f"  export_pill: {q('805180 spins in 1.81 h · candidate super-fast rotator · Roman WFI')}")
    fm.append("  plot: " + json.dumps(plot, ensure_ascii=False))
    fm.append("reproduce:")
    fm.append(f"  command: {q('see findings/code/' + ID + '/README.md (pipeline order and arguments)')}")
    fm.append("  files:")
    fm.append(f"  - path: findings/code/{ID}/README.md")
    fm.append("    label: How to rebuild, in order")
    for name, label in files:
        fm.append(f"  - path: findings/code/{ID}/{name}")
        fm.append(f"    label: {q(label)}")
    fm.append(f"  repo: https://github.com/lbillings-pixel/skydex/tree/{pin}/analyses/ecliptic-movers")
    fm.append("  data_inputs: " + q(
        "Public Roman L2 *_cal.asdf images and L4 *_cat.parquet catalogues of program 1083 at s3://stpubdata/roman/public/1083/ "
        "(anonymous; 463 GB of _cal files streamed and deleted); track list from findings/code/roman-ecliptic-stare-asteroids/; "
        "JPL Horizons (observer 500@-211) and JPL SBDB; Hugging Face dataset rpinho1/roman-1083-ecl-moving-objects (revision 07a344509baf) for the cross-check."))
    fm.append("credit:")
    fm.append(f"  observed_by: {q('NASA Nancy Grace Roman Space Telescope, WFI, program 1083 (STScI commissioning Dataset K); public data from MAST')}")
    fm.append(f"  measured_by: {q('@lbillings-pixel with Claude (Anthropic)')}")
    fm.append(f"  found_by: {q('@lbillings-pixel with Claude (Anthropic)')}")
    fm.append("data:")
    fm.append(f"  survey: {q('Nancy Grace Roman Space Telescope, Wide Field Instrument')}")
    fm.append(f"  release: {q('Program 1083 L2/L4 products, public on MAST / s3://stpubdata (visits r0108301001-003)')}")
    fm.append(f"  usage_rules: {q('Public, non-proprietary archive data')}")
    fm.append("known_check:")
    fm.append("  date: '2026-12-14'")
    fm.append("  sources:")
    fm.append(f"  - {q('JPL SBDB API, phys-par (rotation period field, from the Asteroid Lightcurve Database): no period for any of the 15 known objects; positive control 1566 Icarus returns 2.2726 h')}")
    fm.append(f"  - {q('ALCDEF database search (alcdef.org, updated 2026-12-12): no matches for 805180 or 2016 CY371; positive control 1566 Icarus returns 52 lightcurve blocks')}")
    fm.append(f"  - {q('arXiv API full-text search for 2016 CY371 and for 805180 + asteroid: 0 results. A general web search was blocked (not checked)')}")
    fm.append(f"  - {q('Identity of the known objects: JPL SB Identification and Horizons, as in roman-ecliptic-stare-asteroids')}")
    fm.append(f"  - {q('Hugging Face release rpinho1/roman-1083-ecl-moving-objects (2026-12-09): same images, independent photometry, no periods published')}")
    fm.append(f"  - {q('Other Skydex entries on program 1083 (@Paulhb7, @Alhwyn, @Belzedar94, @twobitapps, @hparadiz, @Paureel): no overlap with the 187 tracks')}")
    fm.append(f"  - {q('Re-checked 2026-12-14: JPL SBDB still has no period for any of the 15 (control 1566 Icarus 2.2726 h); Zenodo search finds no record on the rotation of 805180')}")
    fm.append(f"  - {q('Skydex entry roman-commissioning-mover-rotation-limits (@pmcao, 2026-12-12): 11 distant movers in programs 1020 and 1049, none of these objects')}")
    fm.append(f"  - {q('Note: the automatic SkyBoT check is geocentric; from Roman (near L2) 805180 can be shifted by up to about 18 arcmin of parallax (0.01 au baseline at 1.87 au), so it need not be in that cone')}")
    fm.append(f"  result: {q('No published rotation period found: for 805180 in JPL SBDB, ALCDEF or arXiv; for the other 14 known objects in JPL SBDB (3 objects are uncatalogued).')}")
    fm.append(f"reported_to: {q('not yet (ALCDEF light-curve file prepared, not submitted)')}")
    fm.append("---")
    body = f"""
## Summary

**805180 (2016 CY371) is a candidate super-fast rotator.** In the 13.8-hour Roman stare at the ecliptic of
2026-09-30/10-01, this roughly 1 km main-belt asteroid brightens and fades twice every {P_h:.3f} ± {sP:.3f} h, by {amp:.2f} mag.
Rubble piles larger than about 0.3 km rarely spin faster than about 2.2 h. It is a *candidate* because two maxima per
rotation are preferred over four by only 3.5σ; with four it would be an ordinary 3.63 h rotator.

The same analysis gives 17 more periods (0.6–4.0 h). The plan was registered before the full run, and every departure
is logged in `prereg_rotation.md` §11.

## Evidence for 805180

- **Period:** {P_h:.4f} h from all 81 epochs. F106 alone gives 1.815 ± 0.010 h and F158 alone 1.810 ± 0.010 h. F146 alone
  covers one rotation and gives 1.93 ± 0.06 h. Each filter segment is significant at the joint period (Δχ² 560–680).
- **Not instrumental:** it passes the six registered vetoes (second aperture, pixel phase, null trails at the same
  frequency, jitter and background, robust refit, leave-one-epoch-out). An independent re-fit from the attached light
  curve gives 1.8131 h and 0.264 mag (`verify.py`).
- **Two peaks, not one:** the single-peaked reading at half the period is worse by Δχ² = 832.
- **Two peaks, not four:** harmonic 2 exceeds harmonic 1 by 3.5σ, against a 3σ rule set on 2026-12-11, before the full
  run. A four-peak fit at 3.63 h does not improve on it (p = 0.35). This does not rule 3.63 h out.
- **Injections:** of 374 slow variable trails put through the pipeline, 2 were labelled fast, neither double-peaked.
- **Independent photometry** (rpinho1, same images, 3× our scatter) neither confirms nor contradicts the period.

## Measured

| object | name | U | P_rot (h) | amp. (mag) | D (km) | flags |
|---|---|---|---|---|---|---|
{rows_md}

- Flags: **h** = the period may be half this value; **m** = one peak or two per rotation is undecided (margin below
  3σ), so the period may be off by a factor of two; **a** = alias peaks present. Every U = 2 row carries at least one.
  D is for albedo 0.25–0.06.
- **K0074 and K0086 are corrected** (see Corrections). As first posted: K0074 3.470 ± 0.247 h, 0.15 mag; K0086
  3.767 ± 0.346 h, 0.19 mag.
- Period errors come from a bootstrap whose result depends on run order. In one repeat run some U = 1 errors changed
  by up to 2.5×; the U ≥ 2 errors above changed by at most 15%.
- 105 of 187 tracks pass the photometric cut. The other labels: 25 U = 1, 21 lower limits, 41 flat.
- **K0181** (0.595 h) is *not* a candidate: its size straddles the 0.3 km cut and 4 of its 20 control trails peak at
  the same frequency.
- **Reliability from 1,050 injections:** a wrong period in 11/261 at U = 3 (0/249 for double-peaked shapes) and in
  41/197 at U = 2.

## Inferred

- **Size of 805180:** 0.81–1.65 km from our H = {float(k.H):.2f} (albedo 0.25–0.06). JPL's H = {Hj:.2f} gives
  {dj[0]:.2f}–{dj[1]:.2f} km. Both are above 0.3 km.
- **Fast-rotator fraction** (P < 2.2 h, amplitude ≥ 0.1 mag, completeness-corrected): 0.015 at D ≥ 0.3 km (1 of 80).
  It rests on one object.

## Confidence

- **805180:** the period is secure. Whether the rotation is 1.81 h or 3.63 h rests on the 3.5σ margin; only an
  independent light curve can settle it.
- **The other 17:** U = 3 periods are reliable by injection. U = 2 periods may be half or twice the true value where
  flagged.
- **False-alarm calibration:** the registered calibration failed its own check, and the headline uses an empirical
  recalibration chosen after that. It runs about 2.5× optimistic for the brightest third. The results as frozen give
  the same fast rotators (`results_rotation.md` §2, §6).

## Left out

- 82 tracks fail the photometric cut. Periods longer than about 4 h cannot be measured.

## Reproduce

`README.md` in the code folder lists the pipeline in order. `verify.py` checks the page against the attached files.

## Corrections

- 2026-12-12: first posting.
- 2026-12-14: an audit with an independent reviewer found one bad epoch (detector WFI10, exposure 50), where the
  forced position was about 37 px off the track of K0014, K0074 and K0086 and the photometry measured empty sky. A
  sweep of every epoch of all 105 objects for positions more than 3 px off found no other case (`bad_epochs.csv`). With it
  removed, K0074 and K0086 change as shown: both lose flag m; K0074 also loses h and one of two aliases; K0086 keeps h and a (peak-count margins
  2.3σ → {c74.peak_margin_sigma:.1f}σ and 1.5σ → {c86.peak_margin_sigma:.1f}σ); K0014 stays flat; the other 102 objects are unchanged. This is a
  change after the freeze, logged in `prereg_rotation.md` §11. Also corrected: the table now shows the flags; F146
  alone does not give the period independently; the 3σ peak-count rule dates from 2026-12-11; JPL-based sizes are
  given, and the claim's size range is now 0.6-1.7 km (was 0.8-1.7) to include JPL's H. The Hugging Face
  cross-match files use the first-posted periods: with the corrected period K0086 no longer matches (same period for
  4 of 17, not 5; `results_rotation.md` §10). The corrected tables take the three objects' rows from the rerun and all
  other rows from the first posting, because the period code draws every object's bootstrap from one random stream. The text was shortened; the first posting is in the page history.
"""
    (repo / "findings" / f"{ID}.md").write_text("\n".join(fm) + "\n" + body, encoding="utf-8", newline="\n")
    readme = f"""# {ID}: how to rebuild

Run each step from a checkout with `romankit` (S3 access to the public Roman bucket) installed. The paths below are
relative, and `<k>` is the track list from `findings/code/roman-ecliptic-stare-asteroids/`.

1. `rot_sample.py`: the sample and per-exposure geometry from the track fits alone. `rot_controls.py`: SBDB
   positive controls (none available).
2. `rot_cutouts.py <k> <prereg dir> <boxes> <tmp> all`: streams every L2 `_cal` image (463 GB, deleted as it goes) and
   cuts difference-image boxes for each object and its 40 parallel null tracks.
3. `rot_phot.py`: refits the tracks and runs forced trailed-PSF photometry (objects and null trails).
4. `rot_select.py`: the §2 selection (105 objects).
5. `rot_period.py --empirical-fap`: the period search, the six vetoes and the U labels (headline scheme B).
6. `rot_inject_params.py`, then `rot_phot.py --inject-var`, `rot_period.py --params`, `rot_eps.py`: completeness from
   1,050 injected variable trails.
7. `rot_horizons.py`, `rot_results.py`: geometry, H, sizes, fast fraction (`rotation_objects.csv`, `fast_fraction.csv`).
8. `rot_crossmatch.py`: the Hugging Face release and the other Skydex 1083 entries.
9. `rot_k0123_export.py`: the 805180 light curve (`k0123_lightcurve.csv`) and the plot on the page.
10. Correction of 2026-12-14: `rot_badepoch.py sweep` lists displaced epochs (`bad_epochs.csv`), `apply` marks them
    unusable in a copy of the photometry, steps 5 and 7 are rerun on it, and `splice` keeps every other object's
    published row.
11. `verify.py <this folder> <entry .md>`: standard library only; recomputes the 805180 period, amplitude and tests
    from `k0123_lightcurve.csv` and checks the page's table against `catalog.csv`.

Each script's docstring gives its arguments. `prereg_rotation.md` holds the registered rules and a dated log of every
deviation.
"""
    (code / "README.md").write_text(readme, encoding="utf-8", newline="\n")
    print("wrote", repo / "findings" / f"{ID}.md", "and", len(files) + 1, "files")


if __name__ == "__main__":
    main()
