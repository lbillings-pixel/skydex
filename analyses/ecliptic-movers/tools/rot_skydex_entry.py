"""Build the Skydex entry `roman-ecliptic-stare-rotation` (findings/<id>.md + findings/code/<id>/) from the R6 outputs.

Every number in the entry is read from outputs/rotation_results/ or stated in docs/05_results_rotation.md.
Usage (from analyses/ecliptic-movers): python -I tools/rot_skydex_entry.py <skydex checkout>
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
    code = repo / "findings" / "code" / ID
    code.mkdir(parents=True, exist_ok=True)
    R = pd.read_csv(OUT / "rotation_objects.csv")
    P = R[R.label_B.isin(["U=2", "U=3"])].copy().sort_values("P_rot_h")
    assert len(P) == 18
    k = R.set_index("oid").loc["K0123"]
    cat_cols = ["oid", "status", "known_name", "label_B", "P_rot_h", "sig_P_rot_h", "amp_mag", "n_seg_sig", "P_or_halfP",
                "peaks_ambiguous", "peak_margin_sigma", "n_alias", "snr_tercile", "H", "D_km_p25", "D_km_p06",
                "col_F106_F146", "col_F158_F146", "dev", "sfr_candidate"]
    P[cat_cols].to_csv(code / "catalog.csv", index=False)
    files = [("catalog.csv", "The 18 rotation periods (U >= 2, headline scheme B): period, amplitude, flags, sizes, colours")]
    copies = [
        (OUT / "rotation_objects.csv", "rotation_objects.csv", "All 187 tracks: selection, labels under the three FAP schemes, H, sizes"),
        (OUT / "fast_fraction.csv", "fast_fraction.csv", "Fast-rotator fraction per size bin and scheme, with intervals"),
        (OUT / "k0123" / "k0123_lightcurve.csv", "k0123_lightcurve.csv", "K0123 = 805180 photometry: JD (UTC, mid-exposure), filter, AB mag, relative mag, phase"),
        (OUT / "hf_lightcurve_check.csv", "hf_lightcurve_check.csv", "Light-curve tests on the independent Hugging Face photometry"),
        (OUT / "crossmatch_report.txt", "crossmatch_report.txt", "Cross-match with the Hugging Face release and other Skydex 1083 entries"),
        (HERE / "docs" / "06_abstract.md", "abstract.md", "Abstract"),
        (HERE / "docs" / "04_prereg_rotation.md", "prereg_rotation.md", "Pre-registration, with the dated log of every deviation (section 11)"),
        (HERE / "docs" / "05_results_rotation.md", "results_rotation.md", "Results note (R6) and cross-match"),
    ]
    for t in ["rot_sample.py", "rot_controls.py", "rot_cutouts.py", "rot_phot.py", "rot_select.py", "rot_period.py",
              "rot_inject_params.py", "rot_eps.py", "rot_horizons.py", "rot_results.py", "rot_crossmatch.py",
              "rot_k0123_export.py"]:
        copies.append((HERE / "tools" / t, t, "Pipeline: " + t))
    for src, name, label in copies:
        shutil.copyfile(src, code / name)
        files.append((name, label))
    plot = json.load(open(OUT / "k0123" / "k0123_phase_plot.json"))
    P_h, sP, amp = float(k.P_rot_h), float(k.sig_P_rot_h), float(k.amp_mag)
    ra, dec, mjd = 302.906403, -19.824477, 61313.9676       # mid-point of K0123's track (live entry catalog.csv)
    rows_md = "\n".join(
        f"| {r.oid} | {'' if pd.isna(r.known_name) else r.known_name} | {r.label_B[2:]} | {r.P_rot_h:.3f} ± {r.sig_P_rot_h:.3f} | "
        f"{r.amp_mag:.2f} | {r.D_km_p25:.2f}–{r.D_km_p06:.2f} |" for r in P.itertuples())
    fm = []
    fm.append("---")
    fm.append(f"id: {ID}")
    fm.append("name: 805180 (2016 CY371)")
    fm.append("batch_count: 18")
    fm.append(f"short_description: {q('Candidate super-fast-spinning asteroid (1.81 h) and 17 more spin periods from one Roman stare')}")
    fm.append("claim: " + q(
        f"Candidate super-fast rotator: main-belt asteroid 805180 (2016 CY371), about 0.8-1.7 km across, rotates in "
        f"{P_h:.3f} ± {sP:.3f} h with a {amp:.2f} mag double-peaked light curve, below the ~2.2 h spin barrier; measured in all "
        f"three filters of the 13.8 h Roman WFI ecliptic stare (program 1083), with 17 further rotation periods (0.6-4.0 h) "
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
        ("lead object", f"805180 (2016 CY371): P = {P_h:.3f} ± {sP:.3f} h", f"{amp:.2f} mag · U = 3 · significant in all 3 filters (7.6 rotations)"),
        ("size", "0.81 km (albedo 0.25) to 1.65 km (0.06)", f"H = {float(k.H):.2f} from this photometry (JPL: {float(k.H_sbdb):.2f})"),
        ("weakest link", "peak count: 3.5σ margin (3σ rule)", "four peaks per turn would mean a normal 3.63 h rotator; four-peak test p = 0.35"),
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
    fm.append("  repo: https://github.com/lbillings-pixel/skydex/tree/b3e653ff54443d47afa8e1b2bf1caaf82eef6b2d/analyses/ecliptic-movers")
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
    fm.append("  date: '2026-12-12'")
    fm.append("  sources:")
    fm.append(f"  - {q('JPL SBDB API, phys-par (rotation period field, from the Asteroid Lightcurve Database): no period for any of the 15 known objects; positive control 1566 Icarus returns 2.2726 h')}")
    fm.append(f"  - {q('ALCDEF database search (alcdef.org, updated 2026-12-12): no matches for 805180 or 2016 CY371; positive control 1566 Icarus returns 52 lightcurve blocks')}")
    fm.append(f"  - {q('arXiv API full-text search for 2016 CY371 and for 805180 + asteroid: 0 results. A general web search was blocked (not checked)')}")
    fm.append(f"  - {q('Identity of the known objects: JPL SB Identification and Horizons, as in roman-ecliptic-stare-asteroids')}")
    fm.append(f"  - {q('Hugging Face release rpinho1/roman-1083-ecl-moving-objects (2026-12-09): same images, independent photometry, no periods published')}")
    fm.append(f"  - {q('Other Skydex entries on program 1083 (@Paulhb7, @Alhwyn, @Belzedar94, @twobitapps, @hparadiz, @Paureel): no overlap with the 187 tracks')}")
    fm.append(f"  - {q('Note: the automatic SkyBoT check is geocentric; from Roman (near L2) 805180 can be shifted by up to about 18 arcmin of parallax (0.01 au baseline at 1.87 au), so it need not be in that cone')}")
    fm.append(f"  result: {q('No published rotation period found: for 805180 in JPL SBDB, ALCDEF or arXiv; for the other 14 known objects in JPL SBDB (3 objects are uncatalogued).')}")
    fm.append(f"reported_to: {q('not yet (ALCDEF light-curve file prepared, not submitted)')}")
    fm.append("---")
    body = f"""
## Summary

**805180 (2016 CY371) is a candidate super-fast rotator.** In the 13.8-hour Roman Space Telescope stare at the ecliptic
of 2026-09-30/10-01, this ~1 km main-belt asteroid brightens and fades twice every {P_h:.3f} ± {sP:.3f} h, by {amp:.2f} mag.
Rubble-pile asteroids larger than about 0.3 km rarely spin faster than ~2.2 h, because faster spin would throw them apart;
the few that do are thought to need internal strength. The period is found separately in each of the three filters
(F146, F106, F158), with no aliases. It is a *candidate* because the double-peaked reading (two maxima per rotation)
passes the pre-registered 3σ rule by only 3.5σ: if the light curve had four maxima per rotation, it would be an ordinary
3.63 h rotator.

The same analysis gives 17 more rotation periods (0.6–4.0 h) for asteroids in the stare. It was pre-registered, and
every departure from the plan is logged (`prereg_rotation.md`, §11).

## Evidence

- **Signal:** a two-harmonic fit at {P_h:.4f} h, significant in each filter segment on its own (Δχ² 560–680 each).
  The empirical false-alarm probability is at the floor of its calibration (3.4e-4, from 2,923 injected constant
  trails). It passes all six registered vetoes against instrumental periods: second aperture, pixel phase, null trails at
  the same frequency, pointing jitter and background, robust (Huber) refit, and leave-one-epoch-out.
- **Double-peaked, not single-peaked:** the single-peaked reading at half the period is worse by Δχ² = 832.
- **Two, not four, peaks:** harmonic 2 (0.073) exceeds harmonic 1 (0.063) by 3.5σ. A fit with harmonics 1–4 at twice the
  period does not improve on the double-peaked fit (p = 0.35 on our photometry, 0.37 on the independent Hugging Face
  photometry). Nothing favours the 3.63 h reading, but this cannot rule it out.
- **What injections say:** of 374 slow variable trails injected and passed through the whole pipeline, 2 were labelled
  fast, both with shapes that break the double-peaked convention; 0 with double-peaked shapes. About 0.4 such leaks are
  expected among the 79 slow objects of its size bin.
- **Null trails beside it:** 3 of 30 reach a raw FAP ≤ 1e-2, and 1 of 30 peaks at its frequency (the veto needs 5).
- **Independent photometry:** the Hugging Face release of the same images (rpinho1) has about 3× our per-epoch scatter.
  It neither confirms nor contradicts the period (p = 0.19 for our period in its data, about what that noise predicts).

## Measured

| object | name | U | P_rot (h) | amplitude (mag) | D (km), albedo 0.25–0.06 |
|---|---|---|---|---|---|
{rows_md}

- P_rot follows the double-peaked convention. Flags ("P or P/2", "peaks ambiguous", aliases), colours and H are in
  `catalog.csv`. 105 of the 187 tracks pass the photometric cut; the other labels are 25 U = 1, 21 lower limits and 41 flat.
- **K0181** (uncatalogued, 0.595 h, 0.41 mag, one segment) is *not* a candidate: its size, 0.23–0.32 km (albedo 0.25),
  straddles the registered 0.3 km cut, and 4 of its 20 control trails peak at the same frequency.
- Magnitudes: forced trailed-PSF photometry on difference images; flux scale within 0.01 mag of the survey catalogue.
- **Reliability from 1,050 injections:**
  - A wrong period occurs in 11/261 at U = 3, and in 0/249 for double-peaked shapes.
  - At U = 2 it occurs in 41/197, and in 8/162 for double-peaked shapes, all of which are flagged "peaks ambiguous".

## Inferred

- **Sizes** use H–G with G = 0.15, and geometry from JPL Horizons as seen from Roman (known objects) or from a
  circular-orbit rate relation (uncatalogued objects; against Horizons it gives sizes within 0.82–1.14× for 68% of
  45 known objects). They are given for albedo 0.25 and 0.06. For
  805180: H = {float(k.H):.2f}, so D = 0.81 km to 1.65 km. JPL's H of {float(k.H_sbdb):.2f} would make it smaller, still
  above 0.3 km.
- **Fast-rotator fraction** (P < 2.2 h, amplitude ≥ 0.1 mag, completeness-corrected): 0.015 at D ≥ 0.3 km (1 of 80)
  and 0.030 over all sizes (N = 102). This is consistent with Pan-STARRS1 (Chang et al. 2019), but each bin rests on
  one object.

## Confidence

- **805180 as a super-fast rotator:** a judgement call; *candidate*. The period is secure. The doubling (whether the
  rotation is 1.81 h or 3.63 h) rests on a 3.5σ peak-count margin, and only an independent light curve, preferably at
  another viewing geometry, can settle it.
- **The other 17 periods:** U = 3 periods are reliable by injection; U = 2 periods, especially those flagged "P or P/2"
  or "peaks ambiguous", may be half or twice the true value.
- **Departures from the plan:** the registered false-alarm calibration failed its own check (50 of 2,923 null trails at
  FAP ≤ 1e-3). The headline uses an empirical recalibration chosen after that failure. With each host left out, it
  runs about 2.5× optimistic for the brightest third of objects. The results as frozen, and under a second remedy, give
  the same fast rotators (`results_rotation.md` §2, §6).

## Left out

- 82 of 187 tracks fail the photometric cut (fewer than 20 usable epochs over 1.7 h at S/N ≥ 10 in one segment).
- Periods longer than about 4 h cannot be measured: a full rotation must fit in one 4.6 h filter segment.
- One object (K0182) was excluded before photometry. The R3 difference-image cutouts were deleted after R5 (re-creatable
  from the public images).

## Open questions

- **805180's period:** does an independent light curve confirm 1.81 h, or show 3.63 h with four maxima? At V ≈ 22
  it needs a 4-m-class telescope or another space observation.
- **K0181:** is its 0.6 h signal from the asteroid, given its control trails? A repeat observation would settle it.

## Reproduce

`README.md` in the code folder lists the pipeline in order: sample, cutouts, photometry, selection, period search,
injections, completeness, sizes, results, cross-match. The code was frozen before the full run; the commits are logged
in `prereg_rotation.md` §11.

## Corrections

- 2026-12-12: first posting.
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

Each script's docstring gives its arguments. `prereg_rotation.md` holds the registered rules and a dated log of every
deviation.
"""
    (code / "README.md").write_text(readme, encoding="utf-8", newline="\n")
    print("wrote", repo / "findings" / f"{ID}.md", "and", len(files) + 1, "files")


if __name__ == "__main__":
    main()
