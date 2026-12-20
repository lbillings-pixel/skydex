"""Write entry.md from results/. usage: make_page.py <results_dir> <history_url_or_-> <prereg_hash> <out.md>"""
import csv, json, sys
from pathlib import Path
R = Path(sys.argv[1]); S = json.load(open(R / "summary.json")); C = list(csv.DictReader(open(R / "candidates.csv"))); L = json.load(open(R / "sidelobes.json")); NB = json.load(open(R / "neighbours.json")); TR = json.load(open(R / "triplet.json")); GA = {r["source_id"]: r for r in csv.DictReader(open(R / "gaia.csv"))}
e2 = lambda v: "%.1e" % float(v)
e = lambda v: "%.0e" % float(v) if float(v) > 0 else "0"
by = {}
for c in C:
    by.setdefault(c["star"], []).append(c)
CEN = {("149850524", "143.37"): TR["149850524"]["centre"], ("429182005", "130.43"): TR["429182005"]["centre"]}
for c in C:
    c["nu"] = CEN.get((c["tic"], f"{float(c['f']):.2f}"), float(c["f"]))
nu = [c["nu"] for c in C]
A, B, H, K = (by[k] for k in ("TIC 149850524", "TIC 190600952", "HD 161755", "HD 102812")); lo = lambda k, h: L[k]["lobes"][h]; a1 = L["149850524:143.37"]; k1 = L["429182005:130.43"]
T1, T2, PO, AH = TR["149850524"], TR["429182005"], TR["position"], TR["alias_170902706"]; t1a = "{}, {} and {}".format(*T1["amp_ppm"]["61"]); hyp = lambda b: (b["east_north"][0] ** 2 + b["east_north"][1] ** 2) ** .5
gmin = int(min([12] + [hyp(b) for b in NB["149850524"]["freqs"][0]["neighbours"]])); nbr = min(NB["190600952"]["freqs"][0]["neighbours"], key=hyp); n2 = min(NB["190600952"]["freqs"][1]["neighbours"], key=hyp); nd = hyp(nbr)
hn = NB["170902706"]["freqs"][0]["neighbours"]; n10 = sum(hyp(b) < 10 for b in hn); br = min((b for b in hn if hyp(b) < 12), key=lambda b: b["needed_fraction"]); bd = hyp(br); g = GA[K[0]["gaia"]]; vs, rv = float(g["vsini_esphs"]), float(g["rv_amplitude_robust"]); rad = vs * float(K[0]["rotation_d"]) / 50.6
NS = {r["tic"]: r for r in csv.DictReader(open(R / "nss.csv"))}; orb, acc = NS["170902706"], NS["190600952"]; own = [int(s) for c in C for s in c["sectors"].split()]; dbt = list(dict.fromkeys(c["star"] for c in C if c["doubt"])); words = {1: "one", 2: "two", 3: "three"}; p196 = json.load(open(R / "pixels.json"))["411247704"]["combined"][0]["p"]
p0, p1 = 1440 / max(nu), 1440 / min(nu); c40, c80, c160 = (round(100 * S["completeness"][k]) for k in ("40", "80", "160")); n, nt, nr = S["controls"]
near = [b for b in NB["170902706"]["freqs"][0]["neighbours"] if b["needed_fraction"] < 0.5 and (b["east_north"][0] ** 2 + b["east_north"][1] ** 2) ** .5 < 10]; nmin = min(b["needed_fraction"] for b in near)
rows = "\n".join(f"| {c['star']} ({c['other']}) | {c['Tmag']} | {float(c['f']):.2f} | {c['nu']:.2f} | {1440 / c['nu']:.1f} | {c['amp_ppm']} | {c['sectors'].replace(' ', ', ')} | {e(c['p_search'])} | {e2(c['p_without_best'])} | {c['offset_arcsec']} ± {c['offset_err']} | {1440 / (432 - c["nu"]):.1f} |" for c in C)
url = "" if sys.argv[2] == "-" else f"\nCode and history: {sys.argv[2]}"
t = f"""---
id: roap-tess-200s-renson
name: 'Four candidate roAp stars in TESS 200-second images: TIC 149850524, TIC 190600952, HD 161755, HD 102812'
short_description: 'Four catalogued Ap stars show rapid pulsation, with periods near 10-12 minutes, in TESS full-frame data'
claim: 'Four catalogued magnetic-type (Ap) stars show rapid pulsation at {min(nu):.1f}-{max(nu):.1f} cycles per day (periods {p0:.1f}-{p1:.1f} min) in TESS 200-second data, repeated in two or more sectors, and are new candidate rapidly oscillating Ap (roAp) stars. At this cadence each true period could instead be {1440 / (432 - min(nu)):.1f}-{1440 / (432 - max(nu)):.1f} min. We found no earlier report of pulsation at these frequencies. No new spectra were taken. The Ap catalogue marks {words[len(dbt)]} ({", ".join(dbt)}) as doubtful, and HD 102812 is the weakest case.'
claim_type: candidate-detection
status: candidate
kind: variable-star
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-20'
viewer: figure
images:
  figure: findings/assets/roap-tess-200s-renson/spectra.webp
  figure_caption: 'Power divided by local noise, summed over sectors. Dashed: search threshold. Third panel: TIC 190600952 in three sectors the search did not use'
coords:
  ra_deg: {float(A[0]["ra"]):.5f}
  dec_deg: {float(A[0]["dec"]):.5f}
identifiers:
- 'TIC 149850524 (BD-00 2119)'
- 'TIC 190600952 (CD-35 5152)'
- 'HD 161755 (TIC 170902706)'
- 'HD 102812 (TIC 429182005)'
summary_rows:
- label: Search
  value: '{S["searched"]} Ap stars with 200-second light curves and no faster TESS data; {S["cool_searched"]} of type Sr, Cr or Eu'
  dim: '{S["files_searched"]} QLP light curves, sectors 56 and later; {S["files"] - S["files_searched"]} more had under 2,000 usable points; cuts fixed beforehand'
- label: Known roAp stars
  value: '{nr} of {nt} testable ones recovered'
  dim: 'shuffled data: {S["null_detections"][0]} and {S["null_detections"][1]} detections in {S["searched"]} stars'
- label: Sensitivity
  value: '{c40}%, {c80}% and {c160}% of injected signals of 40, 80 and 160 ppm recovered'
- label: Prediction test
  value: 'TIC 190600952: both frequencies found again in sectors 109-111, unused by the search'
  dim: 'p = {e(S["prediction"]["121.53"])} and {e(S["prediction"]["128.53"])}'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic)'
  observed_by: 'NASA TESS; QLP light curves (MIT) and TESScut images from MAST'
data:
  survey: TESS full-frame images, 200 s
  release: 'QLP light curves, sectors {S["sector_range"][0]}-{S["sector_range"][1]} ({min(own)}-{max(own)} for the four stars); TESScut pixels to sector 111'
reproduce:
  command: python verify.py attachments entry.md
---

## Result
| Star | Tmag | Peak found (1/d) | Pulsation frequency (1/d) | Period (min) | Amplitude (ppm) | Sectors searched | p, search | p without best sector | Offset of signal (arcsec, error per axis) | Alias period (min) |
|---|---|---|---|---|---|---|---|---|---|---|
{rows}

Where the peak found is a side lobe of a triplet (next section), the pulsation frequency is the centre of that triplet. Amplitudes and p values are for the peak found; 200-second sampling weakens them. p is the chance of so high a peak at one given frequency in pure noise; the search cut was 1e-8 over about 1e7 trials, and the cut without the best sector was 1e-3.

## Evidence
- **Controls.** The search recovers {nr} of the {nt} known roAp stars whose pulsation should exceed five times the noise ({n} had data); it recovered 27 before amendment A2. Pixel photometry finds the published signals of three known roAp stars within 0.5 pixel of each star. These three were named in advance to replace a first control, HD 196470, which failed (see Coverage).
- **TIC 190600952.** Both frequencies were written down and committed before sectors 109-111 were opened. Both are there: p = {e(S["prediction"]["121.53"])} and {e(S["prediction"]["128.53"])}. This matters most for {float(B[1]["f"]):.2f}, which only just passed the repeat cut in the search data (p = {e2(B[1]["p_without_best"])}, cut 1e-3).
- **TIC 149850524: a rotational triplet.** Three equally spaced peaks fit all sectors: centre {T1["centre"]:.3f} per day, spacing {T1["spacing"]:.3f}, with amplitudes of {t1a} ppm in sector 61. The star's slow variation has a period of {float(A[0]["rotation_d"]):.1f} days, or {T1["frot"]:.3f} per day. A magnetic pulsator whose pulsation axis is tilted to its spin axis gives such a triplet. The search had picked the lower side peak, {float(A[0]["f"]):.2f}.
- **HD 102812: a weaker triplet.** Centre {T2["centre"]:.3f} per day, spacing {T2["spacing"]:.3f}, against a slow variation of {T2["frot"]:.3f} per day ({float(K[0]["rotation_d"]):.2f} days). Read singly, the three peaks have p = {e(T2["p_lobes"][0])}, {e(T2["p_lobes"][1])} and {e(T2["p_lobes"][2])}.
- Both triplet fits are exploratory: they were added after the results were known, following an independent review.

## Caveats
- **Alias.** At 200 s, a frequency f and 432 - f look almost the same. Only small differences in the time stamps separate them. They favour {AH["f"]:.2f} per day for HD 161755 (log-likelihood difference {AH["dlnL"]}; planted signals give {AH["planted_f"][0]} to {AH["planted_f"][1]} if f is true, {AH["planted_alias"][0]} to {AH["planted_alias"][1]} if it is not). For TIC 190600952 and HD 102812 they do not decide it. TIC 149850524 was not tested this way. Faster photometry would settle all four.
- **TIC 149850524: position.** The signal seems to lie {PO["radial"]} arcsec from the star when the whole triplet is fitted (error {PO["err_per_axis"]} per axis) and {A[0]["offset_arcsec"]} when only the strongest peak is. A TESS pixel is 21 arcsec. There is no Gaia source within {gmin:.0f} arcsec, and the spacing points to this star, but the offset is unexplained.
- **TIC 190600952: neighbour and companion.** A Gaia star {nd:.1f} arcsec away and {nbr["dG"]:.1f} mag fainter fits the position of the {float(B[0]["f"]):.2f} signal better than the target does. It would have to vary by {100 * nbr["needed_fraction"]:.1f}%. The {float(B[1]["f"]):.2f} signal excludes it ({n2["sigma"]} sigma) and agrees with the target. Gaia DR4 also finds accelerated motion (significance {float(acc["significance"]):.0f}), so an unseen companion could be the pulsator.
- **HD 161755: crowding.** {n10} faint Gaia stars lie within 10 arcsec; {len(near)} of them could cause the signal by varying less than 50%, the likeliest by {100 * nmin:.1f}%. A brighter one at {bd:.1f} arcsec would need only {100 * br["needed_fraction"]:.2f}% but lies {br["sigma"]} sigma from the signal. Gaia DR4 lists HD 161755 as an astrometric binary ({float(orb["period"]):.0f} ± {float(orb["period_error"]):.0f} days), so the companion could be the pulsator.
- **HD 102812: weakest case.** It has the lowest significance. Gaia gives a line broadening of {vs:.0f} km/s, which with a {float(K[0]["rotation_d"]):.2f}-day rotation would need a star of {rad:.0f} solar radii, far too large. So either the broadening is wrong or the slow period is not the rotation. Gaia's radial velocities also span {rv:.0f} km/s (peak to peak, outliers removed), which may mean a companion.
- **Spectral types** come from old objective-prism catalogues. Renson & Manfroid mark TIC 149850524 and HD 102812 as doubtful. No magnetic field measurement was found for any of the four, but the Bychkov catalogue was not checked.
- **Coverage.** {S["files_missing"]} of {S["files"] + S["files_missing"]} expected light curves were not available, mostly the newest sectors. The known roAp star HD 196470 was among the targets but had none. A planned pixel test of it failed (p = {p196:.2f}) because the star lies at the detector edge.

## Left out
- TIC 2047579911 passed the cuts at 80.47 per day, but it has many strong slower pulsations and is most likely a delta Scuti star. Two more stars were rejected by the frozen rules for the same reason.

## Prior work
Checked on 2026-12-20 (UTC). No report of rapid pulsation in these stars in SIMBAD's reference lists, VSX, Balona 2022, Holdsworth et al. 2021 and 2024, Rolo et al. 2026, arXiv, Zenodo, GitHub repositories, or Skydex with its open PRs. Rolo et al. (arXiv 2604.19255) first used 200-second QLP data for this purpose, on LAMOST stars, and found three. The entry on BPS CS 22959-0126 by @woshuajolk reports a new roAp star from 200-second data. @SinatrasC's entry on three roAp stars uses 2-minute data and other stars. **Not checked:** Rolo's target list (not in the paper), the Bychkov magnetic-field catalogue, Shi 2020, the published Cape Survey paper, ExoFOP, TNS, ADS full text, GitHub code.

## Pre-registration
Cuts, tests and wording were committed before any target light curve was read (commit {sys.argv[3]}). Amendments A1-A7 are in attachments/prereg.md. A2 changed how peaks are listed, before the target search. A3 set the prediction test and the HD 196470 control before any pixel data were downloaded. A4 replaced the position errors after one star's positions had been seen, and was committed after all positions had been computed. A5 replaced the failed control. A6 and A7 added the triplet and alias tests and the corrected frequencies, after the results were known. None changed the detection cut.

## Reproduce
`python verify.py attachments entry.md` checks the page against the attached tables, and the tables against each other (standard library). It does not recompute the triplet amplitudes, the triplet position, the time-stamp test, the HD 196470 pixel test or the Gaia values, which appear in one table only. Unquantified statements are checked only against the page generator. The search needs about 2 GB of public files.
{url}
"""
open(sys.argv[4], "w", encoding="utf8", newline="\n").write(t); print(len(t.split("---", 2)[2].split()), "words in the body")
