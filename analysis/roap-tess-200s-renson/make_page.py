"""Write entry.md from results/. usage: make_page.py <results_dir> <history_url_or_-> <prereg_hash> <out.md>"""
import csv, json, sys
from pathlib import Path
R = Path(sys.argv[1]); S = json.load(open(R / "summary.json")); C = list(csv.DictReader(open(R / "candidates.csv"))); L = json.load(open(R / "sidelobes.json")); NB = json.load(open(R / "neighbours.json"))
e = lambda v: "%.0e" % float(v) if float(v) > 0 else "0"
by = {}
for c in C:
    by.setdefault(c["star"], []).append(c)
A, B, H, K = (by[k] for k in ("TIC 149850524", "TIC 190600952", "HD 161755", "HD 102812")); lo = lambda k, h: L[k]["lobes"][h]; a1 = L["149850524:143.37"]; k1 = L["429182005:130.43"]
p0, p1 = min(float(c["period_min"]) for c in C), max(float(c["period_min"]) for c in C); c40, c80, c160 = (round(100 * S["completeness"][k]) for k in ("40", "80", "160")); n, nt, nr = S["controls"]
near = [b for b in NB["170902706"]["freqs"][0]["neighbours"] if b["needed_fraction"] < 0.5 and (b["east_north"][0] ** 2 + b["east_north"][1] ** 2) ** .5 < 10]; nmin = min(b["needed_fraction"] for b in near)
slow = min((b for b in NB["170902706"]["freqs"][1]["neighbours"] if b["needed_fraction"] < 0.01), key=lambda b: b["sigma"]); sd = (slow["east_north"][0] ** 2 + slow["east_north"][1] ** 2) ** .5
rows = "\n".join(f"| {c['star']} ({c['other']}) | {c['Tmag']} | {float(c['f']):.2f} | {1440 / float(c["f"]):.1f} | {c['amp_ppm']} | {c['sectors'].replace(' ', ', ')} | {e(c['p_search'])} | {e(c['p_without_best'])} | {c['offset_arcsec']} ± {c['offset_err']} | {1440 / float(c["alias"]):.1f} |" for c in C)
url = "" if sys.argv[2] == "-" else f"\nCode and history: {sys.argv[2]}"
t = f"""---
id: roap-tess-200s-renson
name: 'Four candidate roAp stars in TESS 200-second images: TIC 149850524, TIC 190600952, HD 161755, HD 102812'
short_description: 'Four catalogued Ap stars show rapid pulsation, with periods near 10-12 minutes, in TESS full-frame data'
claim: 'Four catalogued magnetic-type (Ap) stars show rapid pulsation at {min(float(c["f"]) for c in C):.1f}-{max(float(c["f"]) for c in C):.1f} cycles per day (periods {p0:.1f}-{p1:.1f} min) in TESS 200-second data, repeated in two or more sectors, and are new candidate rapidly oscillating Ap (roAp) stars. At this cadence each true period could instead be {min(1440 / float(c["alias"]) for c in C):.1f}-{max(1440 / float(c["alias"]) for c in C):.1f} min. We found no earlier report of pulsation at these frequencies. No new spectra were taken. HD 102812 is the weakest case.'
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
  dim: '{S["files"]} QLP light curves, sectors 56 and later; cuts fixed beforehand'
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
  release: 'QLP light curves, sectors 56-106 for these stars; TESScut pixels to sector 111'
reproduce:
  command: python verify.py attachments entry.md
---

## Result
| Star | Tmag | f (1/d) | Period (min) | Amplitude (ppm) | Sectors searched | p, search | p without best sector | Offset of signal (arcsec) | Alias period (min) |
|---|---|---|---|---|---|---|---|---|---|
{rows}

Amplitudes are as observed; 200-second sampling weakens them. p is the chance of so high a peak at one given frequency in pure noise; the search cut was 1e-8 over about 1e7 trials.

## Evidence
- **Controls.** The search recovers {nr} of the {nt} known roAp stars bright enough to test ({n} had data). Pixel photometry also finds the published signals of three known roAp stars within 0.5 pixel of each star.
- **TIC 190600952.** Both frequencies were written down and committed before sectors 109-111 were opened. Both are there: p = {e(S["prediction"]["121.53"])} and {e(S["prediction"]["128.53"])}.
- **TIC 149850524.** With the main peak removed, a second peak of similar strength remains at {lo("149850524:143.37", "+2")["f"]:.2f} per day and a weaker one at {lo("149850524:143.37", "+1")["f"]:.2f}. They lie two and one rotation frequencies above the main peak, for the {float(A[0]["rotation_d"]):.1f}-day period of the star's slow variation. An inclined magnetic pulsator produces such spacing. This test was added after seeing the data.
- **HD 102812.** A side peak lies one rotation frequency below the main one (period {float(K[0]["rotation_d"]):.2f} d; power {k1["lobes"]["-1"]["power"]} against a median of {k1["random_median"]} at random offsets). Also added afterwards.
- **Position.** No Gaia star is a likely source for any signal (see Caveats).

## Caveats
- **Alias.** At 200 s, a frequency f and 432 - f look the same. We cannot tell them apart here; faster photometry would.
- **TIC 149850524: position.** The signal lies {A[0]["offset_arcsec"]} ± {A[0]["offset_err"]} arcsec from the star, about half a TESS pixel and more than the measured scatter explains. No Gaia source at that place could cause it, and the spacing by the rotation frequency points to this star. The offset is unexplained.
- **HD 161755: crowding.** {len(near)} faint Gaia stars lie within 10 arcsec; the brightest of them would have to vary by {100 * nmin:.1f}% every {float(H[0]["period_min"]):.0f} minutes. Its light curve also holds a 17.93 per day signal that comes from another star {sd:.0f} arcsec away. Gaia DR4 lists HD 161755 as an astrometric binary (3059 ± 317 days), so the companion could be the pulsator.
- **HD 102812: weakest case.** It has the lowest significance, and Gaia's line broadening of 161 km/s is high for a roAp star. VSX already lists it as a variable of 3.456 days, which matches its rotation, not the rapid signal.
- **Spectral types** come from old objective-prism catalogues. Renson & Manfroid mark TIC 149850524 and HD 102812 as doubtful. No magnetic field measurement was found for any of the four.
- **Coverage.** {S["files_missing"]} of {S["files"] + S["files_missing"]} expected light curves were not available, mostly the newest sectors. The known roAp star HD 196470 was among the targets but had none, so it was never tested.

## Left out
- TIC 2047579911 passed the cuts at 80.47 per day, but it has many strong slower pulsations and is most likely a delta Scuti star. Two more stars were rejected by the frozen rules for the same reason.

## Prior work
Checked on 2026-12-20 (UTC). No report of rapid pulsation in these stars in SIMBAD's reference lists, VSX, Balona 2022, Holdsworth et al. 2021 and 2024, Rolo et al. 2026, arXiv, Zenodo, GitHub repositories, or Skydex with its open PRs. Rolo et al. (arXiv 2604.19255) first used 200-second QLP data for this purpose, on LAMOST stars, and found three. @SinatrasC's entry on three roAp stars uses 2-minute data and other stars. **Not checked:** Rolo's target list (not in the paper), the Bychkov magnetic-field catalogue, the published Cape Survey paper, ADS full text, GitHub code.

## Pre-registration
Cuts, tests and wording were committed before any target light curve was read (commit {sys.argv[3]}). Amendments A1-A6 are in attachments/prereg.md. A2 changed how peaks are listed, before the target search. A4 replaced the position errors after one star's positions had been seen. A6 added the rotation test. None changed the detection cut.

## Reproduce
`python verify.py attachments entry.md` checks the numbers above against the tables (standard library). The search needs about 2 GB of public files.
{url}
"""
open(sys.argv[4], "w", encoding="utf8", newline="\n").write(t); print(len(t.split("---", 2)[2].split()), "words in the body")
