"""Write the page and its details file from results/.
usage: make_page.py <results_dir> <history_url_or_-> <prereg_hash> <entry.md> <details.md>"""
import csv, json, sys
from pathlib import Path
R = Path(sys.argv[1])
J = lambda n: json.load(open(R / n, encoding="utf8"))
rd = lambda n: list(csv.DictReader(open(R / n, encoding="utf8")))
S, C, L, NB, TR, AL, PX = J("summary.json"), rd("candidates.csv"), J("sidelobes.json"), J("neighbours.json"), J("triplet.json"), J("alias.json"), J("pixels.json")
GA, NS = {r["source_id"]: r for r in rd("gaia.csv")}, {r["tic"]: r for r in rd("nss.csv")}
OUT = "170902706"  # HD 161755: fails the frozen position rule (A8), not claimed
e, e2 = (lambda v: "%.0e" % float(v)), (lambda v: "%.1e" % float(v))
hyp = lambda b: (b["east_north"][0] ** 2 + b["east_north"][1] ** 2) ** .5
CEN = {("149850524", "143.37"), ("429182005", "130.43")}  # peaks that are side lobes of a triplet
for c in C:
    c["fs"] = f"{float(c['f']):.2f}"
    c["tri"] = (c["tic"], c["fs"]) in CEN
    c["nu"] = TR[c["tic"]]["centre"] if c["tri"] else float(c["f"])
    c["nb"] = next(q for q in NB[c["tic"]]["freqs"] if abs(q["f"] - float(c["f"])) < .02)
    c["al"] = next(q["f"] for q in AL[c["tic"]]["freqs"] if abs(q["f"]["mean"] - float(c["f"])) < .01)
    c["rival"] = min((b for b in c["nb"]["neighbours"] if b["needed_fraction"] < 1), key=lambda b: b["sigma"], default=None)
K = [c for c in C if c["tic"] != OUT]
X = next(c for c in C if c["tic"] == OUT)
A, B, B2, H = (next(c for c in C if c["fs"] == f) for f in ("143.37", "121.53", "128.53", "130.43"))
nu = [c["nu"] for c in K]
dbt = list(dict.fromkeys(c["star"] for c in K if c["doubt"]))
words = {1: "one", 2: "two", 3: "three"}
c40, c80, c160 = (round(100 * S["completeness"][k]) for k in ("40", "80", "160"))
n, nt, nr = S["controls"]
p1, p2 = (e(S["prediction"][k]) for k in ("121.53", "128.53"))
T1, T2, PO = TR["149850524"], TR["429182005"], TR["position"]
g = GA[H["gaia"]]
vs, rv = float(g["vsini_esphs"]), float(g["rv_amplitude_robust"])
rad = vs * float(H["rotation_d"]) / 50.6
own = [int(s) for c in K for s in c["sectors"].split()]
short = S["files"] - S["files_searched"]
p196 = PX["411247704"]["combined"][0]["p"]
amp = lambda t, s: "{}, {} and {}".format(*TR[t]["amp_ppm"][s])
rows = "\n".join(f"| {c['star']} ({c['other']}) | {c['sp']}{c['doubt']} | {c['Tmag']} | {c['nu']:.2f}{'*' if c['tri'] else ''} | {1440 / c['nu']:.1f} | {1440 / (432 - c['nu']):.1f} | {c['amp_ppm']} | {c['sectors'].replace(' ', ', ')} | {e(c['p_search'])} |" for c in K)
url = "" if sys.argv[2] == "-" else f"\nCode and history: {sys.argv[2]}"
page = f"""---
id: roap-tess-200s-renson
name: 'Three candidate roAp stars in TESS 200-second images: TIC 149850524, TIC 190600952, HD 102812'
short_description: 'Three catalogued Ap stars show rapid pulsation, with periods near 10-12 minutes, in TESS full-frame data'
claim: 'Three catalogued magnetic-type (Ap) stars show rapid pulsation at {min(nu):.1f}-{max(nu):.1f} cycles per day (periods {1440 / max(nu):.1f}-{1440 / min(nu):.1f} min) in TESS 200-second data, repeated in two or more sectors, and are new candidate rapidly oscillating Ap (roAp) stars. At this cadence each true period could instead be {1440 / (432 - min(nu)):.1f}-{1440 / (432 - max(nu)):.1f} min. We found no earlier report of this rapid pulsation. No new spectra were taken. The Renson & Manfroid (2009) Ap catalogue marks {words[len(dbt)]} ({", ".join(dbt)}) as doubtful, and HD 102812 is the weakest case.'
claim_type: candidate-detection
status: candidate
kind: variable-star
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-20'
viewer: figure
images:
  figure: findings/assets/roap-tess-200s-renson/spectra.webp
  figure_caption: 'Power divided by local noise, summed over sectors. Dashed: search threshold. Labels mark the strongest peaks, not triplet centres. Third panel: TIC 190600952 in three sectors the search did not use'
coords:
  ra_deg: {float(A["ra"]):.5f}
  dec_deg: {float(A["dec"]):.5f}
identifiers:
- 'TIC 149850524 (BD-00 2119)'
- 'TIC 190600952 (CD-35 5152)'
- 'HD 102812 (TIC 429182005)'
summary_rows:
- label: Search
  value: '{S["searched"]} Ap stars with 200-second light curves and no faster TESS data; {S["cool_searched"]} of type Sr, Cr or Eu'
  dim: '{S["files_searched"]} QLP light curves; cuts fixed beforehand'
- label: Known roAp stars
  value: '{nr} of {nt} testable ones recovered'
  dim: 'shuffled data: {S["null_detections"][0]} and {S["null_detections"][1]} detections in {S["searched"]} stars'
- label: Sensitivity
  value: '{c40}%, {c80}% and {c160}% of injected signals of 40, 80 and 160 ppm detected'
- label: Prediction test
  value: 'TIC 190600952: both frequencies found again in sectors 109-111, unused by the search'
  dim: 'p = {p1} and {p2}'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic)'
  observed_by: 'NASA TESS; QLP light curves (MIT) and TESScut images from MAST'
data:
  survey: TESS full-frame images, 200 s
  release: 'QLP light curves, sectors {S["sector_range"][0]}-{S["sector_range"][1]} ({min(own)}-{max(own)} for the three stars); TESScut pixels to sector 111'
reproduce:
  command: python verify.py attachments entry.md
---

## Result
| Star | Type | Tmag | Frequency (1/d) | Period (min) | Alias period (min) | Amplitude (ppm) | Sectors | p |
|---|---|---|---|---|---|---|---|---|
{rows}

\\* Centre of a triplet; amplitude and p are for its strongest peak. "?" marks a doubtful type. p is the chance of so high a peak at one given frequency in noise; the cut was 1e-8.

## Evidence
- **TIC 190600952:** we committed both frequencies before opening sectors 109-111. Both are there (p = {p1} and {p2}).
- **TIC 149850524:** three peaks {T1["spacing"]:.3f} per day apart match the star's {float(A["rotation_d"]):.1f}-day slow variation. A tilted magnetic pulsator gives such a triplet.
- **HD 102812:** a weaker triplet, spaced {T2["spacing"]:.3f} per day, matches its {float(H["rotation_d"]):.2f}-day variation.

Both triplets were fitted after the results were known.

## Caveats
- **Alias.** At 200 s, f and 432 - f look almost the same. Faster photometry would settle it.
- **TIC 149850524** has an unexplained offset: the signal lies {PO["radial"]} arcsec from the star (error {PO["err_per_axis"]} per axis; a pixel is 21 arcsec). No Gaia source is there.
- **TIC 190600952:** a star {hyp(B["rival"]):.1f} arcsec away fits the {B["fs"]} signal better than the target does, but not the {B2["fs"]} signal. Gaia DR4 finds accelerated motion (significance {float(NS["190600952"]["significance"]):.0f}), so a companion could be the pulsator.
- **HD 102812:** Gaia's line broadening ({vs:.0f} km/s) with a {float(H["rotation_d"]):.2f}-day rotation would need an implausible {rad:.0f} solar radii. VSX, using Gaia DR3, already lists it as a possible delta Scuti, gamma Doradus or SX Phoenicis star with a 3.456-day period.
- No magnetic field measurement was found for any of the three; the Bychkov catalogue was not checked.

## Not claimed
HD 161755 shows a similar signal at {X["fs"]} per day (p = {e(X["p_search"])}), but a faint neighbour fits its position as well as the star does. That fails our pre-registered rule.

## Prior work
Nothing on this rapid pulsation in SIMBAD, VSX, the roAp papers we could read, arXiv, Zenodo, GitHub, or Skydex with its open PRs (2026-12-20). Rolo et al. (arXiv 2604.19255) searched 200-second data of LAMOST stars; their target list was not checked. Other Skydex entries report roAp stars or candidates: BPS CS 22959-0126 (@woshuajolk), three stars by @SinatrasC, TYC 9263-765-1 (@0100001001101111) and UCAC4 301-056063 (@Belzedar94).

## Reproduce
attachments/details.md has all tests, failed checks, sources not checked and amendments. Cuts were committed before any target light curve was read (commit {sys.argv[3]}). `python verify.py attachments entry.md` checks the numbers.
{url}
"""
full = "\n".join(f"| {c['star']} | {c['fs']} | {c['al']['mean']:.4f} | {e(c['p_search'])} | {e2(c['p_without_best'])} | {c['al']['chi2']} / {c['al']['dof']} | {c['offset_arcsec']} ± {c['offset_err']} | {c['nb']['target_sigma']} | {'none' if c['rival'] is None else str(c['rival']['sigma']) + ' (needs ' + format(100 * c['rival']['needed_fraction'], '.1f') + '%)'} |" for c in C)
lob = "\n".join(f"| {k.replace(':', ' | ')} | {v['frot']} | " + " | ".join(str(v["lobes"][h]["chance"]) for h in ("-2", "-1", "+1", "+2")) + " |" for k, v in L.items())
al = "\n".join(f"| {nm} | {TR[k]['f']:.2f} | {TR[k]['dlnL']} | {TR[k]['planted_f'][0]} to {TR[k]['planted_f'][1]} | {TR[k]['planted_alias'][0]} to {TR[k]['planted_alias'][1]} |" for nm, k in (("TIC 190600952", "alias_190600952"), ("HD 161755", "alias_170902706"), ("HD 102812", "alias_429182005")))
tri = "\n".join(f"| {nm} | {T['centre']:.3f} | {T['spacing']:.3f} | {T['frot']:.3f} | {', '.join(e(v) for v in T['p_lobes'])} | " + "; ".join(f"S{s}: {amp(t, s)}" for s in T["amp_ppm"]) + " |" for nm, t, T in (("TIC 149850524", "149850524", T1), ("HD 102812", "429182005", T2)))
q = [(s["sector"], next(f["amp_ppm"] for f in s["freqs"] if f["f"] == 128.53)) for s in PX["190600952"]["sectors"]]
grow, gs = ", ".join(f"{a:.0f}" for _, a in q), ", ".join(str(s) for s, _ in q)
hn = X["nb"]["neighbours"]
n10, n50 = sum(hyp(b) < 10 for b in hn), sum(hyp(b) < 10 and b["needed_fraction"] < .5 for b in hn)
o1, o2 = NS[OUT], NS["429182005"]
unst = " and ".join(c["fs"] for c in C if c["tic"] == "149850524")
det = f"""# Details: rapid pulsation in Renson Ap stars (TESS, 200 s)
Generated by make_page.py from the attached tables.

## All detections that passed the search cuts and have a fast, isolated peak
| Star | Peak (1/d) | Mean over sectors | p, search | p without best sector | Frequency scatter, chi2 / dof | Offset of signal (arcsec, error per axis) | Target, sigma | Nearest possible rival, sigma |
|---|---|---|---|---|---|---|---|---|
{full}

- The search cut was p < 1e-8 (about 1e7 trials); the repeat cut, without the best sector, was 1e-3. {B2["fs"]} per day passed the repeat cut only just.
- Frozen position rule: the signal within 1 pixel (21 arcsec) of the target, and no brighter or equally close alternative. A "rival" is a Gaia star that could make the signal by varying less than 100%. The rule fails for {B["fs"]} (TIC 190600952) and {X["fs"]} (HD 161755). TIC 190600952 stays because {B2["fs"]} passes; HD 161755 has no second frequency, so it is not claimed.
- The frequencies {unst} of TIC 149850524 differ between sectors by more than their formal errors. For 143.37 the triplet may explain that; for 135.95 it is unexplained.

- The {B2["fs"]} signal of TIC 190600952 changes in strength: {grow} ppm in our pixel photometry of sectors {gs}.

## Triplets (exploratory, fitted after the results were known)
| Star | Centre (1/d) | Spacing | Slow variation (1/d) | p of each peak | Amplitudes (ppm) |
|---|---|---|---|---|---|
{tri}

The search had picked one side peak of each. Position of TIC 149850524 from the whole triplet: {PO["radial"]} arcsec off, error {PO["err_per_axis"]} per axis.

## Side-lobe test at 1 and 2 rotation frequencies (exploratory)
Chance of so high a power at a random nearby frequency:

| TIC | Peak | Rotation (1/d) | -2 | -1 | +1 | +2 |
|---|---|---|---|---|---|---|
{lob}

Only 143.37 and 130.43 have side lobes below 1%. None were found for the other four.

## Alias: time-stamp test of f against 432 - f
Log-likelihood difference in favour of f, and what planted signals give:

| Star | f (1/d) | Difference | Planted, f true | Planted, alias true |
|---|---|---|---|---|
{al}

Decisive for neither TIC 190600952 nor HD 102812; it favours f for HD 161755. Not tested: {B2["fs"]} of TIC 190600952, and TIC 149850524.

## Companions and neighbours
- HD 161755: {n10} faint Gaia stars within 10 arcsec, {n50} of which could make the signal by varying less than 50%. Gaia DR4 orbit of {float(o1["period"]):.0f} ± {float(o1["period_error"]):.0f} days.
- HD 102812: Gaia DR4 gives a poorly constrained orbit of {float(o2["period"]):.0f} ± {float(o2["period_error"]):.0f} days (significance {float(o2["significance"]):.1f}). Gaia DR3 radial velocities span {rv:.0f} km/s (peak to peak, outliers removed).

## Controls and coverage
- {n} known roAp stars from Holdsworth et al. 2021 had data. In {nt} the pulsation should exceed five times the noise; {nr} were recovered (27 before amendment A2).
- The first pixel control, HD 196470, failed (p = {p196:.2f}): it lies at the detector edge. Three replacements, named before their pixels were read, all passed.
- {S["files_missing"]} of {S["files"] + S["files_missing"]} expected light curves were not available; {short} more had under 2,000 usable points. HD 196470 was a target without a light curve.
- The sensitivity figures count single detections, before the repeat test.

## Also not claimed
TIC 2047579911 passed the cuts at 80.47 per day, but has many strong slower pulsations: most likely a delta Scuti star. The frozen rules rejected two more stars for the same reason.

## Prior work
Read: SIMBAD reference lists, VSX, Balona 2022, Holdsworth et al. 2021 and 2024, the text of Rolo et al. 2026, arXiv, Zenodo, GitHub repositories, Skydex and its open PRs. Not checked: Rolo's target list, the Bychkov magnetic-field catalogue, Shi 2020, the published Cape Survey paper, ExoFOP, TNS, ADS full text, GitHub code.

## Amendments (full text in prereg.md)
A1 and A2 came before the target search, A3 before any target pixel data. A4 replaced the position errors after one star's positions had been seen, and was committed after all positions had been computed. A5 replaced the failed control and added the frequency-scatter and alias tests. A6 and A7 added the side-lobe, triplet and time-stamp tests after the results were known. A8 applied the frozen position rule, which the draft had overlooked, and removed HD 161755 from the claim. None changed the detection cut.

verify.py does not recompute the doubtful-type flags, the frequency scatter, the triplet amplitudes, the triplet position, the time-stamp test, the HD 196470 pixel test or the Gaia values, which appear in one table only. Prose without numbers is checked only against make_page.py.
"""
open(sys.argv[4], "w", encoding="utf8", newline="\n").write(page)
open(sys.argv[5], "w", encoding="utf8", newline="\n").write(det)
print(len(page.split("---\n", 2)[2].split()), "words in the body;", len(det.split()), "in details.md")
