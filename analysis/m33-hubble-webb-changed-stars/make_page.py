"""Write the page and its details file from the result files. usage: make_page.py <star10632/results> <history url or -> <prereg commit> <entry.md> <details.md>"""
import csv, json, math, re, sys
from pathlib import Path
R = Path(sys.argv[1]); J = lambda n: json.load(open(R / n, encoding="utf8")); rd = lambda n: list(csv.DictReader(open(R / n, encoding="utf8"))); med = lambda v: (sorted(v)[(len(v) - 1) // 2] + sorted(v)[len(v) // 2]) / 2
C, P, L = J("kconv.json"), J("period.json"), J("light.json"); S = (R / "search.txt").read_text(); g = lambda p: [int(x) for x in re.search(p, S).groups()]
tot, first = g(r"testable stars in all (\d+)")[0], g(r"first time .*?\) (\d+)")[0]; v0, mv, left = g(r"class V before the moved test (\d+) \| moved (\d+) \| left (\d+)"); sat = len(re.findall(r"^\s*\d+ .* V  not testable .*sat150 *$", S, re.M)); fa = g(r"class F (\d+)")[0]
row = lambda n: re.search(rf"^\s*{n} (\S+) (\S+) .*?V  not testable\s+(.*)$", S, re.M); h = re.findall(r"-?\d+\.\d\d", row(10632).group(3)); d150, d212, d090 = map(float, h[4:7]); r2 = row(5370); f16 = float(h[0]); d5 = float(re.findall(r"-?\d+\.\d\d", r2.group(3))[4])
W = rd("webb_pairs.csv"); T = {}
for r in W: T.setdefault((r["filter_old"], r["mjd_old"], r["filter_new"], r["tile"]), []).append(r)
def change(v):
    m = lambda r: 2.5 * math.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"])); n = [m(r) for r in v if r["role"] == "neighbour" and float(r["flux_new_uJy"]) > 0]; c = med(n); return m(next(r for r in v if r["role"] == "star")) - c, len(n), max(abs(x - c) for x in n), 1.4826 * med([abs(x - c) for x in n])
K = {k: change(v) for k, v in T.items()}; same = next(v for k, v in K.items() if k[0] == "F150W"); day = {"59809.8": "Aug 2022", "60326.1": "Jan 2024"}; um = {"F090W": "0.9", "F150W": "1.5", "F200W": "2.0", "F335M": "3.4", "F444W": "4.4", "F770W": "7.7", "F212N": "2.1", "F360M": "3.6", "F430M": "4.3"}
tab = "\n".join(f"| {day[k[1]]} | {k[0]} ({um[k[0]]}) | {k[2]} ({um[k[2]]}) | {v[0]:.2f} | {v[1]} | {v[3]:.2f} |" for k, v in sorted(K.items(), key=lambda q: (float(um[q[0][0]]), q[0][1])))
rec = [float(x) for x in re.findall(r"F(?:200W|335M|444W) MJD.*?relative to neighbours -([\d.]+) mag", (R / "second_star.txt").read_text())]; assert len(rec) == 3; he = P["h_aug2017_expected"]; off = f16 - sum(he) / 2; lo, hi = C["fainter_2026"]; k6 = sorted([C["k_2026_own_spectrum"], *C["k_2026_field_stars"]]); n = C["earlier_k_measurements"]; X = [float(r["star_change_since_hubble"]) for r in rd("single_exposures.csv") if r["filter"] == "f150w"]; nb = [r for r in W if r["filter_old"] == "F150W" and r["role"] == "neighbour"]; near = min(math.hypot(float(r["east_arcsec"]), float(r["north_arcsec"])) for r in nb)
f35 = {r["source"]: float(r["flux_uJy"]) for r in rd("fluxes.csv") if r["band"] == "F335M"}; st = abs(2.5 * math.log10(f35["Webb MJD 59810"] / f35["Webb MJD 60326"])); nx = [x[:4] for v in P["next_maximum_if_cycle_goes_on"].values() for x in v]
hist = "" if sys.argv[2] == "-" else f"\nCode and history: {sys.argv[2]}\n"; pr = sys.argv[3]
claim = (f"The luminous red variable star 2MASS J01335316+3038389 in the galaxy M33 has faded far below its earlier range. In Webb images of December 2026 its K magnitude is about {sum(k6) / 3:.1f} (converted from Webb filters), {lo:.1f}-{hi:.1f} mag fainter than the faintest of {n} K measurements from 2003 to 2018. "
         f"At 1.5 micron it lost {same[0]:.2f} mag between January 2024 and December 2026, in the same Webb filter and against {same[1]} neighbouring stars. It is still visible at its old place, so it has not vanished. The star was already known to vary, and our fits give swings of roughly 800-960 days; new is the depth of this fading. "
         "Part of the 1.5 micron drop may be normal pulsation. The cause is open: new dust, an unusually deep minimum or a real loss of light.")
assert "'" not in claim
page = f"""---
id: m33-hubble-webb-changed-stars
name: 'Deep fading of the variable star 2MASS J01335316+3038389 in M33'
short_description: 'A known red variable in M33 is now about 2 magnitudes fainter in K than in any of {n} measurements from 2003 to 2018'
claim: '{claim}'
claim_type: measurement
status: candidate
kind: variable-star
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-24'
viewer: figure
images:
  figure: findings/assets/m33-hubble-webb-changed-stars/fade.webp
  figure_caption: 'Top: the star in 2017, 2024 and 2026 (2.4 arcsec wide, north up; the two Webb images share one brightness scale). Bottom: K magnitudes; the Webb points are converted from other filters'
coords:
  ra_deg: {float(row(10632).group(1)):.5f}
  dec_deg: {float(row(10632).group(2)):.5f}
identifiers:
- '2MASS J01335316+3038389'
- '[HBS2006] 232731'
summary_rows:
- label: K magnitude
  value: '{min(float(r["mag"]) for r in rd("nearinfrared.csv") if r["band"] == "K"):.1f}-{C["faintest_earlier_k"]:.1f} in 2003-2018, about {C["k_2022_own_spectrum"]:.1f} in August 2022, about {sum(k6) / 3:.1f} in December 2026'
  dim: 'Webb values converted from other filters'
- label: Same Webb filter
  value: '{same[0]:.2f} mag fainter at 1.5 micron in December 2026 than in January 2024'
  dim: '{same[1]} neighbours scatter by {same[3]:.2f} mag; largest change {same[2]:.2f} mag'
- label: Since Hubble
  value: '{d150:.1f} mag fainter at 1.5 micron than expected from the August 2017 images'
- label: Search behind it
  value: 'None of {tot:,} bright Hubble stars in two Webb fields has vanished'
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic)'
  observed_by: 'JWST programs 2128, 3436 and 9622; HST program 14610 (PHATTER); UKIRT (Javadi et al. 2011; UHS DR3); Spitzer'
data:
  survey: JWST, HST, UKIRT and Spitzer archives
  release: 'MAST public products and VizieR tables as of 2026-12-24'
known_check:
  date: '2026-12-25'
  sources: [Skydex and its open PRs, SIMBAD, VizieR tables, arXiv, Zenodo, GitHub, VSX]
  result: 'Known as a variable; no report of this fading found'
reproduce:
  command: python verify.py attachments entry.md
---

## Measured
| First date | Filter then (micron) | Filter in Dec 2026 (micron) | Fading (mag) | Comparison stars | Their scatter (mag) |
|---|---|---|---|---|---|
{tab}

Fading is relative to the median of neighbouring stars in the same images. Where the two filters differ, the numbers are only approximate for so red a star.

- **Not an image fault:** {len(X)} single 1.5 micron exposures of December 2026, each aligned on its own, give {min(X):.1f}-{max(X):.1f} mag of fading since Hubble. No star with more than 0.3 of its January 2024 brightness lies within {math.floor(near * 10) / 10:.1f} arcsec. A judge who did not know which star was which saw it as fainter, point-like and with unchanged neighbours.
- **When:** in November 2018 it was still normal (K {P["k_nov2018_seen"]:.1f}). In August 2022 it was already about {C["fainter_2022"]:.1f} mag below its earlier range. From then to January 2024 it changed by only {st:.2f} mag at 3.4 micron, so most of the later fading came after that.

## Inferred
- **Light lost:** between 1.5 and 7.6 micron it now gives {L["factor_1.5_7.6_2022-24_to_Dec 2026"]:.1f} times less light than in 2022-24. So warm new dust has not given the missing light back in this range. Cooler dust may have: there are no usable earlier data at 10-21 micron.
- **Type of star:** published as a photometric red supergiant (Massey et al. 2021). Its K swing of about {P["k_full_swing_all"]:.1f} mag and long period look more like a massive, dusty AGB star. There is no spectrum.

## Caveats
- **The period is uncertain.** UKIRT data alone prefer {P["K"]["period"]:.0f} days ({P["K"]["low"]:.0f}-{P["K"]["high"]:.0f}), Spitzer data alone {P["Spitzer"]["period"]:.0f} days ({P["Spitzer"]["low"]:.0f}-{P["Spitzer"]["high"]:.0f}); the ranges do not overlap. In August 2017 Hubble found the star about {off:.0f} mag fainter than the joint fit predicts, so the cycle is not strictly regular.
- **K is converted.** The zero point of ordinary red stars would give {C["k_2026_zero_point_only"]:.2f}; allowing for the star's own steep spectrum gives {k6[0]:.2f}-{k6[-1]:.2f}.
- **It was picked for its change,** as one of the two largest fades that were not moving stars among {tot:,} stars. The tests of this star were chosen after we had seen it.
- **Our fixed cuts called it "vanished"** (2.5 mag or more at 1.5 micron). It is not: it is seen in all eight Webb filters. One of our four checks before the search also failed as written: 1 of 875 stars seen in both fields differed by more than 0.6 mag. We kept the search and say so here.

## The search
We compared {tot:,} bright Hubble stars with Webb images of December 2026; {first:,} had not been tested before. {v0} seemed to vanish: {mv} are foreground stars that had moved, {sat} are very bright stars, still there but with saturated images, and two are red stars that are still visible. The second of these, at {float(r2.group(1)):.5f} +{float(r2.group(2)):.5f}, fell by {d5:.1f} mag after 2017 but has recovered {sum(rec) / 3:.1f} mag since 2022.

## What would settle it
One K image. If the old cycle still runs, the star should brighten again between {min(nx)} and {max(nx)}. If it stays near K {sum(k6) / 3:.0f}, this is no ordinary minimum.

## Prior work
Known as variable from UKIRT (Javadi et al. 2011, 2015) and in r and i (Hartman et al. 2006); also in Maravelias et al. 2026 as a probable red supergiant. We found no report of this fading. SIMBAD has no entry within 4 arcsec. Not checked: the newest UKIRT table (Alizadeh et al., arXiv 2610.37591, not yet public), the light curve of Hartman et al. (download failed), ADS, TNS and ATel. Related Skydex pages on other stars: hst-f814w-faders-infrared-219, m33-rsg-optical-infrared-fade, rsg-m33-lmc-great-dimmings-2026, m31-m33-three-massive-star-episodic-events.

## Reproduce
attachments/details.md lists every test, failure and amendment. The search cuts were committed before the search (commit {pr}). `python verify.py attachments entry.md` checks the numbers.
{hist}"""
Path(sys.argv[4]).write_text(page, encoding="utf8", newline="\n")
pd = "\n".join(f"| {k} | {v['points']} | {v['period']:.0f} | {v['low']:.0f}-{v['high']:.0f} | {v['chi2']} for {v['dof']} |" for k, v in P.items() if isinstance(v, dict) and "chi2" in v); fx = "\n".join(f"| {r['epoch']} | {r['source']} | {r['band']} | {r['micron']} | {r['flux_uJy']} |" for r in rd("fluxes.csv"))
det = f"""# Details: fading of 2MASS J01335316+3038389 (row 10632 of our Hubble table)

## 1. The search
Pre-registered (docs/prereg.md in the code history, commit {pr}): stars of the PHATTER catalogue with F160W < 18.0 or F814W < 19.5, compared with program 9622 mosaics (observations 007 and 009, December 2026) in F150W, F212N and F090W.
Classes: vanished (2.5 mag in F150W and 2.0 in F212N), strong fade, strong brightening, supergiant change. {tot} stars testable, {first} for the first time (two earlier runs of ours used observation 007).
- Vanished: {v0}, of which {mv} foreground stars that moved, {sat} very bright stars that are present but saturated, and rows 10632 and 5370, both visible. Strong fade: {fa}, all probable AGB variables. Strong brightening: none among the Hubble stars.
- Stars selected in the Webb images: no new star. 18 sources without a catalogue star are bright in the Hubble images themselves. Five probable AGB variables are brighter by 1.5-2.0 mag.
- Planted changes: 98.85% of erased stars were called vanished, 96.19% of 2 mag fades and 99.78% of 2 mag brightenings were found; no unchanged star was put in a class (4516 planted). Details: docs/control_final.txt.
- Known Miras change more than like stars (rank test p = 1.3e-53). All nine known moving stars were recognised.
- **Check that failed:** stars seen in both fields should never differ by more than 0.6 mag. After one fix, 1 of 875 still did in F150W; none did in F212N (819) or in both bands (782). By our own plan the classes should have been dropped. The owner of the run kept vanished, fade and brightening after seeing the results (amendment A6).
- The class "supergiant change" also missed its mark and is exploratory. Only the known luminous blue variable Var C is in it.

## 2. The star in the Webb images
webb_pairs.csv has every comparison star. Same apertures at both dates; the star's change is relative to the median of stars with at least 0.3 of its earlier flux (or, if fewer than 8, the brightest 40%). In F090W of December 2026 it was measured at its known place, because the star finder missed it.
Since Hubble, in the mosaic: {d150:.2f} mag (F150W), {d212:.2f} (F212N), {d090:.2f} (F090W), each against the brightness predicted from Hubble colours. single_exposures.csv: {len(X)} F150W exposures, {min(X):.2f} to {max(X):.2f} mag.

## 3. K magnitude
- UKIRT 2003-07: 12 measurements on 11 nights (Javadi et al. 2011). UKIRT Hemisphere Survey: K {P["k_nov2018_seen"]:.2f} on 2018-11-16. Its missing J (2014) and H (2022) detections carry no weight: that catalogue lists fewer than half of the bright stars here.
- December 2026: F212N with the zero point of ordinary red stars gives {C["k_2026_zero_point_only"]:.2f}. Correcting for the star's own spectrum gives {C["k_2026_field_stars"][0]:.2f}-{C["k_2026_field_stars"][1]:.2f}; a direct calculation from its Webb fluxes gives {C["k_2026_own_spectrum"]:.2f}.
- August 2022: the direct calculation gives {C["k_2022_own_spectrum"]:.2f}. Fluxes use approximate aperture corrections (5-10%).
- 36 field stars as red as this one would give a still brighter K (zero point different by 0.5 mag, scatter 0.5 mag). We do not use them: stars that faded behind dust after the UKIRT data are red for the same reason.

## 4. Pulsation (exploratory, after the search)
One cosine, common period and phase, own mean and swing per band.

| Data | Points | Period (d) | Allowed (d) | chi2 |
|---|---|---|---|---|
{pd}

The K range measured in 2003-07 is {P["k_range_observed"]:.2f} mag. For periods from 700 to 1100 days no fit goes below K {P["faintest_k_any_fit_700_1100"]:.2f}. The joint fit predicts K {P["k_nov2018_predicted"]:.2f} for November 2018 (seen: {P["k_nov2018_seen"]:.2f}).
Joint-fit phases (0 = brightest): {", ".join(f"{a} {b:.2f}" for a, b in P["phase_all"].items())}. In August 2017 Hubble measured F160W {f16:.2f}, where the fit expects H of {he[0]:.1f}-{he[1]:.1f} (similar, not identical filters). A regular cycle does not explain that.
The two Webb dates in F150W are 1069 days apart. With only two UKIRT H points (15.10 and 16.18) the normal swing at 1.5 micron is badly known, so part of the 2.15 mag may be pulsation. The comparison with the whole K range does not have this problem.

## 5. Light output
fluxes.csv, straight lines between bands, 0.86 Mpc, in solar luminosities. The 2022-24 set mixes two dates.
- 1.5-4.4 micron: {L["L_1.5_4.4_2003-07"]} (2003-07, median), {L["L_1.5_4.4_2022-24"]} (2022-24), {L["L_1.5_4.4_Dec 2026"]} (December 2026).
- 1.5-7.6 micron: {L["L_1.5_7.6_2022-24"]} (2022-24), {L["L_1.5_7.6_Dec 2026"]} (December 2026). 0.9-20.8 micron, December 2026: {L["L_0.9_20.8_Dec 2026"]}.
- Spitzer at 8 and 24 micron is not used: at its resolution the star cannot be separated from the glow around it. At 3.6 micron neighbours add about 3%.

| Epoch | Source | Band | Micron | Flux (uJy) |
|---|---|---|---|---|
{fx}

## 6. Image judge
A fresh agent judged 14 shuffled pairs of pictures (dates in random order) under a rule written first: this star, 8 constant neighbours, 5 planted changes. Round 1 failed its control: our planted 2.15 mag fades looked like damaged pixels. In round 2 all 3 were called fainter, all 8 constant stars the same, and this star fainter, point-like, neighbours alike. Files: judge_r1_*, judge_r2_*, judge_scores.txt.

## 7. Amendments to the plan
A1-A3 before the search results were seen: saturation, badly aligned places, gates as met. After: A4 (A3 was too favourable; "vanished" not to be used for red stars that are still visible), A5 (Webb-selected half; tests of this star), A6 (the owner's decision), A7 (tests for this page, all chosen after seeing the star).

## 8. Prior claims, checked 24-25 December 2026
- Published: Javadi et al. 2011 (variable, 12 K dates), 2015 (variable); Hartman et al. 2006 (variable in r and i); Massey et al. 2021 (red supergiant from colours, log L 5.03); Maravelias et al. 2026 (red supergiant, machine learning, probability 0.785).
- Nothing on this fading in Skydex (merged pages and open pull requests), arXiv, Zenodo, GitHub, a web search, VSX and the M33 variability tables we could read. SIMBAD (control object returned): no entry within 4 arcsec.
- Not checked: the table of Alizadeh et al. 2026 (arXiv 2610.37591; their text does not name this star), the light curve of Hartman et al., ADS, TNS, ATel.
"""
Path(sys.argv[5]).write_text(det, encoding="utf8", newline="\n"); print(len(page.split("---\n", 2)[2].split()), "words in the body;", len(claim.split()), "in the claim")
