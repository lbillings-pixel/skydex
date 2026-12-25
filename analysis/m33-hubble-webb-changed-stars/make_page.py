"""Write the page and its details file from the result files. usage: make_page.py <star10632/results> <history url or -> <prereg commit,commit of the cuts used> <entry.md> <details.md>   (reads docs/ next to this script)"""
import csv, json, math, re, sys
from pathlib import Path
R = Path(sys.argv[1]); J = lambda n: json.load(open(R / n, encoding="utf8")); rd = lambda n: list(csv.DictReader(open(R / n, encoding="utf8"))); med = lambda v: (sorted(v)[(len(v) - 1) // 2] + sorted(v)[len(v) // 2]) / 2
C, P, L = J("kconv.json"), J("period.json"), J("light.json"); S = (R / "search.txt").read_text(); g = lambda p: [int(x) for x in re.search(p, S).groups()]
tot, first = g(r"testable stars in all (\d+)")[0], g(r"first time .*?\) (\d+)")[0]; v0, mv, left = g(r"class V before the moved test (\d+) \| moved (\d+) \| left (\d+)"); sat = len(re.findall(r"^\s*\d+ .* V  not testable .*sat150 *$", S, re.M)); fa = g(r"class F (\d+)")[0]
row = lambda n: re.search(rf"^\s*{n} (\S+) (\S+) .*?V  not testable\s+(.*)$", S, re.M); h = re.findall(r"-?\d+\.\d\d", row(10632).group(3)); d150, d212, d090 = map(float, h[4:7]); r2 = row(5370); f16 = float(h[0]); d5 = float(re.findall(r"-?\d+\.\d\d", r2.group(3))[4])
def off_near(b): return "; ".join(f"within {d} arcsec {q['offset']:.2f} mag ({q['sources']} sources, scatter {q['scatter']:.2f}), leaves {q['leaves']:.2f}" for d, q in SPL[b]["near"].items())
def off_like(b): q = SPL[b]["like_the_star"]; return f"{q['offset']:.2f} mag from {q['sources']} sources, leaving {q['leaves']:.2f}"
W = rd("webb_pairs.csv"); T = {}
for r in W: T.setdefault((r["filter_old"], r["mjd_old"], r["filter_new"], r["tile"]), []).append(r)
def change(v):
    m = lambda r: 2.5 * math.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"])); n = [m(r) for r in v if r["role"] == "neighbour" and float(r["flux_new_uJy"]) > 0]; c = med(n); return m(next(r for r in v if r["role"] == "star")) - c, len(n), max(abs(x - c) for x in n), 1.4826 * med([abs(x - c) for x in n])
def apart(r): s = next(q for q in W if q["role"] == "star" and (q["filter_old"], q["mjd_old"], q["filter_new"]) == (r["filter_old"], r["mjd_old"], r["filter_new"])); return math.hypot(float(r["east_arcsec"]) - float(s["east_arcsec"]), float(r["north_arcsec"]) - float(s["north_arcsec"]))  # from the star itself
K = {k: change(v) for k, v in T.items()}; same = next(v for k, v in K.items() if k[0] == "F150W"); day = {"59809.8": "Aug 2022", "60326.1": "Jan 2024"}; um = {"F090W": "0.9", "F150W": "1.5", "F200W": "2.0", "F335M": "3.4", "F444W": "4.4", "F770W": "7.7", "F212N": "2.1", "F360M": "3.6", "F430M": "4.3"}
tab = "\n".join(f"| {day[k[1]]} | {k[0]} ({um[k[0]]}) | {k[2]} ({um[k[2]]}) | {v[0]:.2f} | {v[1]} | {v[3]:.2f} |" for k, v in sorted(K.items(), key=lambda q: (float(um[q[0][0]]), q[0][1])))
rec = [float(x) for x in re.findall(r"F(?:200W|335M|444W) MJD.*?relative to neighbours -([\d.]+) mag", (R / "second_star.txt").read_text())]; assert len(rec) == 3; he = P["h_aug2017_expected"]; off = f16 - sum(he) / 2; lo, hi = C["fainter_2026"]; k6 = sorted([C["k_2026_own_spectrum"], *C["k_2026_field_stars"]]); n = C["earlier_k_measurements"]; X = [float(r["star_change_since_hubble"]) for r in rd("single_exposures.csv") if r["filter"] == "f150w"]; nb = [r for r in W if r["filter_old"] == "F150W" and r["role"] == "neighbour"]; near = min(apart(r) for r in nb)
f35 = {r["source"]: float(r["flux_uJy"]) for r in rd("fluxes.csv") if r["band"] == "F335M"}; st = abs(2.5 * math.log10(f35["Webb MJD 59810"] / f35["Webb MJD 60326"])); st2 = abs(K["F335M", "60326.1", "F360M", "o009"][0] - K["F335M", "59809.8", "F360M", "o009"][0]); assert max(st, st2) < .1; LF = L["L_1.5_7.6_2022-24"] / L["L_1.5_7.6_Dec 2026"]; assert 2.7 < LF < 3; LOW = L["dec2026_neighbours_read_fainter_mag"]; nx = [x[:4] for v in P["next_maximum_if_cycle_goes_on"].values() for x in v]
KR, LR, UO, UT, Q15, SPL = J("kred.json"), J("lowres.json"), J("uhs_offset.json"), J("untested.json"), J("level15.json"), J("spitzer_level.json"); s36, TM = SPL["3.6"], Q15["tmass"]; n36, n45 = (SPL[b]["near"]["60"] for b in ("3.6", "4.5")); s45 = SPL["4.5"]; fw = [v[0] for k, v in K.items() if k[0] in ("F335M", "F444W")]; code = "findings/code/m33-hubble-webb-changed-stars"; rA = KR["A"]; lo = rA["fainter"]; NI = rd("nearinfrared.csv"); mag = lambda b, s="UKIRT/UIST": [float(r["mag"]) for r in NI if r["band"] == b and r["source"] == s]; jj = mag("J")
fN = {r["band"]: float(r["flux_uJy"]) for r in rd("fluxes.csv") if r["epoch"] == "Dec 2026"}; fO = {r["band"]: float(r["flux_uJy"]) for r in rd("fluxes.csv") if r["epoch"] == "2022-24"}
lost = L["L_1.5_7.6_2022-24"] - L["L_1.5_7.6_Dec 2026"]; far = L["L_7.6_20.8_Dec 2026"]; r100 = lambda v: f"{round(v, -2):,}"
F2 = [r for r in W if r["filter_new"] == "F212N"]; me2 = float(next(r for r in F2 if r["role"] == "star")["flux_new_uJy"]); cl = sorted((apart(r), float(r["flux_new_uJy"]) / me2) for r in F2 if r["role"] == "neighbour"); cl = [q for q in cl if q[0] < 1.7]; rt = [q[1] for q in cl]; assert len(cl) == 3
D_ = Path(__file__).resolve().parent / "docs"; ct = (D_ / "control_final.txt").read_text(); s1 = [100 * float(re.search(rf"^{re.escape(a)} .*?G \(535\) .*?'S': ([\d.]+)", ct, re.M).group(1)) for a in ("+1.0", "-1.0")]; un = [g(rf"{o} sample H with data (\d+) \| testable for V, F, B: (\d+)") for o in ("o009", "o007")]; kk = P["k_full_swing_K_alone"]
hist = "" if sys.argv[2] == "-" else f"\nCode and history: {sys.argv[2]}\n"; pr, used = sys.argv[3].split(",")
claim = (f"The luminous red variable star 2MASS J01335316+3038389 in the galaxy M33 has faded far below its earlier range. In Webb images of December 2026 its K magnitude, converted from Webb filters, is {lo:.1f}-{hi:.1f} mag fainter than the faintest of {n} dated K measurements available to us from 2003 to 2018. "
         f"At 1.5 micron it lost {same[0]:.2f} mag between January 2024 and December 2026, in the same Webb filter and against {same[1]} neighbouring stars. A drop of that size may be normal for this star; what is unusual is the level it reached. It is still visible at its old place, so it has not vanished. "
         "The star was already known to vary, and our fits give periods of roughly 760-960 days. The cause is open: new dust, an unusually deep minimum or a real loss of light.")
assert "'" not in claim
page = f"""---
id: m33-hubble-webb-changed-stars
name: 'Deep fading of the variable star 2MASS J01335316+3038389 in M33'
short_description: 'A known red variable in M33 is now {lo:.1f}-{hi:.1f} magnitudes fainter in K than in any of {n} dated measurements of 2003-2018'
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
  figure_caption: 'Top: the star in 2017, 2024 and 2026 (2.4 arcsec wide, north up; the two Webb images share one brightness scale). Bottom: K magnitudes; the Webb values are converted from other filters'
coords:
  ra_deg: {float(row(10632).group(1)):.5f}
  dec_deg: {float(row(10632).group(2)):.5f}
identifiers:
- '2MASS J01335316+3038389'
- '[HBS2006] 232731'
summary_rows:
- label: K magnitude
  value: '{min(float(r["mag"]) for r in rd("nearinfrared.csv") if r["band"] == "K"):.1f}-{C["faintest_earlier_k"]:.1f} in 2003-2018, about {C["k_2022_own_spectrum"]:.1f} in August 2022, {rA["k_2026"]:.1f}-{k6[-1]:.1f} in December 2026'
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
  observed_by: 'JWST programs 2128, 3436 and 9622; HST program 14610 (PHATTER); UKIRT (Javadi et al. 2011; UHS DR3); Spitzer; 2MASS'
data:
  survey: JWST, HST, UKIRT, Spitzer and 2MASS archives
  release: 'MAST public products and VizieR tables as of 2026-12-24'
known_check:
  date: '2026-12-25'
  sources: [Skydex and its open PRs, SIMBAD, VizieR tables, arXiv, Zenodo, GitHub, VSX]
  result: 'Known as a variable; no report of this fading found'
reproduce:
  command: python3 {code}/verify.py {code} findings/m33-hubble-webb-changed-stars.md
  files:
  - path: {code}/verify.py
    label: Recompute the numbers on this page from the tables (Python 3, no packages)
  - path: {code}/details.md
    label: Every test, failure and amendment
  - path: {code}/prereg.md
    label: Plan written before the search, with all later changes
---

## Measured
| First date | Filter then (micron) | Filter in Dec 2026 (micron) | Fading (mag) | Comparison stars | Their scatter (mag) |
|---|---|---|---|---|---|
{tab}

Fading is relative to the median of neighbouring stars in the same images. Where the two filters differ, the numbers are only approximate for so red a star. At 0.9 micron the star is now barely above the noise, so {next(v[0] for k, v in K.items() if k[0] == "F090W"):.2f} is rather a lower limit.

- **Not an image fault:** {len(X)} single 1.5 micron exposures of December 2026, each aligned on its own, give {min(X):.1f}-{max(X):.1f} mag of fading since Hubble. No star with more than 0.3 of its January 2024 brightness lies within {math.floor(near * 10) / 10:.1f} arcsec. An AI agent that did not know which star was which judged it fainter, point-like and with unchanged neighbours (second round; the first failed its control and was thrown out).
- **Not only in K:** with Webb alone, the star faded by {min(fw):.1f}-{max(fw):.1f} mag at 3.4-4.4 micron since 2022-24 (table). It is also {s36["fainter_raw"]:.1f} mag fainter at 3.6 micron than in the faintest of {s36["visits"]} Spitzer visits of 2004-2011, and {s45["fainter_raw"]:.1f} mag at 4.5 micron ({s45["visits"]} visits). But most sources look fainter with Webb than with Spitzer: within 1 arcmin of this star by {n36["offset"]:.1f} mag at 3.6 micron and {n45["offset"]:.1f} mag at 4.5 micron (medians), and {s36["at_least_as_much_within_60"]} of {n36["sources"]} and {s45["at_least_as_much_within_60"]} of {n45["sources"]} by at least as much as this star. So the Spitzer comparison alone does not prove that the star is below its earlier range at these wavelengths. details.md gives the offsets.
- **When:** it was normal in December 1997 (2MASS, K {TM["K"]:.1f}) and November 2018 (K {P["k_nov2018_seen"]:.1f}). In August 2022 it was already roughly {C["fainter_2022"]:.1f} mag below its earlier range. From then to January 2024 it changed by less than 0.1 mag at 3.4 micron, so most of the later fading came after that.

## Inferred
- **Light lost:** between 1.5 and 7.6 micron it now gives nearly 3 times less light than in 2022-24, a loss of about {r100(lost)} solar luminosities. All its light at 7.6-20.8 micron is now about {r100(far)}. So dust seen there replaces at most about half of the loss, even if none of that light was there before. Dust that shines beyond 21 micron, dust spread unevenly around the star, or pulsation could hide the rest.
- **Type of star:** published as a red supergiant from its colours, with log L 5.03 (Massey et al. 2021), which is above the usual limit for AGB stars. But its large K swing ({P["k_full_swing_all"]:.1f} mag in the joint fit, {kk[0]:.1f}-{kk[1]:.1f} from the K data alone) and long period look more like a massive, dusty AGB star. There is no spectrum.

## Caveats
- **A large drop at 1.5 micron may be normal.** Its {['', '', 'two', 'three'][len(jj)]} J magnitudes of 2003-2006 span {max(jj) - min(jj):.1f} mag. From J and K of October 2003, its faintest earlier date, we estimate roughly {round(Q15["range_uJy"][0], -1)}-{round(Q15["range_uJy"][1], -1)} uJy at 1.5 micron (a straight line between them was up to {max(Q15["line_too_faint_at_H_mag"].values()):.1f} mag too faint where H was also measured). In January 2024 it had {fO["F150W"]:.0f}; December 2026 is {Q15["dec2026_below_mag"][0]:.1f}-{Q15["dec2026_below_mag"][1]:.1f} mag below the 2003 level.
- **The period is uncertain.** UKIRT data alone prefer {P["K"]["period"]:.0f} days ({P["K"]["low"]:.0f}-{P["K"]["high"]:.0f}), Spitzer data alone {P["Spitzer"]["period"]:.0f} days ({P["Spitzer"]["low"]:.0f}-{P["Spitzer"]["high"]:.0f}); the ranges do not overlap. In August 2017 Hubble found the star about {off:.0f} mag fainter than the joint fit predicts, so the cycle is not strictly regular. The K data alone allow any phase in December 2026.
- **K is converted, and two ways disagree.** The star's own Webb fluxes give {k6[0]:.2f}-{k6[-1]:.2f}. The {rA["stars"]} comparison stars as red as this one give {rA["k_2026"]:.2f}, but differ among themselves by {rA["scatter"]:.1f} mag (1 sigma). We could not explain the gap, so we quote the range of both.
- **It was picked for its change,** as one of the two largest fades that were not moving stars among {tot:,} stars. The tests of this star were chosen after we had seen it.
- **Our plan spoke against a page like this.** It labels a star that is fainter than 15.7 in F160W and redder than 0.7 in F110W-F160W a "probable AGB variable", which is "only counted" and "never a headline". The rule was written for two milder classes of change. This star meets both limits ({f16:.2f} and {float(h[1]) - f16:.2f}) but fell in the class "vanished". An amendment written after the results were seen (A4) says that such stars in that class "are treated the same way", but spells out only what to call them. The page was made anyway. The owner of this run chose the page after seeing the results; the rule was not mentioned to them then. It was raised in the last check before publication, and the owner kept the page.
- **Two of our four checks before the search failed as written.** 1 of 875 stars seen in both fields differed by more than 0.6 mag (allowed: none). Planted 1 mag changes of supergiants were found in {s1[0]:.1f}% and {s1[1]:.1f}% of cases (required: 70%). Our plan then required dropping the star classes concerned. The owner of this run kept those for vanished, strongly faded and brightened stars after seeing the results. The cuts were also changed after early runs of these checks, before the search.

## The search
We compared {tot:,} bright Hubble stars with Webb images of December 2026; {first:,} had not been tested before. {v0} met our fixed cuts for "vanished" (2.5 mag or more at 1.5 micron). Of these, {mv} are foreground stars that had moved, {sat} are very bright stars, still there but with saturated images, and two are red stars that are still visible: the star of this page, seen in all eight Webb filters though only weakly at 0.9 micron, and one described in details.md. Another {UT["untested"]:,} stars with data could not be tested, for example where exposures are badly aligned.

## What would settle it
One K image with a resolution of about 0.3 arcsec. Three stars at {cl[0][0]:.1f}-{cl[-1][0]:.1f} arcsec are now each {min(rt):.1f}-{max(rt):.1f} times brighter than this one at 2.1 micron, so an ordinary image from the ground would blend them and suggest a recovery. If the old cycle still runs, the star should brighten again within one cycle, by {max(nx)}; its phase is not known well enough to say more. If it stays near its present level, this is no ordinary minimum.

## Prior work
Known as variable from UKIRT (Javadi et al. 2011, 2015) and in r and i (Hartman et al. 2006); also in Maravelias et al. 2026 as a probable red supergiant. We found no report of this fading. SIMBAD has no entry within 4 arcsec. Gaia DR4 has a variable star {LR["gaia_neighbour_offset"]:.1f} arcsec away but not this one. NEOWISE and ZTF do not separate it from its neighbours. Not checked: the newest UKIRT table (Alizadeh et al., arXiv 2610.37591, not yet public), the light curve of Hartman et al. (download failed), ADS, TNS and ATel. Related Skydex pages on other stars: hst-f814w-faders-infrared-219, m33-rsg-optical-infrared-fade, rsg-m33-lmc-great-dimmings-2026, m31-m33-three-massive-star-episodic-events.

## Reproduce
{code}/details.md lists every test, failure and amendment. The plan was committed before the search (commit {pr}), as were the cuts finally used (commit {used}).
{hist}"""
Path(sys.argv[4]).write_text(page, encoding="utf8", newline="\n")
pd = "\n".join(f"| {k} | {v['points']} | {v['period']:.0f} | {v['low']:.0f}-{v['high']:.0f} | {v['chi2']} for {v['dof']} |" for k, v in P.items() if isinstance(v, dict) and "chi2" in v); fx = "\n".join(f"| {r['epoch']} | {r['source']} | {r['band']} | {r['micron']} | {r['flux_uJy']} |" for r in rd("fluxes.csv"))
det = f"""# Details: fading of 2MASS J01335316+3038389 (row 10632 of our Hubble table)
{hist}
## 1. The search
Pre-registered (docs/prereg.md in the code history, commit {pr}; changed by A1-A3 after runs of the checks, commit {used}, before the search): stars of the PHATTER catalogue with F160W < 18.0 or F814W < 19.5, compared with program 9622 mosaics (observations 007 and 009, December 2026) in F150W, F212N and F090W.
Classes: vanished (2.5 mag in F150W and 2.0 in F212N), strong fade, strong brightening, supergiant change. {tot} stars testable, {first} for the first time (two earlier runs of ours used observation 007). Not testable: {un[0][0] - un[0][1]} of {un[0][0]} entries with data in observation 009 and {un[1][0] - un[1][1]} of {un[1][0]} in 007; {UT["of_these_tested_in_the_other_field"]} of these stars were tested in the other field, so {UT["untested"]} of {UT["with_data"]} stars were not tested at all (untested.json).
- Vanished: {v0}, of which {mv} foreground stars that moved, {sat} very bright stars that are present but saturated, and rows 10632 and 5370, both visible. Row 5370, at {float(r2.group(1)):.5f} +{float(r2.group(2)):.5f}, fell by {d5:.1f} mag after 2017 but has recovered {sum(rec) / 3:.1f} mag since 2022 (second_star.txt). Strong fade: {fa}, all probable AGB variables. Strong brightening: none among the Hubble stars.
- Stars selected in the Webb images: no new star. 18 sources without a catalogue star are bright in the Hubble images themselves. Five probable AGB variables are brighter by 1.5-2.0 mag.
- Planted changes: 98.85% of erased stars were called vanished, 96.19% of 2 mag fades and 99.78% of 2 mag brightenings were found; no unchanged star was put in a class (4516 planted). Details: docs/control_final.txt.
- Known Miras change more than like stars (rank test p = 1.3e-53). All nine known moving stars were recognised by the motion test; four of them lie in places that later counted as not testable (A3).
- **Check that failed:** stars seen in both fields should never differ by more than 0.6 mag. After one fix, 1 of 875 still did in F150W; none did in F212N (819) or in both bands (782). By our own plan the classes should have been dropped. The owner of the run kept vanished, fade and brightening after seeing the results (amendment A6).
- **Second check that failed:** planted 1 mag changes of supergiants were found in {s1[0]:.1f}% (fading) and {s1[1]:.1f}% (brightening) of 535 cases, against 70% required. The class "supergiant change" is therefore exploratory. Only the known luminous blue variable Var C is in it.

## 2. The star in the Webb images
webb_pairs.csv has every comparison star. Same apertures at both dates; the star's change is relative to the median of stars with at least 0.3 of its earlier flux (or, if fewer than 8, the brightest 40%). In F090W of December 2026 it was measured at its known place, because the star finder missed it; it is about 4 times the noise there, and random spots nearby are sometimes as bright.
The images are not on one flux scale: in December 2026 the neighbours read {LOW["F150W"]:.2f} mag (F150W) and {LOW["F090W"]:.2f} mag (F090W) fainter than in the earlier images in the same filters, and {-LOW["F770W"]:.2f} mag brighter in F770W. All changes given here and on the page are free of this. The flux table in section 5 and the picture on the page show the images as measured, so the star looks {LOW["F150W"]:.2f} mag too faint in the last picture.
Since Hubble, in the mosaic: {d150:.2f} mag (F150W), {d212:.2f} (F212N), {d090:.2f} (F090W), each against the brightness predicted from Hubble colours. single_exposures.csv: {len(X)} F150W exposures, {min(X):.2f} to {max(X):.2f} mag.

## 3. K magnitude
- UKIRT 2003-07: 12 measurements on 11 nights (Javadi et al. 2011). UKIRT Hemisphere Survey: K {P["k_nov2018_seen"]:.2f} on 2018-11-16. For {UO["stars"]} stars of K 14-16 near it this survey reads {-UO["offset"]:.2f} mag brighter than the older UKIRT data, so on the older scale the star was at {UO["k_on_older_scale"]:.2f}. Its missing J (2014) and H (2022) detections carry no weight: that catalogue lists fewer than half of the bright stars here.
- December 2026: F212N with the zero point of ordinary red stars gives {C["k_2026_zero_point_only"]:.2f}. Correcting for the star's own colours gives {C["k_2026_field_stars"][0]:.2f}-{C["k_2026_field_stars"][1]:.2f}; a direct calculation from its Webb fluxes gives {C["k_2026_own_spectrum"]:.2f}. On the earlier flux scale of F150W it is {C["k_2026_own_f150w_scaled"]:.2f} too. F212N has no earlier image in the same filter; its neighbours read {C["f212n_below_f200w_neighbours"]:.2f} mag fainter than in F200W of 2022. If none of that were due to the different filters, the direct value would be {C["k_2026_own_f150w_f212n_scaled"]:.2f}, inside the range on the page.
- August 2022: the direct calculation gives {C["k_2022_own_spectrum"]:.2f}. Fluxes use approximate aperture corrections (5-10%).
- Field stars as red as this one (red_stars.csv, F150W-F212N of 1.0-1.5): {rA["stars"]} with K 14.5-17.2 give {rA["k_2026"]:.2f} (zero point {rA["zero_point"]:.2f}, scatter {rA["scatter"]:.2f}); all {KR["B"]["stars"]} with any K give {KR["B"]["k_2026"]:.2f}. We tested one explanation, that they varied between the two dates: the {KR["least variable"]["stars"]} least variable give {KR["least variable"]["k_2026"]:.2f}, but only {KR["least variable in A"]["stars"]} of those have K 14.5-17.2, and these give {KR["least variable in A"]["k_2026"]:.2f}. So the gap to the star's own fluxes is unexplained.
- Not among the {n}: 2MASS, K {TM["K"]:.2f} on {TM["date"]} (also the Ks of Massey et al. 2021), and a mean K of 14.91 from 11 epochs of 2005-07 without single dates (Javadi et al. 2015). Both are bright.
- Without K: the faintest of {s36["visits"]} Spitzer visits at 3.6 micron had {s36["faintest_uJy"]} uJy, against {s36["dec2026_uJy"]} in F360M now: {s36["fainter_raw"]:.2f} mag. {s36["field_stars"]} bright sources in the same field (spitzer_field.csv) differ between the telescopes by {s36["field_offset"]:.2f} mag (scatter {s36["field_scatter"]:.2f}); taking that out leaves {s36["fainter_after_offset"]:.2f} mag. At 4.5 micron ({SPL["4.5"]["visits"]} visits) the same steps give {SPL["4.5"]["fainter_raw"]:.2f} and {SPL["4.5"]["fainter_after_offset"]:.2f} mag.
- The offset is larger near this star, so those lower values are not a floor (A11). Sources around it, the star itself left out, at 3.6 micron: {off_near("3.6")}. At 4.5 micron: {off_near("4.5")}.
- Single sources scatter (A13): within 60 arcsec, {s36["at_least_as_much_within_60"]} of {n36["sources"]} at 3.6 micron and {s45["at_least_as_much_within_60"]} of {n45["sources"]} at 4.5 micron look fainter with Webb by at least as much as this star (cuts {s36["fainter_raw"]:.2f} and {s45["fainter_raw"]:.2f} mag); the scatter there is {n36["scatter"]:.2f} and {n45["scatter"]:.2f} mag.
- The median offset depends on distance: for all sources within 300 arcsec of the star it is {s36["within_300"]["offset"]:.2f} mag at 3.6 micron and {s45["within_300"]["offset"]:.2f} mag at 4.5 micron.
- Which end is right is open. In Webb images blurred to Spitzer's resolution the neighbours give {100 * s36["neighbours_share"]:.1f}% (3.6 micron) and {100 * SPL["4.5"]["neighbours_share"]:.1f}% (4.5 micron) of the star's Spitzer flux, which speaks for the higher values. But sources within 120 arcsec with 0.5-2 times its Spitzer flux and at most 1.5 times its neighbours' light show the offset as well: {off_like("3.6")} at 3.6 micron, {off_like("4.5")} at 4.5 micron (one choice of limits, made after seeing the star).

## 4. Pulsation (exploratory, after the search)
One cosine, common period and phase, own mean and swing per band.

| Data | Points | Period (d) | Allowed (d) | chi2 |
|---|---|---|---|---|
{pd}

The page's Spitzer fit uses visits with at least two exposures. That left out {P["single_exposure_visits"]["number"]} visits with one exposure, all at 4.5 micron (spitzer_single.csv). Five of them change nothing; the sixth, {P["single_exposure_visits"]["outlier"]["mag"]:.2f} mag on MJD {P["single_exposure_visits"]["outlier"]["mjd"]:.0f}, disagrees with 3.6 micron on the same day and with the visits around it, and would widen the allowed range.
The K data alone allow a full swing of {kk[0]:.2f}-{kk[1]:.2f} mag. The K range measured in 2003-07 is {P["k_range_observed"]:.2f} mag. For periods from 700 to 1100 days no fit goes below K {P["faintest_k_any_fit_700_1100"]:.2f}. The joint fit predicts K {P["k_nov2018_predicted"]:.2f} for November 2018 (seen: {P["k_nov2018_seen"]:.2f}).
Joint-fit phases (0 = brightest): {", ".join(f"{a} {b:.2f}" for a, b in P["phase_all"].items())}. In August 2017 Hubble measured F160W {f16:.2f}, where the fit expects H of {he[0]:.1f}-{he[1]:.1f} (similar, not identical filters). A regular cycle does not explain that.
These phases are for the best period only. Over the allowed periods, the K data alone allow every phase in December 2026 (largest gap {P["largest_phase_gap_dec2026"]["K"]:.2f}); Spitzer alone and the joint fit allow about a third and a half of the cycle, around the minimum.
The two Webb dates in F150W are 1069 days apart. With only two UKIRT H points (15.10 and 16.18) the normal swing at 1.5 micron is badly known. The three J points span {max(jj) - min(jj):.2f} mag, as much as the drop itself, so the drop alone proves nothing unusual. The level does: {Q15["dec2026_below_mag"][0]:.1f}-{Q15["dec2026_below_mag"][1]:.1f} mag below our estimate for October 2003 (the flux of January 2024 and the fade since then; level15.json: straight line {Q15["straight_line_uJy"][0]}-{Q15["straight_line_uJy"][1]} uJy; that line is {min(Q15["line_too_faint_at_H_mag"].values()):.2f}-{max(Q15["line_too_faint_at_H_mag"].values()):.2f} mag too faint at H on the three dates with J, H and K), and below the whole K range.

## 5. Light output
fluxes.csv, straight lines between bands, 0.86 Mpc, in solar luminosities. The 2022-24 set mixes two dates. For the light, December 2026 fluxes in the filters used at both dates were put on the scale of the earlier images (section 2); as measured, the loss would differ by less than 1%.
- 1.5-4.4 micron: {L["L_1.5_4.4_2003-07"]} (2003-07, median), {L["L_1.5_4.4_2022-24"]} (2022-24), {L["L_1.5_4.4_Dec 2026"]} (December 2026).
- 1.5-7.6 micron: {L["L_1.5_7.6_2022-24"]} (2022-24), {L["L_1.5_7.6_Dec 2026"]} (December 2026). 0.9-20.8 micron, December 2026: {L["L_0.9_20.8_Dec 2026"]}.
- 7.6-20.8 micron, December 2026: {far}, against {lost} lost at 1.5-7.6 micron since 2022-24. There are no usable earlier data at 10-21 micron.
- Spitzer at 8 and 24 micron is not used: at its resolution the star cannot be separated from the glow around it. At 3.6 micron neighbours add about 3%.

| Epoch | Source | Band | Micron | Flux (uJy) |
|---|---|---|---|---|
{fx}

## 6. Image judge
A fresh agent judged 14 shuffled pairs of pictures (dates in random order) under a rule written first: this star, 8 constant neighbours, 5 planted changes. Round 1 failed its control: our planted 2.15 mag fades looked like damaged pixels. In round 2 all 3 were called fainter, all 8 constant stars the same, and this star fainter, point-like, neighbours alike. Files: judge_r1_*, judge_r2_*, judge_scores.txt.

## 7. Amendments to the plan
A1-A3 before the search results were seen: saturation, badly aligned places, gates as met. After: A4 (A3 was too favourable; "vanished" not to be used for red stars that are still visible), A5 (Webb-selected half; tests of this star), A6 (the owner's decision), A7 (tests for this page, all chosen after seeing the star), A8, A9 and A10 (changes after the reviews of this page), A11 (two changes to the caveats after the last review, before publication), A12 (one sentence about A4 added to a caveat, before publication), A13 (the point "Not only in K" rewritten, before publication).

## 8. The planned tests of a changed star
1. Hubble was right: signal-to-noise above 10 in all four bands used (F475W 19.7, F160W 1489); a point source in the F160W image.
2. Not a blend: no star of similar brightness within {math.floor(near * 10) / 10:.1f} arcsec.
3. Not motion: no Webb source nearby matches the lost star. Gaia DR4 does not list the star, so there is no Gaia motion.
4. Not an artefact: seen in eight filters and in {len(X)} single exposures.
5. Image judge: section 6.
6. Known variable: yes (section 9).
7. Third dates: Webb programs 2128 and 3436 used; no public combined image of programs 2130, 3322 or 6555 covers the star. Gaia DR4 has only a variable star {LR["gaia_neighbour_offset"]:.1f} arcsec away (G 20.47). ZTF lists sources {LR["ztf_offset_from_star"]:.1f} arcsec away on average, NEOWISE (not in the plan) {LR["neowise_detections"]} detections in {int(LR["first"])}-{int(LR["last"])} with season positions {LR["season_offset_arcsec"][0]:.1f}-{LR["season_offset_arcsec"][1]:.1f} arcsec away and W1 {LR["w1"]:.1f}, about twice the light of this star in 2003-07. Both blend it with neighbours, so they are not used.
8. Dust: fluxes to 21 micron in section 5. The planned comparison with stars of like Hubble colour was not made.

## 9. Prior claims, checked 24-25 December 2026
- Published: Javadi et al. 2011 (variable, 12 K measurements), 2015 (variable); Hartman et al. 2006 (variable in r and i); Massey et al. 2021 (red supergiant from colours, log L 5.03); Maravelias et al. 2026 (red supergiant, machine learning, probability 0.785).
- Nothing on this fading in Skydex (merged pages and open pull requests), arXiv, Zenodo, GitHub, a web search, VSX and the M33 variability tables we could read. SIMBAD (control object returned): no entry within 4 arcsec.
- Not checked: the table of Alizadeh et al. 2026 (arXiv 2610.37591; their text does not name this star), the light curve of Hartman et al., ADS, TNS, ATel.
"""
Path(sys.argv[5]).write_text(det, encoding="utf8", newline="\n"); print(len(page.split("---\n", 2)[2].split()), "words in the body;", len(claim.split()), "in the claim")
