"""Writes entry.md from the result tables; every number on the page is computed here. usage: make_page.py <results dir> <prior.md> <plan commit> <unblinding commit> <code link> <entry.md>"""
import csv
import json
import math
import re
import sys
from pathlib import Path

R = Path(sys.argv[1]); J = lambda f: json.load(open(R / f)); S = list(csv.DictReader(open(R / "page" / "stars.csv"))); P = list(csv.DictReader(open(R / "page" / "t_star_positions.csv"))); ID = "m33-foreground-movers-hubble-webb"; AF, PH, A, M = J("after.json"), J("tphot.json"), J("astrom_T.json"), J("models.json")
T = next(s for s in S if s["row"] == "11342512"); mv = [s for s in S if s["status"] == "mover" and s is not T]; blend = [s for s in S if s["status"] == "blend"]; und = [s for s in S if s["status"] == "not decided"]; shift = math.hypot(float(T["shift_east"]), float(T["shift_north"])); X, E = A["phatter_floor2"]["x"], A["phatter_floor2"]["e"]; mu = math.hypot(X[2], X[3]) * 1000; emu = math.hypot(X[2] * E[2], X[3] * E[3]) / math.hypot(X[2], X[3]) * 1000; years = float(T["webb_year"]) - float(T["hubble_year"])
eq = min((r for r in M["models"] if r["model"] == "atmo2020_ceq"), key=lambda r: r["chi2"]); ref3 = M["ref"]["c405_430"]; miss = eq["c405_430"] - ref3 - PH["F405N-F430M"]["diff"]; cold = [r for r in M["models"] if r["model"] == "atmo2020_neq_weak"]; best = sorted(cold, key=lambda r: r["chi2"])[:2]; t0, t1 = sorted(round(r["teff"]) for r in best); hot = min(r["chi2"] for r in M["models"] if r.get("chi2") is not None and r["teff"] >= 1800); warm = [r for r in M["models"] if r.get("rel") and r["teff"] >= 1800]
c1, c2, c3 = (PH[k] for k in ("F360M-F430M", "F360M-F405N", "F405N-F430M")); line = AF["T_line"]["PHATTER place Webb F210M"]; g = (R / "gates_final.txt").read_text(); fp = float(re.search(r"L and T together: .*?0\.3: ([\d.]+)", g).group(1)); rec = {(m[0], m[1]): float(m[2]) for m in re.findall(r"GATE 3 \(A2\) (\w) F160W (18-21).*?found ([\d.]+)", g)}; rj = AF["recall_jitter"]["20"]
z = lambda v: v.replace(".0", ""); by = {k: int(v) for k, v in re.findall(r"([MLT]\d) (\d+)", next(l for l in (R / "typefit.txt").read_text().splitlines() if "lowest chi2 per type" in l))}; lim = float(T["type_chi2"]) * (1 + 4 / int(T["type_dof"])); okL = [k for k, v in by.items() if k[0] == "L" and v < lim]; TR = "T0-" + z(T["type_high"]); assert z(T["type_low"]) == okL[0] and by["T0"] < lim; f0 = [float(x) for x in re.findall(r"GATE 3 \(A2\) [LT] F160W 18-21.*?found ([\d.]+)", (R / "gate_3_dwarfs_f090w_only.txt").read_text())]; box = re.search(r"L0-T1: [\d.]+-([\d.]+)", (R / "tphot.txt").read_text()).group(1); JV = {q["row"]: next(v for v in csv.DictReader(open(R / "judge_verdicts.csv")) if v["picture"] == p) for p, q in J("judge_key.json").items() if q["kind"] == "star"}; first = float(re.search(r'GATE 3 F814W S/N < 15 F160W 18-21.*?found ([0-9.]+)', (R / 'gate_3_first.txt').read_text()).group(1)); nb = math.hypot(*map(float, re.search(r"Second faint source at \(([-\d.]+), ([-\d.]+)\)", JV[5436555]["remark"]).groups()))
ty = lambda s: s["best_type"].replace(".0", "") + (" (%s-%s)" % (s["type_low"].replace(".0", ""), s["type_high"].replace(".0", "")) if s["type_low"] != s["type_high"] else ""); words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 9: "nine"}
two = [s for s in mv if not s["third_date"]]; three = [s for s in mv if s["third_date"]]
assert len([s for s in S if s["third_date"]]) == 6
q = lambda s: "'" + s.replace("'", "''") + "'"
claim = f"A faint star of our own Galaxy that moves in front of the galaxy M33 is a T dwarf candidate, that is, probably a brown dwarf. Between Hubble images of August 2017 and Webb images of December 2026 it moved {shift:.2f} arcsec ({mu:.0f} mas per year), and a Webb image of January 2024 shows it on the way. Between 3.6 and 4.3 micron its colours show the dip expected from methane: they match model atmospheres of {t0}-{t1} K with vertical mixing or about {eq['teff']:.0f} K without, and none of 1800 K or hotter. Its type, roughly {TR}, rests on colours alone; there is no spectrum and no measured distance. The same search found {words[len(mv)]} slower stars with the colours of late M or early L dwarfs."
sm = lambda label, value, dim="": f"- label: {label}\n  value: {q(value)}" + (f"\n  dim: {q(dim)}" if dim else "")
front = f"""---
id: {ID}
name: 'A T dwarf candidate of our own Galaxy moving in front of M33'
short_description: 'A T dwarf candidate in front of M33 moved {shift:.2f} arcsec between Hubble and Webb; roughly {TR} from colours, no spectrum'
claim: {q(claim)}
claim_type: archival candidate
status: candidate
kind: brown-dwarf
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-25'
viewer: figure
images:
  figure: findings/assets/{ID}/t_star.webp
  figure_caption: 'Top: the star (circle) on three dates, 2.2 arcsec wide, north up; crosses mark its places on the other dates. Bottom: its colours between 3.6 and 4.3 micron against M33 stars and model atmospheres'
coords:
  ra_deg: {float(T['ra_2026']):.6f}
  dec_deg: {float(T['dec_2026']):.6f}
  epoch_mjd: {J('webb_date.json')['MJD-AVG']:.2f}
summary_rows:
{sm('Motion', f'{shift:.2f} arcsec in {years:.1f} years: {mu:.0f} +- {emu:.0f} mas per year', 'seen on three dates')}
{sm('Methane colours', f"F360M-F430M {c1['diff']:.2f} +- {c1['err']:.2f} mag redder than M33 stars nearby", f"F360M-F405N {c2['diff']:.2f} +- {c2['err']:.2f} redder; models of {t0}-{t1} K match, or about {eq['teff']:.0f} K without vertical mixing")}
{sm('Type', f"roughly {TR}, best {z(T['best_type'])}, from colours", 'no spectrum; the colour fit is poor')}
{sm('Brightness', f"F160W {T['f160w_vega']} (Vega)")}
{sm('Other movers', f'{len(mv)} with the colours of late M or early L dwarfs', f'{len(two)} of them seen on two dates only; {len(blend)} more stars were blends, {len(und)} could not be decided')}
credit:
  found_by: '@lbillings-pixel with Claude (Anthropic)'
  measured_by: '@lbillings-pixel with Claude (Anthropic)'
  observed_by: 'JWST programs 9622, 2130, 3322 and 3436; HST program 14610 (PHATTER)'
data:
  survey: JWST and HST archives
  release: 'MAST public products as of 2026-12-24; PHATTER v1'
"""
prior = Path(sys.argv[2]).read_text("utf8").split("=====\n"); front += prior[0].rstrip() + f"""
reproduce:
  command: python3 findings/code/{ID}/verify.py findings/code/{ID} findings/{ID}.md
  files:
  - path: findings/code/{ID}/verify.py
    label: Recompute the numbers on this page from the tables (Python 3, no packages)
  - path: findings/code/{ID}/stars.csv
    label: All nine stars of the first count, with places, motions, types and tests
  - path: findings/code/{ID}/prereg.md
    label: Plan written before the search, with all later changes
---
"""
note = lambda s: {"10127915": "bright and clean", "10279744": "", "5436555": f"faint neighbour {nb:.2f} arcsec away, type uncertain", "11695128": f"poor colour fit (chi-squared {s['type_chi2']} for {s['type_dof']})", "9107806": "faint"}[s["row"]]
tab = "\n".join(f"| {float(s['ra_2017']):.5f} {float(s['dec_2017']):+.5f} | {s['f160w_vega']} | {float(s['motion_mas_yr']):.0f} | {ty(s)} | {'three' if s['third_date'] else 'two'} | {note(s)} |" for s in sorted(mv, key=lambda s: float(s["f160w_vega"])))
body = f"""
## Measured
- **Motion:** tied to M33's own stars, the star moved {shift:.2f} arcsec to the east-southeast in {years:.1f} years. On 27 January 2024, in F210M, it lies {abs(line['off'][0]):.0f} +- {line['err'][0]:.0f} mas west and {abs(line['off'][1]):.0f} +- {line['err'][1]:.0f} mas north of the straight line between 2017 and 2026. Parallax could cause that, but the fit gives {X[4] * 1000:.0f} +- {E[4] * 1000:.0f} mas: not measured, so there is no distance.
- **Methane:** compared with {c1['n']} M33 stars nearby, it is {c1['diff']:.2f} +- {c1['err']:.2f} mag redder in F360M-F430M, {c2['diff']:.2f} +- {c2['err']:.2f} redder in F360M-F405N and {abs(c3['diff']):.2f} +- {c3['err']:.2f} bluer in F405N-F430M. So its light dips at 3.6 micron and peaks near 4 micron.
- **Type:** its F110W, F160W, F090W, F150W and F212N magnitudes fit SpeX spectra best at {z(T['best_type'])}, but poorly (chi-squared {T['type_chi2']} for {T['type_dof']}). With the errors scaled to that misfit, types from {z(T['type_low'])} to {z(T['type_high'])} are allowed. The L types that fit ({' and '.join(okL)}) belong to dwarfs hotter than the models that match its methane colours, which leaves roughly {TR}.
- **Not a chance pair or blend:** in 2026 Webb sees nothing of its brightness at the old place, and in 2017 Hubble saw nothing of its brightness at the new one. An AI agent that did not know which pictures were candidates judged it moved; it was right on all 12 control pictures.

## The other movers
| Place in 2017 (deg) | F160W | Motion (mas/yr) | Type from colours | Dates | |
|---|---|---|---|---|---|
{tab}

The ranges have the errors scaled to the misfit where the fit is poor. Only stars later than about L4 are surely brown dwarfs, so none of these is claimed as one. For {words[len(two)]} of the {words[len(mv)]} there is no third date. A further star, at {float(und[0]['ra_2017']):.5f} {float(und[0]['dec_2017']):+.5f}, has L colours but could not be decided from the images and has two dates only.

## Inferred
For 129.5 square arcmin our plan expected about 2.7 dwarfs of types L0-L5, 0.7 of L5-T2 and 0.3 of T2-T8 brighter than F160W 22, before losses. One T dwarf and two or three early L dwarfs agree with that. We give no space density.

## Caveats
- **Methane rests on models.** ATMO 2020 models with vertical mixing fit all three colours at {t0}-{t1} K. Without mixing the best is {eq['teff']:.0f} K, and it misses F405N-F430M by {miss:.1f} mag. We have not compared them with observed T dwarfs. F405N also contains a hydrogen line (Brackett alpha).
- **The Hubble F814W magnitude of the catalogue must not be used.** That image was taken half a year after the infrared one, when the star had moved {math.hypot(X[2], X[3]) * (PH['F814W']['date'] - float(T['hubble_year'])) * 1000:.0f} mas. At its true place it is not securely detected; F814W-F110W is at least {PH['F814W']['colour_min']:.1f} (2 sigma), which a T dwarf would show but types L0-T1 can too (up to {float(box):.1f}).
- **More false pairs than we predicted.** Our test before the search expected {fp:.2f} false pairs among the L and T stars. Six of the nine have a third date, and it showed {words[len(blend)]} of them to be blends, which has a chance of only {AF['p2_026'] * 100:.0f}%. The test did not allow for stars whose Hubble measurement is unusually poor for their brightness, as both blends' are; with that, it gives {AF['null_split']['expected']:.1f}. The T star's measurement is among the best at its brightness.
- **The search finds fewer than the tests say.** Planted dwarfs of F160W 18-21, moved by 0.06-0.30 arcsec, were found in {rec['L', '18-21'] * 100:.0f}% (L) and {rec['T', '18-21'] * 100:.0f}% (T) of cases. These are upper values: they start from stars that pass our cuts in the Hubble catalogue, and with a Hubble position error of 20 mas they drop to {rj[0] * 100:.0f}% and {rj[2] * 100:.0f}%.
- **Three of our four tests before the search failed at first, and each was changed once**, before any candidate was looked at (prereg.md, A1-A3). We dropped Gaia stars that Gaia itself marks as unreliable. We tested recall with the spectra of real L and T dwarfs instead of with stars faint in F814W, of which only {first * 100:.0f}% were found; a first version of the new test, with F090W as the only second Webb band, gave {f0[0] * 100:.0f}% (L) and {f0[1] * 100:.0f}% (T). We raised the smallest accepted shift from 0.045 to 0.060 arcsec, limited L stars to 0.30 arcsec, and gave up white dwarfs and the count of moving M dwarfs. The F405N, F814W and model comparisons and the scaled type ranges came after the search.

{prior[1].strip()}

## What would settle it
A spectrum at 1-2.5 or 3-5 micron, or two more Webb images half a year apart for the distance.

## Reproduce
findings/code/{ID}/prereg.md holds the plan (commit {sys.argv[3]}) and every change; the search was unblinded after commit {sys.argv[4]}.

Comparison data: SpeX Prism Library spectra through SPLAT; ATMO 2020 (Phillips et al. 2020) and BT-Settl (Baraffe et al. 2015) models through the SVO theory server.

Code and history: {sys.argv[5]}
"""
Path(sys.argv[6]).write_text(front + body, "utf8", newline="\n"); print("words", len(re.findall(r"\w[\w.,'+-]*", body)), "claim", len(claim))
