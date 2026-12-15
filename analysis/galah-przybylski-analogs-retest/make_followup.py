"""Write the Skydex follow-up page from the derived tables (every number on the page is computed here).

Usage: python -I make_followup.py <followup dir with retest_table.json, controls_summary.json> <prereg commit> <A2 commit>
                                   <out entry.md> [<code and history URL>]
"""
import json
import statistics as st
import sys
from pathlib import Path

D = Path(sys.argv[1])
PREREG, A2 = sys.argv[2], sys.argv[3]
OUT = Path(sys.argv[4])
HIST = sys.argv[5] if len(sys.argv) > 5 else "PUBLIC_HISTORY_LINK"
PARENT = "galah-dr4-four-przybylski-star-analogs"
SLUG = "independent-galah-retest"
CODE = f"findings/followups/{PARENT}/code/{SLUG}"
LINES = {"NdIII_5677": [5677.18], "NdIII_5802": [5802.54], "NdIII_5852": [5851.54], "PrNdIII_5844": [5844.41, 5845.02],
         "PrIII_6707": [6706.70], "PrIII_7782": [7781.98], "CeII_4774": [4773.94], "EuII_6645": [6645.10]}
PR = ("PrNdIII_5844", "PrIII_6707", "PrIII_7782")


def robust(xs):
    m = st.median(xs)
    return m, 1.4826 * st.median([abs(x - m) for x in xs])


def score(f):
    o = {}
    for k, v in f.items():
        mn, sn = robust(v["narrow_ews"])
        mb, sb = robust(v["broad_ews"])
        z = (v["ew"] - mn) / (sn ** 2 + v["err"] ** 2) ** 0.5
        zb = (v["ew"] - mb) / (sb ** 2 + v["err"] ** 2) ** 0.5
        ok = v["centroid"] is not None and k in LINES and min(LINES[k]) - 0.15 <= v["centroid"] <= max(LINES[k]) + 0.15
        o[k] = {"z": z, "zb": zb, "exc": v["ew"] - mn, "holds": k in LINES and z >= 5 and zb >= 5 and ok,
                "cen_off": (v["centroid"] - st.mean(LINES[k])) if (k in LINES and v["centroid"] is not None) else None}
    return o


def rep(s):
    return s["EuII_6645"]["holds"] and s["NdIII_5852"]["holds"] and any(s[k]["holds"] for k in PR)


def rng(vals, f="{:.0f}"):
    a, b = f.format(min(vals)), f.format(max(vals))
    return f"{a} to {b}" if min(vals) < 0 else f"{a}-{b}"


T = json.load(open(D / "retest_table.json", encoding="utf-8"))
C = json.load(open(D / "controls_summary.json", encoding="utf-8"))
ref = {r["name"]: score(r["features"]) for r in T["reference"]}
assert all(rep(s) for s in ref.values())
refmax = {k: max(s[k]["exc"] for s in ref.values()) for k in ("NdIII_5852",) + PR}
tg = [(t, score(t["features"])) for t in T["targets"]]
assert all(rep(s) for _, s in tg) and all(t["reproduced_v1_rule"] for t, _ in tg)
n_a2_extreme = sum(s["NdIII_5852"]["exc"] > refmax["NdIII_5852"] and any(s[k]["exc"] > refmax[k] for k in PR) for _, s in tg)
assert n_a2_extreme == 0
null_n = len(C["null"])
assert sum(x["reproduced"] for x in C["null"]) == 0
ew90, ratios = {}, []
for feat in ("NdIII_5852", "EuII_6645"):
    rows = [r for r in C["injection"] if r["feature"] == feat]
    ews = sorted({r["ew_in"] for r in rows})
    fr = {e: sum(r["z"] >= 5 and r["z_broad"] >= 5 for r in rows if r["ew_in"] == e) / sum(r["ew_in"] == e for r in rows)
          for e in ews}
    ew90[feat] = min(e for e in ews if fr[e] >= 0.9)
    ratios += [st.median([r["ew_rec"] / e for r in rows if r["ew_in"] == e]) for e in ews]
v1 = C["stage1_v1_failed"]
inj80 = v1["injection"]["80"]["frac_z_ge5"]
n_ap = len(C["pcs"])
n_ap_rep = sum(1 for p in C["pcs"] if p["reproduced"])
n_am = len(C["ams"])
assert sum(1 for a in C["ams"] if a["reproduced"]) == 0
n_ap_all, n_ap_meas = C["ap_in_galah_6000_9000K"], C["ap_measurable"]
unm = C["unmeasurable_ap"]
teff_cap = max(u[1] for u in unm)
n_cap = sum(1 for u in unm if u[1] == teff_cap)
n_fast = sum(1 for u in unm if u[2] > 30)
n_either = sum(1 for u in unm if u[1] == teff_cap or u[2] > 30)

zs = lambda k: [s[k]["z"] for _, s in tg]  # noqa: E731
exc = lambda k: [s[k]["exc"] for _, s in tg]  # noqa: E731
cen_max = max(abs(s[k]["cen_off"]) for _, s in tg for k in LINES if s[k]["holds"] and len(LINES[k]) == 1)
ruwe = [t["gaia_dr3_ruwe"] for t, _ in tg]
rvp = [(t["name"], t["gaia_dr3_rv_chisq_pvalue"]) for t, _ in tg if t["gaia_dr3_rv_chisq_pvalue"] is not None]
rvp_min = min(rvp, key=lambda x: x[1])
oi = zs("OI_7774")
claimed_oi = [t["parent_claims"]["median_oi_snr"] for t, _ in tg]
byname = {t["name"]: (t, s) for t, s in tg}
t5417, s5417 = byname["TYC 5417-664-1"]
t8894, s8894 = byname["TYC 8894-243-1"]
weakest_eu = min(tg, key=lambda x: x[1]["EuII_6645"]["z"])
assert weakest_eu[0]["name"] == "TYC 8894-243-1" and s8894["EuII_6645"]["exc"] < ew90["EuII_6645"]
pr6707_fail = [(t, s) for t, s in tg if not s["PrIII_6707"]["holds"]]
n_6707 = len(tg) - len(pr6707_fail)
pr6707_txt = "; ".join(f"{t['name']} z = {s['PrIII_6707']['z']:.1f} vs entry {t['parent_claims']['pr3_6706_snr']:.1f} sigma"
                       for t, s in pr6707_fail)
twin_diff = [(t["name"], t["claimed_twin"]["eu6645_target_minus_twin_mA"] - t["parent_claims"]["eu_6645_dew_ma"]) for t, _ in tg]
twin_txt = ", ".join(f"{int(round(d)):+d}" for _, d in twin_diff)
c5417 = t5417["class_v1"]
assert c5417["label_N4_either"] == "analog_extreme" and c5417["label_RULES_strongest"] == "not_extreme"
assert all(t["class_v1"]["label_N4_either"] == "not_extreme" for t, _ in tg if t["name"] != "TYC 5417-664-1")
v1_txt = (f"TYC 5417-664-1's raw Nd III 5852 EW ({c5417['NdIII_5852']['ew']:.0f} mA) and Pr III 6707 EW "
          f"({c5417['PrIII_6707']['ew']:.0f} mA) exceed every catalogued Ap star within 700 K ({c5417['NdIII_5852']['pc_max']:.0f} and "
          f"{c5417['PrIII_6707']['pc_max']:.0f} mA), but its stronger Pr feature, the 5844 blend, does not "
          f"({c5417['PrNdIII_5844']['ew']:.0f} vs {c5417['PrNdIII_5844']['pc_max']:.0f} mA)")

title = "Independent re-test: REE excess reproduced in all four, at the level of REE-strong catalogued Ap stars in GALAH"
summary = (f"Re-measured GALAH DR4 spectra show the Eu II, Nd III and Pr III excess in all four (0 of {null_n} null stars), "
           f"no stronger than {n_ap_rep} REE-strong catalogued Ap stars incl. roAp HD 69013. The mA excess is robust; with "
           f"other continua only 2-3 of 4 pass our z >= 5 rule.")
assert 24 <= len(summary) <= 280, len(summary)
assert 8 <= len(title) <= 140

rows = []
for t, s in tg:
    pc = t["parent_claims"]
    rows.append(f"| {t['name']} | {s['EuII_6645']['z']:.1f} | {s['NdIII_5852']['z']:.1f} | {s['PrIII_7782']['z']:.1f} | "
                f"{s['PrNdIII_5844']['z']:.1f} | {s['PrIII_6707']['z']:.1f} ({pc['pr3_6706_snr']:.1f}) | "
                f"{s['NdIII_5852']['exc']:.0f} | {s['PrIII_7782']['exc']:.0f} | "
                f"{t['claimed_twin']['eu6645_target_minus_twin_mA']:.0f} ({pc['eu_6645_dew_ma']:.0f}) | "
                f"{s['OI_7774']['z']:.1f} ({pc['median_oi_snr']:.1f}) |")
ref_rows = []
for r in T["reference"]:
    s = ref[r["name"]]
    nm = r["name"] + (" = HD 69013, roAp" if r["name"].startswith("Renson 19140") else
                      " = HD 161459 (V834 Ara)" if r["name"].startswith("Renson 45500") else "")
    ref_rows.append(f"| {nm} | {s['EuII_6645']['z']:.1f} | {s['NdIII_5852']['z']:.1f} | {s['PrIII_7782']['z']:.1f} | "
                    f"{s['PrNdIII_5844']['z']:.1f} | {s['PrIII_6707']['z']:.1f} | {s['NdIII_5852']['exc']:.0f} | "
                    f"{s['PrIII_7782']['exc']:.0f} | - | - |")

plot_t = "\n".join(f"    - [{s['NdIII_5852']['exc']:.1f}, {s['PrIII_7782']['exc']:.1f}]" for _, s in tg)
plot_r = "\n".join(f"    - [{s['NdIII_5852']['exc']:.1f}, {s['PrIII_7782']['exc']:.1f}]" for s in ref.values())

page = f"""---
parent: {PARENT}
id: {SLUG}
title: "{title}"
kind: follow-up
author: "@lbillings-pixel with Claude (Anthropic)"
date: "2026-12-15"
summary: "{summary}"
evidence:
  - label: "Line excess reproduced"
    value: "4 of 4 stars: Eu II 6645 z = {rng(zs('EuII_6645'), '{:.1f}')}, Nd III 5852 z = {rng(zs('NdIII_5852'), '{:.1f}')}, Pr III 7782 z = {rng(zs('PrIII_7782'), '{:.1f}')} vs 30-star matched ensembles, centred within {cen_max:.2f} A of each single line. Weakest: TYC 8894-243-1 Eu II (z = {s8894['EuII_6645']['z']:.1f}, excess {s8894['EuII_6645']['exc']:.0f} mA, below EW90); z is continuum-dependent at the margin, the mA excess is not"
  - label: "Not distinctive"
    value: "Nd III 5852 excess {rng(exc('NdIII_5852'))} mA vs {rng([s['NdIII_5852']['exc'] for s in ref.values()])} mA in the {n_ap_rep} of {n_ap} measured catalogued Ap stars that show REE excess (incl. roAp HD 69013); none of the four exceeds the strongest. Under our first (raw-EW) rule TYC 5417-664-1 is borderline"
  - label: "Weaker than claimed"
    value: "O I 7772-7775 depletion z = {rng(oi, '{:.1f}')} (entry: {rng(claimed_oi, '{:.1f}')} sigma); TYC 5417-664-1 Ba II z = {s5417['BaII_5854']['z']:.1f} (entry {t5417['parent_claims']['median_ba_snr']:.1f} sigma); Pr III 6707 holds in {n_6707} of 4"
  - label: "Controls"
    value: "0 of {null_n} null stars and 0 of {n_am} Am stars pass; injection EW90 = {ew90['EuII_6645']} mA; two pre-registered control rules failed and were amended before any target was measured"
plot:
  mode: timeseries
  x_label: "Nd III 5852 excess over matched normal stars (mA)"
  y_label: "Pr III 7782 excess (mA)"
  series:
  - label: "Four claimed analogs"
    style: points
    color: "#dc2626"
    points:
{plot_t}
  - label: "Catalogued Ap stars with REE excess (incl. roAp HD 69013)"
    style: points
    color: "#2563eb"
    points:
{plot_r}
reproduce:
  command: "python3 {CODE}/verify.py {CODE} findings/followups/{PARENT}/{SLUG}.md"
  files:
    - path: "{CODE}/verify.py"
      label: "Standard-library verifier: recomputes every number on this page from the two tables and checks it against the page (< 1 s)"
    - path: "{CODE}/retest_table.json"
      label: "Per-star line equivalent widths with every ensemble member's value (targets, reference Ap stars), the entry's own values, v1 classification"
    - path: "{CODE}/controls_summary.json"
      label: "Controls: {n_ap} Ap and {n_am} Am stars, {null_n} null stars, injection-recovery rows, the failed v1 control verdict"
    - path: "{CODE}/measure.py"
      label: "Line measurement from GALAH DR4 spectra (stage 1 controls, stage 2 targets)"
    - path: "{CODE}/build_sets.py"
      label: "Control, ensemble and target selection from the GALAH DR4 catalogue and Renson & Manfroid 2009"
    - path: "{CODE}/make_tables.py"
      label: "Builds the two tables from the measurement outputs"
    - path: "{CODE}/make_followup.py"
      label: "Writes this page from the two tables"
    - path: "{CODE}/RULES.json"
      label: "Pre-registered rules (commit {PREREG}); copy with the repository owner's name replaced"
    - path: "{CODE}/prereg.md"
      label: "Pre-registration with amendments A1, A2 and the stage-1 control log; copy with the owner's name replaced"
  data_inputs: "GALAH DR4 analysis_products_single spectra and allspec catalogue (Data Central); Renson & Manfroid 2009 (VizieR III/260); Ghazaryan et al. 2019 roAp list (J/MNRAS/487/5922); Gaia DR3 (ESA TAP)"
---

## Evidence
We re-measured the four stars from their GALAH DR4 spectra with our own code: our own line windows, local continuum and
equivalent widths, each star compared with its 30 nearest normal GALAH stars in (Teff, log g, [Fe/H], v sin i) and a
100-star ensemble spanning +-500 K. A line counts only at z >= 5 against both ensembles and with the excess centred on
the line. Claim type: independent reproduction of the line excess; the "Przybylski analog" label is not supported by
these spectra.

- **The rare-earth excess is real.** In all four, Eu II 6645, Nd III 5852 and Pr III 7782 hold. The entry's matched
  twins show none of it. Our Eu II excess over each claimed twin differs from the entry's by {twin_txt} mA (table
  order). The weakest case is Eu II in TYC 8894-243-1: z = {s8894['EuII_6645']['z']:.1f}, just above our threshold, with an
  excess ({s8894['EuII_6645']['exc']:.0f} mA) below the {ew90['EuII_6645']} mA our injection test detects 90% of the time;
  all three independent reviewers' re-measurements (other continuum choices) put it below z = 5.
- **z depends on the continuum choice; the excess does not.** Three reviewers re-measured the same spectra with their
  own code (scripts not attached). Their line excesses (mA) agree closely with ours and "not distinctive" holds in all
  of them, but their z values are lower: TYC 8894-243-1 fails z >= 5 in Eu II in every re-measurement, and in one of
  them TYC 5417-664-1 has no Pr feature at z >= 5. So with other continua not 4 but 2-3 of the 4 stars pass our
  pre-registered z >= 5 star rule. The excess is robust; the z >= 5 call is not for the two weakest stars.
- **REE-strong catalogued Ap stars in GALAH match it.** Of the {n_ap} catalogued Ap (Sr/Cr/Eu) stars we measured (the
  highest-S/N {n_ap} of {n_ap_meas} measurable), {n_ap_rep} show the same pattern, among them HD 69013, the only star of the
  Ghazaryan et al. 2019 roAp list that GALAH observed, and HD 161459 (V834 Ara), for which a Skydex entry reports a
  roAp frequency. Their Nd III 5852 excess spans {rng([s['NdIII_5852']['exc'] for s in ref.values()])} mA; the four
  stars have {rng(exc('NdIII_5852'))} mA. None of the four exceeds the strongest of them in Nd III and a Pr III line.
  HD 101065 itself is not in GALAH, so there is no direct comparison with it here.
- **Borderline under our first rule.** Our pre-registered classification compared raw EWs with every catalogued Ap
  star within 700 K. {v1_txt}. The rule's wording ("the strongest" Pr feature) makes it not extreme; our implementation
  note ("either" Pr feature) makes it extreme. The other three are not extreme under either reading.
- **Some of the entry's significances are inflated.** Against ensembles of normal stars (which include star-to-star
  scatter, not only pixel noise) the O I 7772-7775 deficit is z = {rng(oi, '{:.1f}')}, not {rng(claimed_oi, '{:.0f}')}
  sigma; TYC 5417-664-1 shows no Ba II deficit (z = {s5417['BaII_5854']['z']:.1f}; entry
  {t5417['parent_claims']['median_ba_snr']:.1f} sigma); Pr III 6707 holds in {n_6707} of 4 ({pr6707_txt}).

## Measured
z against the 30-star ensemble; excess = EW minus the ensemble median. In brackets: the entry's values.

| Star | Eu II 6645 z | Nd III 5852 z | Pr III 7782 z | Pr/Nd III 5844 z | Pr III 6707 z | Nd III 5852 excess (mA) | Pr III 7782 excess (mA) | Eu II minus claimed twin (mA) | O I z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(rows)}
{chr(10).join(ref_rows)}

Controls: 0 of {null_n} normal stars drawn from the control ensembles pass the rule; 0 of {n_am} Am stars do.
Injected lines are recovered at {min(ratios) * 100:.0f}-{max(ratios) * 100:.0f}% of their strength; an injected line is detected
(z >= 5 twice) in 90% of spectra at {ew90['EuII_6645']} mA (Eu II 6645) and {ew90['NdIII_5852']} mA (Nd III 5852).

## Inferred
The four stars are REE-rich chemically peculiar (Ap-type) stars. On GALAH spectra their Nd III, Pr III and Eu II lines
are as strong as those of the REE-strong catalogued Ap stars observed by the same survey (one a catalogued roAp star,
  HD 69013; another, HD 161459, with a roAp frequency reported on Skydex), so
these spectra do not single them out as Przybylski's Star analogs. Whether any is extreme needs abundances from
higher-resolution spectra, as the entry also says.

## Prior work
GALAH DR3 (Buder et al. 2021) already lists strongly enhanced La and Eu or Nd abundances for all four, without a
classification. On Skydex, @WoshuaJolk's audits of two other claimed analogs (TYC 9263-765-1, UCAC4 300-080651)
reached a similar conclusion for those stars ("ordinary cool roAp" and "ordinary Ap (CrEu)", not Przybylski analogs); `bps-cs-22959-0126-and-ree-ap-r2-survey` ranked GALAH DR4
REE line strength against HD 69013 and V834 Ara. `galah-dr4-seven-przybylski-star-analogs` (@rpinho, PR #1749, merged
2026-12-15) claims seven more analogs with the same twin method, including four peers the parent held out, and uses
HD 69013 as a positive control; its Zenodo record (25245136) says its pipeline also recovered these four. Our
comparison with catalogued Ap stars applies to its candidates too, but we did not measure them. We know of no earlier
re-measurement of these four.

## Left out and not checked
- Abundances, magnetic fields, TESS photometry (the entry's rotation periods are not re-tested), the entry's held-out
  peers, BPS CS 22959-0126 (a GALAH analog claimed elsewhere), and telluric lines near Pr III 7782.
- Repeat visits: each star has one GALAH spectrum, so we could not check the lines at a second epoch. No binarity flag
  (single-peaked GALAH CCF; Gaia DR3 RUWE {min(ruwe):.2f}-{max(ruwe):.2f}; lowest Gaia RV chi-square p = {rvp_min[1]:.4f},
  {rvp_min[0]}).
- Only {n_ap_meas} of {n_ap_all} catalogued Ap stars in GALAH at 6,000-9,000 K could be measured; of the other {len(unm)},
  all have fewer than 15 matched normal stars; {n_either} of them sit at GALAH's {teff_cap:,} K Teff cap ({n_cap}) or have
  v sin i above 30 km/s ({n_fast}; some both). Two roAp stars of the Ghazaryan list (HD 225914, TYC 3545-2756-1) have no Renson position and were not
  matched to GALAH.

## Method notes and deviations
Pre-registered before any measurement (commit {PREREG}). Two control rules failed: Eu II held in {v1['pc_euII_holds']} of
{v1['n_pcs']} catalogued Ap stars (rule: half), and an 80 mA injected line reached z >= 5 in {inj80 * 100:.1f}% of spectra
(rule: 90%). We stopped, then amended the rules (commit {A2}) after seeing the controls but before measuring any
target: (1) a robust z against the 100-star ensemble replaced a 99.5th-percentile cut that one peculiar "normal" star
could set; (2) HD 69013 became the positive control and the injection test became a sensitivity curve (EW90);
(3) the classification compares excess EW (not raw EW) with the Ap stars that pass the rule (not all Ap stars within
700 K). Under the original line rule all four targets are also reproduced; under the original classification see
"Borderline" above. RULES.json and prereg.md are attached with the repository owner's name replaced; otherwise as
committed (so the sha256 in the pre-registration commit message, taken before redaction, does not match the copy). Full log in prereg.md.

## Reproduce
`python3 {CODE}/verify.py {CODE} findings/followups/{PARENT}/{SLUG}.md` (standard library, offline).
Code and history: {HIST}
"""
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(page, encoding="utf-8", newline="\n")
print("wrote", OUT, len(page.split()), "words")
