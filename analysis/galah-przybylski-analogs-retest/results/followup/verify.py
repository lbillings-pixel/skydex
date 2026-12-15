#!/usr/bin/env python3
"""Recompute every headline number of the GALAH DR4 Przybylski-analog re-test from the attached derived tables.

Standard library only, offline, < 5 s:  python3 verify.py [attachments folder] [entry .md]
Inputs: retest_table.json, controls_summary.json (default: this script's folder). With an entry .md, every headline
number quoted on the page is checked against the recomputed value (PASS/FAIL); exit code 1 on any FAIL.
Rules (amendment A2 of the pre-registration): a REE feature holds if z >= 5 against the 30-star narrow ensemble,
z >= 5 against the 100-star broad ensemble, and the excess is centred within 0.15 A of the line(s). A star is
reproduced if Eu II 6645 and Nd III 5852 hold and at least one Pr III feature holds.
"""
import json
import statistics as st
import sys
from pathlib import Path

HERE = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parent
ENTRY = Path(sys.argv[2]).read_text(encoding="utf-8") if len(sys.argv) > 2 else None
RESULTS = []


def check(label, text):
    """PASS if the recomputed text appears verbatim on the page"""
    if ENTRY is None:
        return
    ok = text in ENTRY
    RESULTS.append(ok)
    print(f"  {'PASS' if ok else 'FAIL'}  {label}: {text!r}")
LINES = {"NdIII_5677": [5677.18], "NdIII_5802": [5802.54], "NdIII_5852": [5851.54], "PrNdIII_5844": [5844.41, 5845.02],
         "PrIII_6707": [6706.70], "PrIII_7782": [7781.98], "CeII_4774": [4773.94], "EuII_6645": [6645.10]}
PR = ("PrNdIII_5844", "PrIII_6707", "PrIII_7782")


def robust(xs):
    m = st.median(xs)
    return m, 1.4826 * st.median([abs(x - m) for x in xs])


def score(f):
    out = {}
    for k, v in f.items():
        mn, sn = robust(v["narrow_ews"])
        mb, sb = robust(v["broad_ews"])
        z = (v["ew"] - mn) / (sn ** 2 + v["err"] ** 2) ** 0.5
        zb = (v["ew"] - mb) / (sb ** 2 + v["err"] ** 2) ** 0.5
        cen_ok = v["centroid"] is not None and k in LINES and min(LINES[k]) - 0.15 <= v["centroid"] <= max(LINES[k]) + 0.15
        out[k] = {"z": z, "z_broad": zb, "excess": v["ew"] - mn, "holds": k in LINES and z >= 5 and zb >= 5 and cen_ok}
    return out


def reproduced(s):
    return s["EuII_6645"]["holds"] and s["NdIII_5852"]["holds"] and any(s[k]["holds"] for k in PR if k in s)


t = json.load(open(HERE / "retest_table.json", encoding="utf-8"))
c = json.load(open(HERE / "controls_summary.json", encoding="utf-8"))

ref = {r["name"]: score(r["features"]) for r in t["reference"]}
ref_ok = {n: reproduced(s) for n, s in ref.items()}
refmax = {k: max(s[k]["excess"] for s in ref.values()) for k in ("NdIII_5852",) + PR}
print("Strong-REE reference stars (PCs reproduced under A2):")
for n, s in ref.items():
    print(f"  {n:28s} reproduced={ref_ok[n]}  excess NdIII_5852 {s['NdIII_5852']['excess']:6.1f} mA  "
          f"PrIII_7782 {s['PrIII_7782']['excess']:6.1f}  EuII_6645 {s['EuII_6645']['excess']:6.1f}")
assert all(ref_ok.values())
hd69013 = next(n for n in ref if n.startswith("Renson 19140"))
print(f"Positive control HD 69013 (= {hd69013}, roAp): reproduced = {ref_ok[hd69013]}")

print("\nTargets:")
n_rep = 0
for tg in t["targets"]:
    s = score(tg["features"])
    rep = reproduced(s)
    n_rep += rep
    nd_x = s["NdIII_5852"]["excess"] > refmax["NdIII_5852"]
    pr_x = any(s[k]["excess"] > refmax[k] for k in PR)
    label = "analog_extreme" if rep and nd_x and pr_x else ("comparable_to_strong_REE_Ap" if rep else "not_reproduced")
    print(f"  {tg['name']:18s} reproduced={rep} (original v1 rule: {tg['reproduced_v1_rule']})  label={label}  visits={tg['n_galah_visits']}  K2 flags={tg['k2_flags'] or 'none'}")
    for k in ("EuII_6645", "NdIII_5852", "PrNdIII_5844", "PrIII_7782", "PrIII_6707", "CeII_4774", "OI_7774", "BaII_5854"):
        if k in s:
            print(f"      {k:13s} z {s[k]['z']:6.1f}  z_broad {s[k]['z_broad']:6.1f}  excess {s[k]['excess']:7.1f} mA"
                  + ("  holds" if s[k]["holds"] else ""))
    ct = tg["claimed_twin"]
    print(f"      claimed twin {ct['sobject_id']}: reproduced={ct['reproduced']}, REE features holding={ct['n_holds']}; "
          f"Eu II 6645 target - twin = {ct['eu6645_target_minus_twin_mA']} mA")
print(f"Targets reproduced: {n_rep} of {len(t['targets'])}")
print("Reference max excess (mA):", {k: round(v, 1) for k, v in refmax.items()})

nul = c["null"]
print(f"\nNull stars reproduced: {sum(x['reproduced'] for x in nul)} of {len(nul)}")
print("Injection (detected = z >= 5 and z_broad >= 5):")
for feat in ("NdIII_5852", "EuII_6645"):
    rows = [r for r in c["injection"] if r["feature"] == feat]
    ews = sorted({r["ew_in"] for r in rows})
    fr = {e: sum((r["z"] or 0) >= 5 and (r["z_broad"] or 0) >= 5 for r in rows if r["ew_in"] == e) /
          sum(1 for r in rows if r["ew_in"] == e) for e in ews}
    ratio = {e: st.median([r["ew_rec"] / e for r in rows if r["ew_in"] == e]) for e in ews}
    ew90 = min([e for e in ews if fr[e] >= 0.9], default=None)
    print(f"  {feat}: EW90 = {ew90} mA; detected fraction " + ", ".join(f"{e}:{fr[e]:.2f}" for e in ews)
          + f"; median recovered/injected {min(ratio.values()):.2f}-{max(ratio.values()):.2f}")
v1 = c["stage1_v1_failed"]
print(f"\nFirst (v1) control rule, failed as pre-registered: Eu II held in {v1['pc_euII_holds']} of {v1['n_pcs']} "
      f"catalogued Ap stars, any REE III in {v1['pc_any_reeIII_holds']} of {v1['n_pcs']}")
print(f"Am stars reproduced: {sum(1 for a in c['ams'] if a['reproduced'])} of {len(c['ams'])}")


def rng(vals, f="{:.0f}"):
    a, b = f.format(min(vals)), f.format(max(vals))
    return f"{a} to {b}" if min(vals) < 0 else f"{a}-{b}"


# v1 (pre-registered, raw-EW) classification, recomputed from the Ap-star EWs in controls_summary.json
print("\nOriginal (v1) raw-EW classification vs all measured Ap stars within 700 K:")
v1cls = {}
for tg in t["targets"]:
    pcs = [p for p in c["pcs"] if abs(p["teff"] - tg["teff_galah"]) <= 700]
    o = {}
    for k in ("NdIII_5852", "PrNdIII_5844", "PrIII_6707"):
        o[k] = (tg["features"][k]["ew"], max(p["ew_v1class"][k] for p in pcs if k in p["ew_v1class"]))
    x = {k: o[k][0] > o[k][1] for k in o}
    strongest = max(("PrNdIII_5844", "PrIII_6707"), key=lambda k: o[k][0])
    lab_either = "analog_extreme" if x["NdIII_5852"] and (x["PrNdIII_5844"] or x["PrIII_6707"]) else "not_extreme"
    lab_strong = "analog_extreme" if x["NdIII_5852"] and x[strongest] else "not_extreme"
    v1cls[tg["name"]] = o
    assert lab_either == tg["class_v1"]["label_N4_either"] and lab_strong == tg["class_v1"]["label_RULES_strongest"]
    print(f"  {tg['name']:18s} either-Pr reading: {lab_either}; strongest-Pr reading: {lab_strong}; "
          + ", ".join(f"{k} {o[k][0]:.0f} vs max {o[k][1]:.0f}" for k in o))

if ENTRY is not None:
    print("\nChecks against the page:")
    tgs = [(tg, score(tg["features"])) for tg in t["targets"]]
    by = {tg["name"]: (tg, s) for tg, s in tgs}
    zs = lambda k: [s[k]["z"] for _, s in tgs]  # noqa: E731
    exc = lambda k: [s[k]["excess"] for _, s in tgs]  # noqa: E731
    check("targets reproduced", f"{n_rep} of 4 stars" if n_rep == 4 else "MISMATCH")
    check("Eu II z range", f"Eu II 6645 z = {rng(zs('EuII_6645'), '{:.1f}')}")
    check("Nd III 5852 z range", f"Nd III 5852 z = {rng(zs('NdIII_5852'), '{:.1f}')}")
    check("Pr III 7782 z range", f"Pr III 7782 z = {rng(zs('PrIII_7782'), '{:.1f}')}")
    cen = max(abs(tg["features"][k]["centroid"] - LINES[k][0]) for tg, s in tgs for k in LINES if s[k]["holds"] and len(LINES[k]) == 1)
    check("max centroid offset", f"centred within {cen:.2f} A of each single line")
    t8, s8 = by["TYC 8894-243-1"]
    check("weakest Eu II", f"Weakest: TYC 8894-243-1 Eu II (z = {s8['EuII_6645']['z']:.1f}, excess {s8['EuII_6645']['excess']:.0f} mA, below EW90)")
    check("target Nd III excess range", f"Nd III 5852 excess {rng(exc('NdIII_5852'))} mA vs {rng([s['NdIII_5852']['excess'] for s in ref.values()])} mA")
    check("REE-strong Ap count", f"in the {sum(ref_ok.values())} of {len(c['pcs'])} measured catalogued Ap stars")
    nx = sum(s["NdIII_5852"]["excess"] > refmax["NdIII_5852"] and any(s[k]["excess"] > refmax[k] for k in PR) for _, s in tgs)
    check("none exceeds the strongest", "none of the four exceeds the strongest" if nx == 0 else "MISMATCH")
    o = v1cls["TYC 5417-664-1"]
    check("v1 classification numbers", f"Nd III 5852 EW ({o['NdIII_5852'][0]:.0f} mA) and Pr III 6707 EW ({o['PrIII_6707'][0]:.0f} mA) "
          f"exceed every catalogued Ap star within 700 K ({o['NdIII_5852'][1]:.0f} and {o['PrIII_6707'][1]:.0f} mA)")
    check("v1 classification 5844", f"({o['PrNdIII_5844'][0]:.0f} vs {o['PrNdIII_5844'][1]:.0f} mA)")
    oi = zs("OI_7774")
    poi = [tg["parent_claims"]["median_oi_snr"] for tg, _ in tgs]
    check("O I z range vs entry", f"O I 7772-7775 depletion z = {rng(oi, '{:.1f}')} (entry: {rng(poi, '{:.1f}')} sigma)")
    t5, s5 = by["TYC 5417-664-1"]
    check("TYC 5417 Ba II", f"Ba II z = {s5['BaII_5854']['z']:.1f} (entry {t5['parent_claims']['median_ba_snr']:.1f} sigma)")
    n67 = sum(s["PrIII_6707"]["holds"] for _, s in tgs)
    check("Pr III 6707 count", f"Pr III 6707 holds in {n67} of 4")
    for tg, s in tgs:
        if not s["PrIII_6707"]["holds"]:
            check(f"Pr III 6707 {tg['name']}", f"{tg['name']} z = {s['PrIII_6707']['z']:.1f} vs entry {tg['parent_claims']['pr3_6706_snr']:.1f} sigma")
    check("null and Am", f"0 of {len(nul)} null stars and 0 of {len(c['ams'])} Am stars pass"
          if sum(x["reproduced"] for x in nul) == 0 and not any(a["reproduced"] for a in c["ams"]) else "MISMATCH")
    ratios, e90 = [], {}
    for feat in ("EuII_6645", "NdIII_5852"):
        rows = [r for r in c["injection"] if r["feature"] == feat]
        ews = sorted({r["ew_in"] for r in rows})
        fr = {e: sum(r["z"] >= 5 and r["z_broad"] >= 5 for r in rows if r["ew_in"] == e) / sum(r["ew_in"] == e for r in rows) for e in ews}
        e90[feat] = min(e for e in ews if fr[e] >= 0.9)
        ratios += [st.median([r["ew_rec"] / e for r in rows if r["ew_in"] == e]) for e in ews]
    check("EW90 both lines", f"90% of spectra at {e90['EuII_6645']} mA (Eu II 6645) and {e90['NdIII_5852']} mA (Nd III 5852)")
    check("recovery ratio", f"recovered at {min(ratios) * 100:.0f}-{max(ratios) * 100:.0f}% of their strength")
    check("twin differences", "differs from the entry's by " + ", ".join(
        f"{int(round(tg['claimed_twin']['eu6645_target_minus_twin_mA'] - tg['parent_claims']['eu_6645_dew_ma'])):+d}" for tg, _ in tgs) + " mA")
    for tg, s in tgs:
        p = tg["parent_claims"]
        check(f"table row {tg['name']}", f"| {tg['name']} | {s['EuII_6645']['z']:.1f} | {s['NdIII_5852']['z']:.1f} | {s['PrIII_7782']['z']:.1f} | "
              f"{s['PrNdIII_5844']['z']:.1f} | {s['PrIII_6707']['z']:.1f} ({p['pr3_6706_snr']:.1f}) | {s['NdIII_5852']['excess']:.0f} | "
              f"{s['PrIII_7782']['excess']:.0f} | {tg['claimed_twin']['eu6645_target_minus_twin_mA']:.0f} ({p['eu_6645_dew_ma']:.0f}) | "
              f"{s['OI_7774']['z']:.1f} ({p['median_oi_snr']:.1f}) |")
    for n, s in ref.items():
        check(f"table row {n}", f"| {s['EuII_6645']['z']:.1f} | {s['NdIII_5852']['z']:.1f} | {s['PrIII_7782']['z']:.1f} | "
              f"{s['PrNdIII_5844']['z']:.1f} | {s['PrIII_6707']['z']:.1f} | {s['NdIII_5852']['excess']:.0f} | {s['PrIII_7782']['excess']:.0f} | - | - |")
    ru = [tg["gaia_dr3_ruwe"] for tg, _ in tgs]
    check("RUWE range", f"RUWE {min(ru):.2f}-{max(ru):.2f}")
    rv = min(((tg["gaia_dr3_rv_chisq_pvalue"], tg["name"]) for tg, _ in tgs if tg["gaia_dr3_rv_chisq_pvalue"] is not None))
    check("lowest Gaia RV p", f"p = {rv[0]:.4f},\n  {rv[1]})")
    check("v1 failure counts", f"Eu II held in {v1['pc_euII_holds']} of\n{v1['n_pcs']} catalogued Ap stars")
    check("v1 injection failure", f"z >= 5 in {v1['injection']['80']['frac_z_ge5'] * 100:.1f}% of spectra")
    u = c["unmeasurable_ap"]
    cap = max(x[1] for x in u)
    check("measurable Ap count", f"Only {c['ap_measurable']} of {c['ap_in_galah_6000_9000K']} catalogued Ap stars")
    check("unmeasurable reasons", f"{sum(x[1] == cap or x[2] > 30 for x in u)} of them sit at GALAH's {cap:,} K Teff cap ({sum(x[1] == cap for x in u)}) or have\n  v sin i above 30 km/s ({sum(x[2] > 30 for x in u)}; some both)")
    nf = RESULTS.count(False)
    print(f"\nverify.py: {RESULTS.count(True)} PASS, {nf} FAIL")
    sys.exit(1 if nf else 0)
print("verify.py: done")
