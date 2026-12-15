#!/usr/bin/env python3
"""Recompute every headline number of the GALAH DR4 Przybylski-analog re-test from the attached derived tables.

Standard library only, offline, < 5 s:  python3 verify.py
Inputs (same folder): retest_table.json, controls_summary.json.
Rules (amendment A2 of the pre-registration): a REE feature holds if z >= 5 against the 30-star narrow ensemble,
z >= 5 against the 100-star broad ensemble, and the excess is centred within 0.15 A of the line(s). A star is
reproduced if Eu II 6645 and Nd III 5852 hold and at least one Pr III feature holds.
"""
import json
import statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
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
print("verify.py: done")
