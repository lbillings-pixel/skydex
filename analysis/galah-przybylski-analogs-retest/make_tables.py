"""Derived tables for the Skydex follow-up (inputs: stage1/stage2 A2 outputs, k2_binarity.json, sets.json).

Usage: python -I make_tables.py <stage1_a2.json> <stage2_a2.json> <k2_binarity.json> <sets.json> <out dir> <stage1_summary.json (v1 run)> <parent catalog.csv>
Writes retest_table.json (targets, claimed twins' EWs, strong-REE reference stars, with every ensemble member's EW)
and controls_summary.json (all PCs/Am verdicts, null counts, injection rows).
"""
import csv
import json
import sys
from pathlib import Path

s1 = json.load(open(sys.argv[1], encoding="utf-8"))
s2 = json.load(open(sys.argv[2], encoding="utf-8"))
k2 = json.load(open(sys.argv[3], encoding="utf-8"))
sets = json.load(open(sys.argv[4], encoding="utf-8"))
out = Path(sys.argv[5])
v1sum = json.load(open(sys.argv[6], encoding="utf-8"))
parent = {r["name"]: r for r in csv.DictReader(open(sys.argv[7], encoding="utf-8"))}  # the parent entry's own catalog.csv
PARENT_COLS = ("eu_6645_dew_ma", "eu_6645_snr", "nd3_5851_snr", "pr3_5844_snr", "pr3_6706_snr", "median_ba_snr", "median_oi_snr")  # the original v1 stage-1 run (its verdict used the v1 line rule)
out.mkdir(parents=True, exist_ok=True)
R = lambda x, n=2: None if x is None else round(float(x), n)  # noqa: E731
FEATS = ("NdIII_5677", "NdIII_5802", "NdIII_5852", "PrNdIII_5844", "PrIII_6707", "PrIII_7782", "CeII_4774",
         "EuII_6645", "BaII_5854", "OI_7774", "FeI_4891", "FeI_5862", "FeII_6516", "CaI_6718")


def feat_rows(features):
    o = {}
    for k in FEATS:
        v = features.get(k)
        if not v or not v.get("ok", True) or v.get("ew") is None:
            continue
        o[k] = {"ew": R(v["ew"]), "err": R(v["err"]), "centroid": R(v["centroid"], 3),
                "narrow_ews": [R(x) for x in v["narrow_ews"]], "broad_ews": [R(x) for x in v["broad_ews"]]}
    return o


def class_v1(t):
    """Pre-registered (v1, measure.py N4) classification: raw EW above the max over ALL measured Ap PCs within +-700 K,
    in NdIII_5852 AND in PrNdIII_5844 or PrIII_6707."""
    pcs = [p for p in s1["pcs"] if abs(p["teff"] - t["teff"]) <= 700]
    def mx(k):
        v = [p["features"][k]["ew"] for p in pcs if p["features"].get(k, {}).get("ok") and p["features"][k]["ew"] is not None]
        return max(v) if v else None
    o = {"n_pcs": len(pcs)}
    for k in ("NdIII_5852", "PrNdIII_5844", "PrIII_6707"):
        o[k] = {"ew": R(t["features"][k]["ew"]), "pc_max": R(mx(k))}
    exc = lambda k: o[k]["pc_max"] is not None and o[k]["ew"] > o[k]["pc_max"]  # noqa: E731
    # measure.py N4 reading: either Pr feature; RULES.json wording: "the strongest of PrNdIII_5844/PrIII_6707" (larger EW)
    o["label_N4_either"] = "analog_extreme" if exc("NdIII_5852") and (exc("PrNdIII_5844") or exc("PrIII_6707")) else "not_extreme"
    strongest = max(("PrNdIII_5844", "PrIII_6707"), key=lambda k: o[k]["ew"])
    o["strongest_pr"] = strongest
    o["label_RULES_strongest"] = "analog_extreme" if exc("NdIII_5852") and exc(strongest) else "not_extreme"
    return o


tw = {t["name"]: t for t in sets["targets"]}
table = {"features_air_A": {}, "targets": [], "reference": []}
rules_lines = {}
for t in s2["targets"]:
    table["targets"].append({"name": t["name"], "sobject_id": t["sobject_id"], "gaiadr3_source_id": tw[t["name"]]["gaiadr3_source_id"],
                             "teff_galah": R(t["teff"], 1), "vsini_galah": R(t["vsini"], 1),
                             "n_galah_visits": k2[t["name"]]["galah_visits"], "k2_flags": k2[t["name"]]["flags"],
                             "gaia_dr3_ruwe": R(k2[t["name"]]["gaia_dr3"]["ruwe"], 3),
                             "gaia_dr3_rv_chisq_pvalue": (R(k2[t["name"]]["gaia_dr3"]["rv_chisq_pvalue"], 4)
                                                          if k2[t["name"]]["gaia_dr3"]["rv_chisq_pvalue"] else None),
                             "galah_ccf_peaks": k2[t["name"]]["galah_ccf_peaks"],
                             "parent_claims": {k: float(parent[t["name"]][k]) for k in PARENT_COLS},
                             "class_v1": class_v1(t),
                             "reproduced_v1_rule": bool(t["features"]["EuII_6645"]["holds_v1"] and t["features"]["NdIII_5852"]["holds_v1"]
                                                         and any(t["features"][k]["holds_v1"] for k in ("PrNdIII_5844", "PrIII_6707", "PrIII_7782"))),
                             "features": feat_rows(t["features"])})
for c in s2["claimed_twin_null"]:
    for t in table["targets"]:
        if t["name"] == c["target"]:
            t["claimed_twin"] = {"sobject_id": c["twin"], "reproduced": c["reproduced"], "n_holds": c["n_holds"],
                                 "eu6645_target_minus_twin_mA": R(c["eu6645_target_minus_twin_mA"], 1)}
for p in s1["pcs"]:
    if p.get("reproduced"):
        table["reference"].append({"name": p["name"], "sobject_id": p["sobject_id"], "teff_galah": R(p["teff"], 0),
                                   "vsini_galah": R(p["vsini"], 1), "features": feat_rows(p["features"])})
json.dump(table, open(out / "retest_table.json", "w", encoding="utf-8"), separators=(",", ":"))

v = s1["verdict_A2"]
ctrl = {"frame_check": s1["frame_check"],
        "pcs": [{"name": p["name"], "sobject_id": p["sobject_id"], "reproduced": p.get("reproduced"), "teff": R(p["teff"], 1),
                 "ew_v1class": {k: R(p["features"][k]["ew"]) for k in ("NdIII_5852", "PrNdIII_5844", "PrIII_6707")
                                if p["features"].get(k, {}).get("ok") and p["features"][k]["ew"] is not None},
                 "n_ree_holds": sum(1 for k, f in p.get("features", {}).items() if f.get("holds"))} for p in s1["pcs"]],
        "ams": [{"name": a["name"], "sobject_id": a["sobject_id"], "reproduced": a.get("reproduced")} for a in s1["ams"]],
        "null": [{"sobject_id": n["sobject_id"], "pc": n["pc"], "reproduced": n["reproduced"]} for n in s1["null"]],
        "injection": [{"feature": i["feature"], "ew_in": i["ew_in"], "ew_rec": i["ew_rec"], "z": i["z"],
                       "z_broad": i["z_broad"]} for i in s1["injection"]],
        "stage1_v1_failed": {k: v1sum["verdict"][k] for k in ("pc_euII_holds", "pc_any_reeIII_holds", "n_pcs", "injection")},
        "ap_in_galah_6000_9000K": sets["n_ap_available"],
        "unmeasurable_ap": sets["unmeasurable_A1"]["pcs"],
        "ap_measurable": sets["n_ap_available"] - len(sets["unmeasurable_A1"]["pcs"]),
        "verdict_A2": {"pc_HD69013_reproduced": v["pc_HD69013_reproduced"], "stage1_pass": v["stage1_pass"]}}
json.dump(ctrl, open(out / "controls_summary.json", "w", encoding="utf-8"), indent=0)
for f in ("retest_table.json", "controls_summary.json"):
    print(f, (out / f).stat().st_size // 1024, "KB")
