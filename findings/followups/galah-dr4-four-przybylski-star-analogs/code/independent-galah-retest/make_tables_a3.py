"""A3 derived tables (one file per continuum plus a summary), every ensemble member's EW kept so verify.py can recompute.

Usage: python -I make_tables_a3.py <work dir> <k2_binarity_a3.json> <sets_a3.json> <parent1712 catalog.csv>
                                   <parent1749 catalog.csv> <stage1_summary.json (v1 run)> <out dir>
work dir holds stage1_a3_<C>.json, stage2_a3_<C>.json (C = C1_p90, C2_p80, C3_lin) and gate_a3.json.
Writes a3_<C>.json (targets, claimed twins' scores, reference Ap stars, controls) and a3_summary.json.
"""
import csv
import json
import sys
from pathlib import Path

WD = Path(sys.argv[1])
k2 = json.load(open(sys.argv[2], encoding="utf-8"))
sets = json.load(open(sys.argv[3], encoding="utf-8"))
p1712 = {r["name"]: r for r in csv.DictReader(open(sys.argv[4], encoding="utf-8"))}
p1749 = {r["name"]: r for r in csv.DictReader(open(sys.argv[5], encoding="utf-8"))}
v1sum = json.load(open(sys.argv[6], encoding="utf-8"))
OUT = Path(sys.argv[7])
OUT.mkdir(parents=True, exist_ok=True)
CONT = ("C1_p90", "C2_p80", "C3_lin")
REF = ("Renson 19140", "Renson 28270", "Renson 14110", "Renson 45500")  # fixed A2 reference (A3 item 4)
FEATS = ("NdIII_5677", "NdIII_5802", "NdIII_5852", "PrNdIII_5844", "PrIII_6707", "PrIII_7782", "CeII_4774", "EuII_6645",
         "BaII_5854", "BaII_6497", "OI_7774")
R = lambda x, n=2: None if x is None else round(float(x), n)  # noqa: E731
SET1712 = ("TYC 8197-278-1", "UCAC4 331-074622", "TYC 8894-243-1", "TYC 5417-664-1")


def feat_rows(features):
    o = {}
    for k in FEATS:
        v = features.get(k)
        if not v or not v.get("ok", True) or v.get("ew") is None:
            continue
        o[k] = {"ew": R(v["ew"]), "err": R(v["err"]), "centroid": R(v["centroid"], 3),
                "narrow_ews": [R(x) for x in v["narrow_ews"]], "broad_ews": [R(x) for x in v["broad_ews"]]}
    return o


def parent_claims(name):
    if name in p1712:
        r = p1712[name]
        return {"entry": "galah-dr4-four-przybylski-star-analogs", "eu_6645_dew_ma": float(r["eu_6645_dew_ma"]),
                "eu_6645_snr": float(r["eu_6645_snr"]), "nd3_5851_snr": float(r["nd3_5851_snr"]),
                "pr3_5844_snr": float(r["pr3_5844_snr"]), "pr3_6706_snr": float(r["pr3_6706_snr"]),
                "ba_snr": float(r["median_ba_snr"]), "ba_line": "median Ba II", "oi_snr": float(r["median_oi_snr"])}
    r = p1749[name]
    f = lambda k: float(r[k]) if r[k] not in ("", None) else None  # noqa: E731
    return {"entry": "galah-dr4-seven-przybylski-star-analogs", "eu_6645_dew_ma": f("EuII_6645_dew"),
            "eu_6645_snr": f("EuII_6645_snr"), "nd3_5851_snr": f("NdIII_5851_snr"), "pr3_5844_snr": f("PrIII_5844_snr"),
            "pr3_6706_snr": f("PrIII_6706_snr"), "ba_snr": f("BaII_6496_snr"), "ba_line": "Ba II 6496",
            "oi_snr": f("OI_7772_snr")}


tw_info = {t["name"]: t for t in sets["targets"]}
summary = {"continua": CONT, "reference": REF, "gate": json.load(open(WD / "gate_a3.json", encoding="utf-8")),
           "stage1_v1_failed": {k: v1sum["verdict"][k] for k in ("pc_euII_holds", "pc_any_reeIII_holds", "n_pcs", "injection")},
           "ap_in_galah_6000_9000K": sets["n_ap_available"],
           "ap_measurable": sets["n_ap_available"] - len(sets["unmeasurable_A1"]["pcs"]),
           "unmeasurable_ap": sets["unmeasurable_A1"]["pcs"], "targets": {}}
for c in CONT:
    s1 = json.load(open(WD / f"stage1_a3_{c}.json", encoding="utf-8"))
    s2 = json.load(open(WD / f"stage2_a3_{c}.json", encoding="utf-8"))
    tab = {"continuum": c, "targets": [], "reference": [], "extra_pcs": [], "claimed_twins": [],
           "pcs": [{"name": p["name"], "sobject_id": p["sobject_id"], "reproduced": p.get("reproduced")} for p in s1["pcs"]],
           "ams": [{"name": a["name"], "sobject_id": a["sobject_id"], "reproduced": a.get("reproduced")} for a in s1["ams"]],
           "null": [{"pc": n["pc"], "sobject_id": n["sobject_id"], "reproduced": n["reproduced"]} for n in s1["null"]],
           "injection": [{"feature": i["feature"], "ew_in": i["ew_in"], "ew_rec": i["ew_rec"], "z": i["z"],
                          "z_broad": i["z_broad"]} for i in s1["injection"]]}
    for t in s2["targets"]:
        tab["targets"].append({"name": t["name"], "sobject_id": t["sobject_id"], "teff_galah": R(t["teff"], 1),
                               "vsini_galah": R(t["vsini"], 1), "features": feat_rows(t["features"])})
    for ct in s2["claimed_twin_null"]:
        tab["claimed_twins"].append({"target": ct["target"], "twin": ct["twin"], "reproduced": ct["reproduced"],
                                     "n_holds": ct["n_holds"], "eu6645_target_minus_twin_mA": R(ct["eu6645_target_minus_twin_mA"], 1)})
    for p in s1["pcs"]:
        if p["name"].startswith(REF):
            tab["reference"].append({"name": p["name"], "sobject_id": p["sobject_id"], "features": feat_rows(p["features"])})
    assert len(tab["reference"]) == 4
    for e in s1.get("extra_pcs", []):
        tab["extra_pcs"].append({"name": e["name"], "sobject_id": e["sobject_id"], "features": feat_rows(e["features"])})
    json.dump(tab, open(OUT / f"a3_{c}.json", "w", encoding="utf-8"), separators=(",", ":"))
for name, t in tw_info.items():
    g = k2[name]["gaia_dr3"]
    summary["targets"][name] = {
        "set": "1712" if name in SET1712 else "1749", "sobject_id": t["sobject_id"], "claimed_twin": t["claimed_twin"],
        "n_galah_visits": k2[name]["galah_visits"], "galah_ccf_peaks": k2[name]["galah_ccf_peaks"],
        "k2_flags": k2[name]["flags"], "gaia_dr3_ruwe": R(g["ruwe"], 3),
        "gaia_dr3_rv_chisq_pvalue": R(g["rv_chisq_pvalue"], 4) if g.get("rv_chisq_pvalue") else None,
        "parent_claims": parent_claims(name)}
json.dump(summary, open(OUT / "a3_summary.json", "w", encoding="utf-8"), indent=0)
for f in sorted(OUT.glob("a3_*.json")):
    print(f.name, f.stat().st_size // 1024, "KB")
