"""Run B: combine the three per-continuum stage-2 outputs into per-star verdicts (docs/prereg.md; RULES_B.json).

Usage: python -I combine_b.py <work dir> <sets_b.json> <k2_binarity_b.json> <out results dir> <allspec.fits>
Reads stage1_b_<C>.json and stage2_b_<C>.json (C = C1_p90, C2_p80, C3_lin).
Writes b_<C>.json (each target's per-feature EW, error, narrow and broad ensemble EWs, so verify.py can recompute)
and b_summary.json (status, label, B1 flag, flagship vs HD 69013 and vs the reference maximum).
"""
import json
import sys
from pathlib import Path

CONT = ("C1_p90", "C2_p80", "C3_lin")
REE = ("NdIII_5677", "NdIII_5802", "NdIII_5852", "PrNdIII_5844", "PrIII_6707", "PrIII_7782", "CeII_4774", "EuII_6645")
PR = ("PrNdIII_5844", "PrIII_6707", "PrIII_7782")
FLAG = "BPS CS 22959-0126"
HD69013 = "Renson 19140"
MIN_NARROW = 15

wd, sets_p, k2_p, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
out.mkdir(parents=True, exist_ok=True)
sets = json.load(open(sets_p, encoding="utf-8"))
k2 = json.load(open(k2_p, encoding="utf-8"))
n_narrow_built = {t["name"]: len(t["narrow"]) for t in sets["targets"]}
S1 = {c: json.load(open(wd / f"stage1_b_{c}.json", encoding="utf-8")) for c in CONT}
S2 = {c: json.load(open(wd / f"stage2_b_{c}.json", encoding="utf-8")) for c in CONT}


KEEP = REE + ("BaII_5854", "BaII_6497", "OI_7774")


def slim(f):
    o = {k: f.get(k) for k in ("ok", "ew", "err", "narrow_med", "z", "z_broad", "centroid", "centroid_ok", "holds")}
    o["narrow_ews"] = [round(x, 3) for x in f["narrow_ews"]]
    o["broad_ews"] = [round(x, 3) for x in f["broad_ews"]]
    return o


def excess(feat):
    return feat["ew"] - feat["narrow_med"] if feat.get("ok") else None


summary = {"rules": "RULES_B.json + docs/prereg.md (B1-B3)", "continua": CONT, "targets": {}}
for c in CONT:
    keep = {"targets": [], "repeats": S2[c]["repeats"], "classification": S2[c]["classification_A2"],
            "note": "REE, Ba II and O I features only; ensemble EWs rounded to 0.001 mA (Skydex 500 KB file limit)"}
    for t in S2[c]["targets"]:
        row = {k: t[k] for k in ("name", "sobject_id", "teff", "vsini", "lag", "n_narrow", "n_broad", "reproduced")}
        row["features"] = {f: slim(t["features"][f]) for f in KEEP if t["features"][f].get("ok")}
        keep["targets"].append(row)
    keep["references"] = []  # the fixed 4-star REE-strong reference set (RULES classification_A3); HD 69013 first
    for ref in ("Renson 19140", "Renson 28270", "Renson 14110", "Renson 45500"):
        hd = [p for p in S1[c]["pcs"] if p["name"].startswith(ref)][0]
        keep["references"].append({"name": hd["name"], "sobject_id": hd["sobject_id"], "teff": hd["teff"],
                                   "reproduced": hd["reproduced"],
                                   "features": {f: slim(hd["features"][f]) for f in KEEP if hd["features"][f].get("ok")}})
    keep["null"] = {"n": len(S1[c]["null"]), "n_reproduced": sum(1 for x in S1[c]["null"] if x["reproduced"])}
    json.dump(keep, open(out / f"b_{c}.json", "w", encoding="utf-8"), separators=(",", ":"))

names = [t["name"] for t in S2[CONT[0]]["targets"]]
for n in names:
    per = {}
    for c in CONT:
        t = [x for x in S2[c]["targets"] if x["name"] == n][0]
        cl = S2[c]["classification_A2"]["targets"][n]
        nd = cl["excess_mA"].get("NdIII_5852", float("-inf")) > cl["reference_max_excess_mA"].get("NdIII_5852", float("inf"))
        prx = any(cl["excess_mA"].get(k, float("-inf")) > cl["reference_max_excess_mA"].get(k, float("inf")) for k in PR)
        per[c] = {"reproduced": bool(t["reproduced"]),
                  "holds": {f: bool(t["features"][f].get("holds")) for f in REE if t["features"][f].get("ok")},
                  "z": {f: t["features"][f].get("z") for f in REE + ("BaII_5854", "BaII_6497", "OI_7774")
                        if t["features"][f].get("ok")},
                  "extreme": bool(t["reproduced"] and nd and prx),
                  "excess_minus_refmax_mA": {k: cl["excess_mA"][k] - cl["reference_max_excess_mA"][k]
                                             for k in cl["excess_mA"] if k in cl["reference_max_excess_mA"]},
                  "n_narrow": t["n_narrow"], "n_broad": t["n_broad"]}
    nrep = sum(per[c]["reproduced"] for c in CONT)
    status = "robust" if nrep == 3 else "partial" if nrep else "not_reproduced"
    nex = sum(per[c]["extreme"] for c in CONT)
    label = (None if nrep == 0 else "analog_extreme" if nex == 3 else
             "comparable_to_strong_REE_Ap" if nex == 0 else "mixed")
    below = n_narrow_built[n] < MIN_NARROW
    kk = k2.get(n)
    summary["targets"][n] = {"status": status, "n_continua_reproduced": nrep, "label": label,
                             "n_continua_extreme": nex, "ensemble_below_minimum_B1": below,
                             "n_narrow_built": n_narrow_built[n], "per_continuum": per,
                             "k2_flags": (kk or {}).get("flags")}

# flagship vs HD 69013, per REE feature and continuum (reported, not gating)
fl = {}
for c in CONT:
    t = [x for x in S2[c]["targets"] if x["name"] == FLAG][0]
    hd = [p for p in S1[c]["pcs"] if p["name"].startswith(HD69013)][0]
    fl[c] = {f: (excess(t["features"][f]) - excess(hd["features"][f]))
             if (t["features"][f].get("ok") and hd["features"][f].get("ok")) else None for f in REE}
exceeds_all3 = [f for f in REE if all(fl[c][f] is not None and fl[c][f] > 0 for c in CONT)]
below_all3 = [f for f in REE if all(fl[c][f] is not None and fl[c][f] < 0 for c in CONT)]
summary["flagship_vs_HD69013"] = {"excess_minus_HD69013_excess_mA": fl, "features_exceeding_under_all3": exceeds_all3,
                                  "features_below_under_all3": below_all3,
                                  "n_features_compared": sum(1 for f in REE if all(fl[c][f] is not None for c in CONT))}
meas = [n for n in names if not summary["targets"][n]["ensemble_below_minimum_B1"]]
summary["counts"] = {
    "n_targets": len(names), "n_measurable_B1": len(meas),
    "robust_of_measurable": sum(summary["targets"][n]["status"] == "robust" for n in meas),
    "partial_of_measurable": sum(summary["targets"][n]["status"] == "partial" for n in meas),
    "not_reproduced_of_measurable": sum(summary["targets"][n]["status"] == "not_reproduced" for n in meas),
    "analog_extreme_of_measurable": sum(summary["targets"][n]["label"] == "analog_extreme" for n in meas),
    "mixed_of_measurable": sum(summary["targets"][n]["label"] == "mixed" for n in meas),
    "comparable_of_measurable": sum(summary["targets"][n]["label"] == "comparable_to_strong_REE_Ap" for n in meas)}
# GALAH DR4 stellar parameters of targets and references (teff, flag_sp) and the catalogue's Teff ceiling
byname = {e["name"]: e for e in sets["targets"] + sets["pcs"]}
summary["params"] = {n: {"teff": byname[n]["teff"], "logg": byname[n]["logg"], "flag_sp": byname[n]["flag_sp"]}
                     for n in list(summary["targets"]) + [r["name"] for r in sets["pcs"]
                                                          if r["name"].split(" (")[0] in ("Renson 19140", "Renson 28270", "Renson 14110", "Renson 45500")]}
from astropy.io import fits  # noqa: E402
import numpy as np  # noqa: E402
with fits.open(sys.argv[5], memmap=True) as h:
    te = np.array(h[1].data["teff"], float)
tmax = float(np.nanmax(te))
summary["allspec_teff_max"] = tmax
summary["allspec_n_at_teff_max"] = int(np.sum(te == te[np.nanargmax(te)]))  # exactly at the ceiling
json.dump(summary, open(out / "b_summary.json", "w", encoding="utf-8"), indent=1)
for n in names:
    s = summary["targets"][n]
    print(f"{n:24s} {s['status']:15s} {str(s['label']):28s} extreme {s['n_continua_extreme']}/3"
          f"{'  [B1 below min]' if s['ensemble_below_minimum_B1'] else ''}")
print("counts", summary["counts"])
print("flagship vs HD 69013: exceeds under all 3 in", exceeds_all3, "| below under all 3 in", below_all3)
