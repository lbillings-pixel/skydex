"""A3 stage-1 gate (docs/prereg.md A3 item 3) from the three per-continuum stage-1 outputs.

Usage: python -I gate_a3.py <stage1_C1.json> <stage1_C2.json> <stage1_C3.json> <out gate.json>
Gate: HD 69013 reproduced under all three continua AND null stars reproduced under ANY continuum <= 1%.
Reported only: Am stars, extra PCs (TIC 167695608), Ap stars reproduced, EW90 per continuum.
"""
import json
import sys

CONT = ("C1_p90", "C2_p80", "C3_lin")
PC_SID = 171207004601331  # HD 69013
S = {c: json.load(open(p, encoding="utf-8")) for c, p in zip(CONT, sys.argv[1:4])}
for c, s in S.items():
    assert s["frame_check"]["pass"], c

hd = {c: next(p for p in s["pcs"] if p["sobject_id"] == PC_SID).get("reproduced") for c, s in S.items()}
keys = [(n["pc"], n["sobject_id"]) for n in S["C1_p90"]["null"]]
for c in CONT[1:]:
    assert [(n["pc"], n["sobject_id"]) for n in S[c]["null"]] == keys, "null stars differ between continua"
null_any = [any(S[c]["null"][i]["reproduced"] for c in CONT) for i in range(len(keys))]
rate = sum(null_any) / len(keys)
out = {
    "HD69013_reproduced": hd,
    "null_n": len(keys), "null_reproduced_any_continuum": sum(null_any), "null_rate_any": rate,
    "null_reproduced_per_continuum": {c: sum(n["reproduced"] for n in S[c]["null"]) for c in CONT},
    "ap_reproduced": {c: [p["name"] for p in S[c]["pcs"] if p.get("reproduced")] for c in CONT},
    "am_reproduced": {c: [p["name"] for p in S[c]["ams"] if p.get("reproduced")] for c in CONT},
    "extra_pcs": {c: {p["name"]: p.get("reproduced") for p in S[c].get("extra_pcs", [])} for c in CONT},
    "EW90_mA": {c: {f: S[c]["verdict_A2"]["injection_curve"][f]["EW90_mA"] for f in ("NdIII_5852", "EuII_6645")} for c in CONT},
    "injection_ratio_ok": {c: S[c]["verdict_A2"]["injection_ratio_ok"] for c in CONT},
}
out["stage1_pass"] = bool(all(hd.values()) and rate <= 0.01)
json.dump(out, open(sys.argv[4], "w", encoding="utf-8"), indent=1)
print(json.dumps(out, indent=1))
