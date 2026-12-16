"""The parent entry's own per-star GALAH Eu II 6645 EWs, read from its results.json (for side-by-side comparison).
Usage: python -I parent_values.py <parent results.json> <out parent_values.json>"""
import json
import sys

r = json.load(open(sys.argv[1], encoding="utf-8"))
out = {"source": "findings/code/bps-cs-22959-0126-and-ree-ap-r2-survey/results.json, track_a1_new_discoveries",
       "galah_eu6645_mA": {str(x["sobject_id"]): x["galah_eu6645_mA"] for x in r["track_a1_new_discoveries"]}}
assert len(out["galah_eu6645_mA"]) == 11
json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), indent=1)
print(out["galah_eu6645_mA"])
