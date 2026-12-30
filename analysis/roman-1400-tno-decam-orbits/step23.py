"""The accepted targets with their committed joint orbit in place of the Roman-only one, as input for plan.py (2023). usage: step23.py <step1.json> <results dir> <out.json>"""
import json, sys
from pathlib import Path
S = json.load(open(sys.argv[1])); R = Path(sys.argv[2]); out = []
for q in S["objects"]:
    f = R / f"{q['id']}_final.json"
    if q["id"] in ("R1400-S084", "R1400-K004") or not f.exists(): continue
    F = json.load(open(f)); assert json.dumps(F["B"]) == json.dumps(q["B"]), q["id"]; out.append(dict(q, p=F["p"], cov=F["C"]))
json.dump(dict(objects=out), open(sys.argv[3], "w")); print(len(out), [q["id"] for q in out])
