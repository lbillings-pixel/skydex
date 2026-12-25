"""Verdicts of the blind judge against the key. usage: judge_score.py <judge_verdicts.csv> <judge_key.json> <first_count.json>"""
import csv
import json
import sys

K = json.load(open(sys.argv[2])); V = {r["picture"]: r for r in csv.DictReader(open(sys.argv[1]))}; C = {c["row"]: c for c in json.load(open(sys.argv[3]))}; n = {}
for kind in ("still", "planted", "star"):
    for p, q in K.items():
        if q["kind"] != kind: continue
        v = V[p]; d = ""
        if v["x"]: d = "judge (%+.2f, %+.2f) true (%+.2f, %+.2f) apart %.2f" % (float(v["x"]), float(v["y"]), *q["d"], ((float(v["x"]) - q["d"][0]) ** 2 + (float(v["y"]) - q["d"][1]) ** 2) ** .5)
        print("%-8s %s %-8s %-7s %-6s %s | %s" % (kind, p, q["row"], v["verdict"], v["confidence"], C[q["row"]]["type"] if kind == "star" else "", d)); n.setdefault(kind, []).append(v["verdict"])
print("still stars STILL %d of %d; planted movers MOVED %d of %d: test %s" % (n["still"].count("STILL"), len(n["still"]), n["planted"].count("MOVED"), len(n["planted"]), "valid" if n["still"].count("STILL") >= 5 and n["planted"].count("MOVED") >= 5 else "NOT VALID"))
