"""Recall of injected signals, single detection and with the repeat test of class A (2+ sectors, p without the best sector < 1e-3) (A6, after red team r1).
A planted signal counts when a peak lies within 0.05 /d of its frequency (folded below 216 /d), as in gate3.py.
usage: recall.py <s_inj40.json> <s_inj80.json> <s_inj160.json> <out.json>"""
import json, sys
out = {}
for p in sys.argv[1:4]:
    R = [r for r in json.load(open(p)) if r["n"]]; f = lambda r: r["truth"][0] if r["truth"][0] < 216 else 432 - r["truth"][0]
    hit = [next((q for q in r["peaks"] if abs(q["f"] - f(r)) <= .05), None) for r in R]
    rep = [q is not None and r["n"] >= 2 and q["p_without_best"] is not None and q["p_without_best"] < 1e-3 for r, q in zip(R, hit)]
    a = R[0]["truth"][1]; out[str(a)] = dict(n=len(R), single=sum(q is not None for q in hit), repeat=sum(rep), single_pct=round(100 * sum(q is not None for q in hit) / len(R)), repeat_pct=round(100 * sum(rep) / len(R)))
    print(a, "ppm", out[str(a)])
json.dump(out, open(sys.argv[4], "w"), indent=0)
