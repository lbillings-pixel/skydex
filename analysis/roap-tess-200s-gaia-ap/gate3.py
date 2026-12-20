"""Completeness from injections. usage: gate3.py <targets.json> <s_inj40.json> <s_inj80.json> <s_inj160.json>"""
import json, sys
T = {t["tic"]: t for t in json.load(open(sys.argv[1]))}
for p in sys.argv[2:]:
    R = [r for r in json.load(open(p)) if r["n"]]; row = []
    for nm, g in [("all", lambda r: 1), ("cool", lambda r: T[r["tic"]]["cool"]), ("cool T<10", lambda r: T[r["tic"]]["cool"] and T[r["tic"]]["Tmag"] < 10), ("cool, 2+ sectors", lambda r: T[r["tic"]]["cool"] and r["n"] > 1), ("f<150", lambda r: r["truth"][0] < 150), ("f>216", lambda r: r["truth"][0] > 216)]:
        S = [r for r in R if g(r)]; f = lambda r: r["truth"][0] if r["truth"][0] < 216 else 432 - r["truth"][0]
        k = sum(any(abs(q["f"] - f(r)) <= 0.05 for q in r["peaks"]) for r in S); row.append(f"{nm} {k}/{len(S)}={k / len(S):.2f}")
    print(R[0]["truth"][1], "ppm:", "; ".join(row))
