"""Summary of the orbit fits to the published JPB objects and of the chance test (the same fits after random common shifts of 20-120 arcsec).

usage: known_match.py <jpb_t1.json> <jpb_t3.json> <jpb_rejected.json> <out.json> <object>:<chance.json>[,<chance.json>] ...
fit rows: JPB name, object, JPB mag, object mag, [chi2, dof, a, e, i, d]; chance rows: see chance.py (trial 0 is the real position)
"""
import json
import sys

J = lambda f: json.load(open(f)); O = {}  # noqa: E731
for f in sys.argv[1:4]:
    for r in J(f):
        O.setdefault(r[1], []).append(dict(jpb=r[0], jpb_mag=r[2], mag=r[3], chi2=r[4][0], dof=int(r[4][1]), a=r[4][2], e=r[4][3]))
best = {o: sorted(v, key=lambda q: q["chi2"] / q["dof"])[:3] for o, v in O.items()}; print({o: [(q["jpb"], round(q["chi2"], 1), q["dof"]) for q in v] for o, v in best.items()})
json.dump(dict(best=best, chance={a.split(":")[0]: [J(f) for f in a.split(":")[1].split(",")] for a in sys.argv[5:]}), open(sys.argv[4], "w"), indent=1)
