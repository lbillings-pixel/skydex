"""Apply the pre-registered classes to the target search. usage: classify.py <s_targets.json> <targets.json> <known_roap.csv> <out.json>"""
import csv, json, sys
from itertools import combinations_with_replacement as cwr
import numpy as np
R = [r for r in json.load(open(sys.argv[1])) if r["n"]]; T = {t["tic"]: t for t in json.load(open(sys.argv[2]))}
K = {int(r["tic"]) for r in csv.DictReader(open(sys.argv[3], encoding="utf8")) if r["tic"].strip().isdigit()}
det = [(r["tic"], p["f"]) for r in R for p in r["peaks"] if p["f"] >= 60]


def sep(a, b):
    a, b = T[a], T[b]; x = np.radians([a["ra"], a["dec"], b["ra"], b["dec"]])
    return np.degrees(np.arccos(min(1, np.sin(x[1]) * np.sin(x[3]) + np.cos(x[1]) * np.cos(x[3]) * np.cos(x[0] - x[2]))))


out = []
for r in R:
    low = [p for p in r["peaks"] if p["f"] < 60]
    for p in (q for q in r["peaks"] if q["f"] >= 60):
        same = {t for t, f in det if t != r["tic"] and abs(f - p["f"]) <= 0.03}; why = []
        if len(same) >= 2 or any(sep(t, r["tic"]) < 1 for t in same):
            why.append(f"instrumental: also in {sorted(same)[:5]}")
        strong = [q["f"] for q in low if q["amp_ppm"] > p["amp_ppm"]]
        combo = [f"{k}x{f}" for f in strong for k in range(2, 7) if abs(k * f - p["f"]) <= 0.03]
        combo += [f"{a}{s}{b}" for a, b in cwr(strong, 2) for s, v in (("+", a + b), ("-", abs(a - b))) if abs(v - p["f"]) <= 0.03]
        if combo:
            why.append("combination: " + ", ".join(combo[:3]))
        if strong and p["f"] < 80:
            why.append("below 80 /d with stronger slow pulsation")
        cls = "rejected" if why else "A" if r["n"] >= 2 and p["p_without_best"] is not None and p["p_without_best"] < 1e-3 else "B"
        t = T[r["tic"]]
        out.append(dict(tic=r["tic"], name=t["name"], hd=t["hd"], sp=t["sp"], cool=t["cool"], Tmag=t["Tmag"], Teff=t["Teff"], blend15=t["blend15"], ra=t["ra"], dec=t["dec"], sectors=[s[0] for s in r["sectors"]],
                        f=p["f"], amp_ppm=p["amp_ppm"], p=p["p"], p_without_best=p["p_without_best"], per_sector_p=p["per_sector_p"], noise_ppm=r["noise_ppm"],
                        slow=[[q["f"], q["amp_ppm"]] for q in low[:4]], known=r["tic"] in K, cls=cls, why=why))
json.dump(out, open(sys.argv[4], "w"), indent=0)
print("stars searched", len(R), "cool", sum(T[r["tic"]]["cool"] for r in R), "peaks", len(out), {c: (sum(o["cls"] == c for o in out), len({o["tic"] for o in out if o["cls"] == c})) for c in ("A", "B", "rejected")}, "(peaks, stars)")
for o in sorted(out, key=lambda o: (o["cls"], o["tic"])):
    print(o["cls"], o["tic"], "HD", o["hd"], o["sp"], "T", round(o["Tmag"], 1), "Teff", o["Teff"], "n", len(o["sectors"]), "f", o["f"], "A", o["amp_ppm"], "p %.0e" % o["p"], "rep", None if o["p_without_best"] is None else "%.0e" % o["p_without_best"],
          "slow", o["slow"][:2], "KNOWN" if o["known"] else "", "; ".join(o["why"]))
