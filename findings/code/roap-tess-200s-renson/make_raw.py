"""Per-star tables for verify.py. usage: make_raw.py <data_dir> <out_dir>"""
import csv, json, sys
from collections import Counter
from pathlib import Path
D, O = Path(sys.argv[1]), Path(sys.argv[2]); J = lambda n: json.load(open(D / n)); T = {t["tic"]: t for t in J("targets.json")}; nul = [{r["tic"]: r for r in J(f"s_null{k}.json")} for k in (1, 2)]; inj = {a: {r["tic"]: r for r in J(f"s_inj{a}.json")} for a in (40, 80, 160)}
bad = Counter(b[0] for b in J("targets_failed.json"))
with open(O / "stars.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow("tic renson cool Tmag sectors_listed sectors_downloaded sectors_used noise_ppm fast_peaks null1_fast null2_fast inj_f found40 found80 found160".split())
    for r in J("s_targets.json"):
        t = r["tic"]; fast = lambda q: sum(p["f"] >= 60 for p in q.get("peaks", [])); row = [t, T[t]["renson"], int(T[t]["cool"]), T[t]["Tmag"], len(T[t]["sectors"]), len(T[t]["sectors"]) - bad[t], r["n"]]
        if r["n"]:
            g = inj[40][t]["truth"][0]; g = min(g, 432 - g); row += [r["noise_ppm"], fast(r), fast(nul[0][t]), fast(nul[1][t]), inj[40][t]["truth"][0]] + [int(any(abs(p["f"] - g) <= 0.05 for p in inj[a][t]["peaks"])) for a in (40, 80, 160)]
        w.writerow(row)
