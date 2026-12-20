"""Gaia DR4 non-single-star solutions of the candidates, from saved archive replies (CSV).
usage: make_nss.py <dir with nss_*.reply> <candidates.csv> <out.csv>"""
import csv, sys
from pathlib import Path
want = {r["gaia"]: r["tic"] for r in csv.DictReader(open(sys.argv[2], encoding="utf8"))}
want.update({d: want[o] for d, o in {"3480951185298069504": "3480951181000317952"}.items()})  # HD 102812 has another source_id in DR4 (same position and magnitude)
K = "solution_type period period_error eccentricity significance".split()
out = {}
for p in sorted(Path(sys.argv[1]).glob("*nss_*.reply")):
    for r in csv.DictReader(p.read_text("utf8").splitlines()):
        if r.get("source_id") in want and r.get("solution_type"):  # DR3 replies name the column nss_solution_type
            out[(r["source_id"], r["solution_type"])] = [want[r["source_id"]], r["source_id"]] + [r.get(k) or "" for k in K]
with open(sys.argv[3], "w", newline="", encoding="utf8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["tic", "source_id"] + K)
    w.writerows(out[k] for k in sorted(out))
print(open(sys.argv[3]).read())
