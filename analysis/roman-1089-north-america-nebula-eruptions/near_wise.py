"""Changed stars that are in no variability list, but have a published WISE variable 2 to 6 arcsec away (WISE cannot separate stars that close). After the first final review (amendment A16).
usage: near_wise.py <prior_lists.csv> <stars.csv> <VarWISE rows, csv> <Petrosky+ 2021 rows, tsv> <out csv>"""
import csv, sys
from math import cos, hypot, radians
P = {r["id"]: r for r in csv.DictReader(open(sys.argv[1], encoding="utf8"))}; S = [r for r in csv.DictReader(open(sys.argv[2], encoding="utf8")) if P[r["id"]]["cls"] == "likely young" and not P[r["id"]]["known_before"] and not P[r["id"]]["tables"]]
T = [("VarWISE", r["designation"], float(r["ra"]), float(r["dec"])) for r in csv.DictReader(open(sys.argv[3], encoding="utf8"))]
L = [l.split("\t") for l in open(sys.argv[4], encoding="utf8", errors="replace").read().splitlines() if l.strip() and not l.startswith("#")]; H = [h.strip() for h in L[0]]; a, b, n = H.index("_RAJ2000"), H.index("_DEJ2000"), H.index("WISE")
for l in L[3:]:
    try: T.append(("Petrosky+ 2021", l[n].strip(), float(l[a]), float(l[b])))
    except ValueError: pass
O = []
for r in S:
    x, y = float(r["ra"]), float(r["dec"]); d = sorted((hypot((q[2] - x) * cos(radians(y)), q[3] - y) * 3600, q[0], q[1]) for q in T if abs(q[3] - y) < .003)
    O += [dict(id=r["id"], name=r["name"], table=t, entry=e, separation_arcsec=round(s, 2)) for s, t, e in d if s < 6]
w = csv.DictWriter(open(sys.argv[5], "w", newline="", encoding="utf8"), ["id", "name", "table", "entry", "separation_arcsec"], lineterminator="\n"); w.writeheader(); w.writerows(O); print(len(S), "stars in no list;", len(T), "published WISE variables; within 6 arcsec:", O)
