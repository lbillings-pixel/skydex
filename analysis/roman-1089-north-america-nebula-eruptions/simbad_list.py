"""SIMBAD objects within 3 arcsec of every star of the main list (batched cones with a control object in every request; raw replies kept)
usage: simbad_list.py <tools dir> <targets.csv: name,ra,dec> <raw dir> <out tsv> [TAP address of a SIMBAD copy]"""
import csv
import sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import tap
T = list(csv.DictReader(open(sys.argv[2])))
raw = Path(sys.argv[3])
raw.mkdir(parents=True, exist_ok=True)
R = tap.simbad_cone([(float(t["ra"]), float(t["dec"])) for t in T], 3.0, epoch=2016.0, pm_cap=0.3, chunk=20, raw_dir=raw, **({"endpoint": sys.argv[5]} if len(sys.argv) > 5 else {}))
H = ["name", "main_id", "ra", "dec", "otype", "nbref", "sep_arcsec"]
with open(sys.argv[4], "w", encoding="utf-8", newline="") as h:
    h.write("\t".join(H) + "\n")
    for t, rows in zip(T, R):
        for r in rows:
            h.write("\t".join(str({**r, "name": t["name"]}[k]) for k in H) + "\n")
print("stars", len(T), "with a SIMBAD object", sum(bool(r) for r in R), Counter(r["otype"].strip() for q in R for r in q).most_common(20))
