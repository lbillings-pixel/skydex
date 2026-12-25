"""Inventory of the held-out catalogues: F106 of pass 72 not linked, and pass 73. usage: heldlist.py <inventory.json> <linked exp.json> <out.json>"""
import json
import sys

have = {e["file"] for e in json.load(open(sys.argv[2]))}
q = [r for r in json.load(open(sys.argv[1])) if r["detector"] and (r["pass"] == 73 or (r["pass"] == 72 and r["optical_element"] == "F106")) and r["fileSetName"] not in {h.replace("_cat", "") for h in have}]
json.dump(q, open(sys.argv[3], "w")); print(len(q), "held-out catalogues;", sum(r["pass"] == 73 for r in q), "of pass 73")
