"""Keep only the file sets whose catalogue is in MAST's product list (a set is listed before all its files have arrived).
usage: heldavail.py <loop/tools> <inventory.json> <out dir of getcats> <out.json>"""
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402

inv = json.load(open(sys.argv[2])); have = {f.stem for f in Path(sys.argv[3]).glob("*.parquet")}; todo = [r["fileSetName"] for r in inv if r["fileSetName"] not in have]; ok = set()
for i in range(0, len(todo), 100):
    b = json.dumps({"dataset_ids": todo[i:i + 100]}).encode()
    d = json.loads(fetch.get("https://mast.stsci.edu/search/roman_wfi/api/v0.1/post_list_products", data=b, headers={"Content-Type": "application/json"}, timeout=300))
    ok |= {p["dataset"] for p in d["products"] if p["filename"].endswith("_cat.parquet")}
k = [r for r in inv if r["fileSetName"] in ok]; json.dump(k, open(sys.argv[4], "w"))
print("held-out sets", len(inv), "already here", len(have), "catalogue available now", len(k), dict(Counter(r["pass"] for r in k)), "not yet", len(todo) - len(k))
