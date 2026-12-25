"""Fresh list of program 1400 file sets at MAST (late arrivals), in the form getcats.py reads. File sets are known by name.
usage: reinv.py <loop/tools> <old inventory.json> <out.json>"""
import collections
import json
import sys

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402

U = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/search"
COLS = ["fileSetName", "program", "pass", "visit", "optical_element", "detector", "ra", "dec", "exposure_time", "exposure_start_time",
        "filedate", "productLevel", "access", "s_region"]
rows, off = {}, 0
while True:
    body = {"conditions": [{"program": "1400"}, {"exposure_start_time": ">=2026-12-11"}], "select_cols": COLS, "limit": 5000, "offset": off,
            "sort_by": ["fileSetName"], "sort_desc": [False]}
    d = json.loads(fetch.get(U, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"}, timeout=300))
    for r in d["results"]:
        rows[r["fileSetName"]] = r
    off += len(d["results"])
    if off >= d["totalResults"] or not d["results"]:
        break
if off < d["totalResults"] or any(r["program"] != 1400 for r in rows.values()):
    raise SystemExit("listing incomplete or program filter ignored")
json.dump(list(rows.values()), open(sys.argv[3], "w"))
old = {r["fileSetName"] for r in json.load(open(sys.argv[2])) if r["program"] == 1400}
key = lambda r: (r["pass"], r["optical_element"], bool(r["detector"]))
a, b = collections.Counter(map(key, rows.values())), collections.Counter(key(r) for n, r in rows.items() if n not in old)
print("rows", off, "of", d["totalResults"], "file sets", len(rows), "old", len(old), "old but now absent", len(old - set(rows)))
for k in sorted(a, key=str):
    t = sorted(r["exposure_start_time"] or "" for r in rows.values() if key(r) == k); print(k, a[k], "new", b[k], t[0][:16], t[-1][:16])
