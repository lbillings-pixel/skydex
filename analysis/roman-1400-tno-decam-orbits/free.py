"""Which 2024 exposures may be fetched now: those for which EVERY testable target that needs them has its 2025 peaks written and committed.
usage: free.py <plan2024.json> <results dir> <ccd2024 dir> <out plan.json> <the 17 ids...>   prints: opened, free exposures, exposures still to fetch"""
import json, subprocess, sys
from pathlib import Path
P, res, ccd, out, ids = json.load(open(sys.argv[1])), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5:]
def done(i):
    f = res / f"{i}_open25.json"
    if not f.exists(): return False
    g = lambda *a: subprocess.run(["git", "-C", str(res), *a, "--", f.name], capture_output=True, text=True); return bool(g("ls-files").stdout.strip()) and not g("status", "--porcelain").stdout.strip()
opened = {i for i in ids if done(i)}; need = {}
for i in ids:
    for r in P[i]: need.setdefault(r["md5"], set()).add(i)
free = {m for m, v in need.items() if v <= opened}; rows = {(r["md5"], r["hdu"]): r for i in ids for r in P[i] if r["md5"] in free}; miss = {m for m, h in rows if not (ccd / f"{m}_{h}.fits.fz").exists()}
json.dump({"free": list(rows.values())}, open(out, "w")); print(len(opened), len(free), len(miss), "of", len(need))
