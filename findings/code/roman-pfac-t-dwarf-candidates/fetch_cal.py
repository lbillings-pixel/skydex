"""Download L2 _cal.asdf images for dataset K: args are iexp:det pairs, e.g. 3:1 4:1."""
import os, sys, urllib.request
import csv
from concurrent.futures import ThreadPoolExecutor
E = {int(r["iexp"]): r for r in csv.DictReader(open("k/k_exposures.csv", encoding="utf-8"))}
def get(arg):
    i, d = map(int, arg.split(":")); r = E[i]
    name = f"{r['visit']}_{r['exp']}_wfi{d:02d}_{r['filt']}_cal.asdf"; path = os.path.join("kcal", name)
    if os.path.exists(path): return name + " (have)"
    for _ in range(4):
        try:
            urllib.request.urlretrieve("https://stpubdata.s3.amazonaws.com/roman/public/1083/L2/" + name, path + ".part"); os.replace(path + ".part", path); return name
        except Exception as e: err = e
    return "FAILED " + name + " " + repr(err)
with ThreadPoolExecutor(6) as ex:
    for r in ex.map(get, sys.argv[1:]): print(r, flush=True)
