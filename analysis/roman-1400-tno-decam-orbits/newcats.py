"""Fetch the Roman catalogues of the later passes that lie near the predicted places of the 25 objects; keep only the needed columns.
usage: newcats.py <loop/tools> <inventory.json> <objects.csv> <old catalogue dir> <out dir> [plan]
Restartable. A refused single file (403 from the store behind MAST) stops the program: the owner is told."""
import csv, json, sys, time, urllib.error
from pathlib import Path
import numpy as np, pyarrow.parquet as pq
sys.path.insert(0, sys.argv[1]); import fetch
URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name="
KEEP = ["label", "x_psf", "y_psf", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "psf_flux", "psf_flux_err", "semimajor", "sharpness", "ellipticity", "is_extended", "warning_flags", "image_flags", "psf_flags", "psf_gof"]
O = [r for r in csv.DictReader(open(sys.argv[3])) if r["id"] == "R1400-K004" or (r["group"] == "accepted" and not r["known"] and float(r["mag_median"]) < 25)]
assert len(O) == 25, len(O)
mjd = lambda s: (np.datetime64(s[:23], "ms") - np.datetime64("1858-11-17T00:00:00", "ms")).astype(float) / 86400000.0
old, out = Path(sys.argv[4]), Path(sys.argv[5]); out.mkdir(parents=True, exist_ok=True); want = {}
for r in json.load(open(sys.argv[2])):
    t = mjd(r["exposure_start_time"])
    for o in O:
        h = (t - float(o["mjd_utc"])) * 24; c = np.cos(np.radians(float(o["dec_deg"])))
        dx = (r["ra"] - float(o["ra_deg"])) * c - float(o["rate_ra_arcsec_h"]) * h / 3600; dy = r["dec"] - float(o["dec_deg"]) - float(o["rate_dec_arcsec_h"]) * h / 3600
        if np.hypot(dx, dy) < 0.10: want.setdefault(r["fileSetName"], []).append(o["id"])
print(len(want), "catalogues near", len({i for v in want.values() for i in v}), "objects;", "already here", sum((old / f"{n}.parquet").exists() for n in want), flush=True)
json.dump(want, open(out.parent / "newcats_plan.json", "w"))
if len(sys.argv) > 6: raise SystemExit
t0, k, missing = time.time(), 0, []
for n in sorted(want):
    red = out / f"{n}.parquet"
    if red.exists() or (old / f"{n}.parquet").exists(): continue
    full = out / "full" / f"{n}_cat.parquet"; 
    try: fetch.download(URL + n + "_cat.parquet", full)
    except urllib.error.HTTPError as e:
        if e.code != 404 or len(missing) >= 40: raise
        missing.append(n); print("404", n, flush=True); continue
    t = pq.read_table(full); tmp = red.with_suffix(".tmp"); pq.write_table(t.select(KEEP), tmp, compression="zstd"); tmp.replace(red); full.unlink(); k += 1
    if k % 25 == 0: print(k, "done", round((time.time() - t0) / k, 1), "s each", flush=True)
json.dump(missing, open(out.parent / "newcats_missing.json", "w")); print("DONE", k, "missing", len(missing))
