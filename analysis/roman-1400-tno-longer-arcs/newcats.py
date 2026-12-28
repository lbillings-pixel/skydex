"""Fetch the later Roman catalogues named in the plan, those of the control objects first; keep only the needed columns.
usage: newcats.py <loop/tools> <plan.json> <out dir> <dir with catalogues already here> [another such dir ...]
Restartable. A refused single file (403 from the store behind MAST) stops the program: the owner is told."""
import json, sys, time, urllib.error
from pathlib import Path
import pyarrow.parquet as pq
sys.path.insert(0, sys.argv[1]); import fetch
URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name="
KEEP = ["label", "x_psf", "y_psf", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "psf_flux", "psf_flux_err", "semimajor", "sharpness", "ellipticity", "is_extended", "warning_flags", "image_flags", "psf_flags", "psf_gof"]
P = json.load(open(sys.argv[2])); out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True); have = [out, *map(Path, sys.argv[4:])]; ctl = set(P["sel"]["known"]) | set(P["sel"]["c25"])
here = lambda n: any((d / f"{n}.parquet").exists() for d in have)
todo = sorted((n for n in P["want"] if not here(n)), key=lambda n: (not ctl & set(P["want"][n]), n)); nc = sum(bool(ctl & set(P["want"][n])) for n in todo)
print(len(P["want"]), "catalogues planned,", len(todo), "to fetch,", nc, "of them for the controls", flush=True); t0, k, missing = time.time(), 0, []
for j, n in enumerate(todo):
    if j == nc: print("CONTROLS HERE", flush=True)
    full = out / "full" / f"{n}_cat.parquet"
    try: fetch.download(URL + n + "_cat.parquet", full)
    except urllib.error.HTTPError as e:
        if e.code != 404 or len(missing) >= 40: raise
        missing.append(n); print("404", n, flush=True); continue
    t = pq.read_table(full); tmp = out / f"{n}.tmp"; pq.write_table(t.select(KEEP), tmp, compression="zstd"); tmp.replace(out / f"{n}.parquet"); full.unlink(); k += 1
    if k % 100 == 0: print(k, "done", round((time.time() - t0) / k, 2), "s each", flush=True)
json.dump(missing, open(out.parent / "newcats_missing.json", "w")); print("DONE", k, "missing", len(missing))
