"""Download the program 1400 detector source catalogues (passes 61, 62, 72) from MAST and keep the columns the search
needs; the full file is deleted once its reduced copy is written. Restartable. One request at a time (fetch.py).
usage: getcats.py <loop/tools dir> <inventory.json> <out dir>"""
import json
import sys
import time
from pathlib import Path

import pyarrow.parquet as pq

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402

URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name="
KEEP = ["label", "x_psf", "y_psf", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "ra_centroid_win", "dec_centroid_win",
        "psf_flux", "psf_flux_err", "aper02_flux", "aper04_flux", "kron_abmag", "segment_flux", "segment_area", "semimajor",
        "semiminor", "fwhm", "ellipticity", "orientation_sky", "sharpness", "roundness1", "is_extended", "det_significance",
        "nn_distance", "warning_flags", "image_flags", "image_flags2", "psf_flags", "psf_gof", "psf_cfit"]
inv, out = json.load(open(sys.argv[2])), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
# development strip (RA >= 36.60, with a margin) first, then by time
want = sorted((r["ra"] < 36.50, r["exposure_start_time"], r["fileSetName"]) for r in inv
              if r["program"] == 1400 and r["pass"] in (61, 62, 72) and r["detector"])
print(len(want), "catalogues wanted", flush=True)
missing, t0, done = [], time.time(), 0
for _, _, name in want:
    red = out / f"{name}.parquet"
    if red.exists():
        continue
    full = out / "full" / f"{name}_cat.parquet"
    try:
        fetch.download(URL + name + "_cat.parquet", full)
        t = pq.read_table(full)
    except fetch.HostBlocked:
        raise
    except Exception as e:  # one bad file does not stop the rest; listed at the end and retried on the next start
        missing.append([name, repr(e)[:200]])
        print("MISSING", name, repr(e)[:200], flush=True)
        full.unlink(missing_ok=True)
        if len(missing) >= 25:
            raise SystemExit("25 files failed: stopping")
        continue
    tmp = red.with_suffix(".tmp")
    pq.write_table(t.select(KEEP), tmp, compression="zstd")  # the header (times, footprint, pointing) stays in the schema
    tmp.replace(red)
    full.unlink()
    done += 1
    if done % 200 == 0:
        print(done, "done", round((time.time() - t0) / done, 2), "s each", flush=True)
(out / "missing.json").write_text(json.dumps(missing))
print("finished", done, "new,", len(missing), "missing", flush=True)
