"""Download GALAH DR4 single_fit_spectrum.fits for every sobject_id in sets.json 'download' through fetch.py.

Usage: python -I download_spectra.py <sets.json> <dest dir> <loop/tools dir>
Error bodies are never kept: a file that does not start with SIMPLE is deleted and logged.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv[3]).resolve()))
import fetch  # noqa: E402

BASE = "https://cloud.datacentral.org.au/teamdata/GALAH/public/GALAH_DR4/analysis_products_single"
sids = json.load(open(sys.argv[1], encoding="utf-8"))["download"]
dest = Path(sys.argv[2])
bad = []
for k, sid in enumerate(sids):
    s = str(sid)
    f = dest / f"{s}_single_fit_spectrum.fits"
    url = f"{BASE}/{s[:6]}/{s}/{s}_single_fit_spectrum.fits"
    try:
        fetch.download(url, f)
        if not f.read_bytes()[:6] == b"SIMPLE":
            f.unlink()
            bad.append((sid, "not FITS"))
    except Exception as e:  # logged, not hidden
        bad.append((sid, f"{type(e).__name__}: {e}"[:200]))
        if isinstance(e, (fetch.HostBlocked, SystemExit)):
            break
    if k % 200 == 0:
        print(f"{k}/{len(sids)} done, {len(bad)} failed", flush=True)
json.dump(bad, open(dest / "_failed.json", "w"), indent=1)
print(f"finished: {len(sids)} requested, {len(bad)} failed")
